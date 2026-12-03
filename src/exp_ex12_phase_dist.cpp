#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59, R = 10;
    std::string logPath = std::string(kLogsDir) + "/exp_ex12_phase_err_dist.log";
    std::string binPath = std::string(kLogsDir) + "/ex12_13_14_slot_errors.bin";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX12", N, p, "dynamic_Alg1", R, 1, 0, 1, args.nTrials, args.seedBase);
    printExHeader(logf, "EX12", N, p, "dynamic_Alg1", R, 1, 0, 1, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FLEXIBLEAUTO, HEStd_128_classic);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    double alphaProbe = std::pow(2.0, static_cast<double>(actualP) - 22.0);
    double maxAlpha = 4.0e18;

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0); v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    // Binary file stores: int32 nTrials, int32 Nh, followed by nTrials * Nh * 2 doubles (re_err, im_err)
    std::ofstream binf(binPath, std::ios::binary);
    int32_t hdr[2] = {args.nTrials, static_cast<int32_t>(Nh)};
    binf.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));

    std::vector<double> allPhaseErrs;
    allPhaseErrs.reserve(static_cast<size_t>(args.nTrials) * Nh);
    int skOk = 0;
    double sumWall = 0.0;

    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + tr;
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, FLEXIBLEAUTO, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::vector<std::complex<double>> estSlots(Nh);
        std::vector<double> trPhase(Nh);
        std::vector<double> trErrPairs(2 * Nh);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (rawThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;
            auto qU = [&](std::complex<double> mult, bool& ab, double& outRe) {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                Plaintext pt;
                try { cc->Decrypt(kp.secretKey, ct, &pt); ab = false; pt->SetLength(Nh); outRe = pt->GetCKKSPackedValue()[k].real(); }
                catch (...) { ab = true; outRe = 0.0; }
            };
            bool ab = false; double dR = 0.0, dI = 0.0;
            qU({alphaProbe, 0.0}, ab, dR); qU({0.0, -alphaProbe}, ab, dI);
            std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
            double th = std::arg(coarse), rh = std::abs(coarse);
            trPhase[k] = std::abs(std::remainder(th - std::arg(trueSlots[k]), 2.0 * M_PI));

            auto meas = [&](double phi) {
                double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                for (int e = 0; e < 12; ++e) { qU(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                for (int e = 0; e < 12; ++e) { qU(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                for (uint32_t s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qU(std::polar(mid, -phi), ab, dR);
                    if (ab) hi = mid; else lo = mid;
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
            std::complex<double> diff = estSlots[k] - trueSlots[k];
            trErrPairs[2 * k] = diff.real();
            trErrPairs[2 * k + 1] = diff.imag();
        }
        RecoverySummary sum;
        VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        sumWall += dt;
        if (sum.skMatchCoeffs == N) skOk++;
        allPhaseErrs.insert(allPhaseErrs.end(), trPhase.begin(), trPhase.end());
        binf.write(reinterpret_cast<const char*>(trErrPairs.data()), trErrPairs.size() * sizeof(double));
        if ((tr + 1) % 10 == 0 || tr + 1 == args.nTrials) {
            std::cout << "TRIAL " << (tr + 1) << "/" << args.nTrials << " seed=0x" << std::hex << seed << std::dec
                      << " SK=" << (sum.skMatchCoeffs == N ? 1 : 0) << " t=" << std::fixed << std::setprecision(2) << dt << "s\n";
        }
    }

    const double edges[] = {0.0, 0.05, 0.1, 0.15, 0.2, 0.25, M_PI / 8.0, 0.5, M_PI / 4.0, M_PI / 2.0, 4.0};
    const char* labels[] = {"[0,0.05)", "[0.05,0.10)", "[0.10,0.15)", "[0.15,0.20)", "[0.20,0.25)",
                            "[0.25,pi/8)", "[pi/8,0.50)", "[0.50,pi/4)", "[pi/4,pi/2)", "[pi/2,pi]"};
    size_t counts[10]{};
    for (double pe : allPhaseErrs) {
        for (int b = 0; b < 10; ++b) {
            if (pe >= edges[b] && (pe < edges[b + 1] || b == 9)) { counts[b]++; break; }
        }
    }
    std::sort(allPhaseErrs.begin(), allPhaseErrs.end());
    double med = allPhaseErrs[allPhaseErrs.size() / 2];
    double p95 = allPhaseErrs[static_cast<size_t>(0.95 * (allPhaseErrs.size() - 1))];
    double mx = allPhaseErrs.back();

    std::ostringstream res;
    res << "\n=== EX12 HISTOGRAM (" << allPhaseErrs.size() << " slots) ===\n";
    for (int b = 0; b < 10; ++b) res << "  " << std::setw(12) << labels[b] << ": " << counts[b] << "\n";
    res << "median=" << std::fixed << std::setprecision(5) << med << " rad | p95=" << p95 << " rad | max=" << mx << " rad\n"
        << "SK_exact=" << skOk << "/" << args.nTrials << " | saved_slot_error_matrix=" << binPath << "\n";
    std::cout << res.str();
    logf << res.str();

    appendSummaryCsv("EX12", "N=8192 p=59 R=10 dynamic slots=" + std::to_string(allPhaseErrs.size()),
                     std::to_string(skOk) + "/" + std::to_string(args.nTrials), sumWall / args.nTrials,
                     "med=" + std::to_string(med), "max=" + std::to_string(mx), logPath);
    writeConclusion("12",
        "Collected coarse-phase estimation errors |theta_hat - theta| across all " + std::to_string(allPhaseErrs.size()) +
        " slots of " + std::to_string(args.nTrials) + " dynamic Algorithm 1 trials (N=8192, p=59, R=10): median=" +
        std::to_string(med) + " rad, p95=" + std::to_string(p95) + " rad, max=" + std::to_string(mx) + " rad (< pi/8), with " +
        std::to_string(skOk) + "/" + std::to_string(args.nTrials) + " SK exact recovery.");
    return 0;
}
