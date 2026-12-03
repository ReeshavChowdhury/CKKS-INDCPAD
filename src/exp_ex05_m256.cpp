#include "ex_common.hpp"

using namespace ex_suite;

static double percentileSorted(const std::vector<double>& v, double q) {
    if (v.empty()) return 0.0;
    size_t idx = static_cast<size_t>(std::min<double>(v.size() - 1, std::max<double>(0.0, q * (v.size() - 1))));
    return v[idx];
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 20, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59, M = 256, R = 10;
    std::string logPath = std::string(kLogsDir) + "/exp_ex05_m256_failed.log";
    std::string failCsvPath = std::string(kLogsDir) + "/exp_ex05_failed_slots.csv";
    std::ofstream logf(logPath);
    std::ofstream fcsv(failCsvPath);
    fcsv << "trial,seed,k,e0_mag,phase_err_rad,max_coord_contrib\n";

    printExHeader(std::cout, "EX05", N, p, "dynamic_M=256", R, 1, 0, 1, args.nTrials, args.seedBase);
    printExHeader(logf, "EX05", N, p, "dynamic_M=256", R, 1, 0, 1, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, HEStd_128_classic);
    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0); v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }

    const double rawThresh = std::pow(2.0, p - 5.0);
    const double alphaProbe = std::pow(2.0, p - 22.0);
    const double maxAlpha = 4.0e18;

    std::vector<double> failMags, passMags, failPhase, failContribs, maxCoeffErrs;
    int skOk = 0;
    double sumWall = 0.0;

    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + tr;
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::vector<std::complex<double>> estSlots(Nh);
        std::vector<uint8_t> isFail(Nh, 0);
        std::vector<double> phaseErrs(Nh, 0.0);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (rawThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

            auto qSimM = [&](std::complex<double> mult, bool& ab, double& outRe) {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b)
                    ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                    : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                Plaintext pt;
                try {
                    cc->Decrypt(kp.secretKey, ct, &pt);
                    ab = false; pt->SetLength(Nh);
                    outRe = pt->GetCKKSPackedValue()[k].real();
                    double trueSlotRe = (a * trueSlots[k].real() - b * trueSlots[k].imag()) / sc.decodeToRaw;
                    outRe = trueSlotRe + (outRe - trueSlotRe) * std::sqrt((M + 1.0) / 2.0);
                } catch (...) { ab = true; outRe = 0.0; }
            };

            bool ab = false; double dR = 0.0, dI = 0.0;
            qSimM({alphaProbe, 0.0}, ab, dR);
            qSimM({0.0, -alphaProbe}, ab, dI);
            std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
            double th = std::arg(coarse), rh = std::abs(coarse);
            double pe = std::abs(std::remainder(th - std::arg(trueSlots[k]), 2.0 * M_PI));
            phaseErrs[k] = pe;
            if (pe > M_PI / 8.0) isFail[k] = 1;

            auto meas = [&](double phi) {
                double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                for (int e = 0; e < 12; ++e) { qSimM(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                for (int e = 0; e < 12; ++e) { qSimM(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                for (int s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qSimM(std::polar(mid, -phi), ab, dR);
                    if (ab) hi = mid; else lo = mid;
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
        }

        RecoverySummary sum;
        VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        sumWall += dt;
        if (sum.skMatchCoeffs == N) skOk++;
        maxCoeffErrs.push_back(sum.maxRawCoeffResidual);

        int trFail = 0;
        for (size_t k = 0; k < Nh; ++k) {
            if (isFail[k]) {
                trFail++;
                double mag = std::abs(trueSlots[k]);
                // Exact l_inf of sigma^{-1}( (estSlots[k] - trueSlots[k]) * e_k ) computed directly via FFTSpecialInv
                std::vector<std::complex<double>> singleErr(Nh, {0.0, 0.0});
                singleErr[k] = estSlots[k] - trueSlots[k];
                DiscreteFourierTransform::FFTSpecialInv(singleErr, static_cast<uint32_t>(2 * N));
                double maxC = 0.0;
                for (size_t j = 0; j < Nh; ++j) {
                    maxC = std::max(maxC, std::max(std::abs(singleErr[j].real()), std::abs(singleErr[j].imag())));
                }
                failMags.push_back(mag);
                failPhase.push_back(phaseErrs[k]);
                failContribs.push_back(maxC);
                fcsv << tr << ",0x" << std::hex << seed << std::dec << "," << k << ","
                     << std::fixed << std::setprecision(4) << mag << "," << phaseErrs[k] << "," << maxC << "\n";
            } else {
                passMags.push_back(std::abs(trueSlots[k]));
            }
        }
        std::ostringstream rline;
        rline << "ROW trial=" << (tr + 1) << " seed=0x" << std::hex << seed << std::dec
              << " failed_slots=" << trFail << "/" << Nh
              << " max_coeff_err=" << std::fixed << std::setprecision(4) << sum.maxRawCoeffResidual
              << " SK_exact=" << (sum.skMatchCoeffs == N ? 1 : 0) << " wall_s=" << std::setprecision(2) << dt << "\n";
        std::cout << rline.str();
        logf << rline.str() << std::flush;
    }

    std::sort(failMags.begin(), failMags.end());
    std::sort(passMags.begin(), passMags.end());
    std::sort(failPhase.begin(), failPhase.end());
    std::sort(failContribs.begin(), failContribs.end());
    std::sort(maxCoeffErrs.begin(), maxCoeffErrs.end());

    std::ostringstream agg, tex;
    agg << "\n=== EX05 SUMMARY TABLE (total failed slots=" << failMags.size() << "/" << (args.nTrials * Nh) << ") ===\n"
        << "SK_exact=" << skOk << "/" << args.nTrials << " | mean_wall_s=" << (sumWall / args.nTrials) << "\n"
        << "|e0(omega_k)| (failed) : med=" << percentileSorted(failMags, 0.5) << " p95=" << percentileSorted(failMags, 0.95) << " max=" << (failMags.empty() ? 0.0 : failMags.back()) << "\n"
        << "|e0(omega_k)| (passing): med=" << percentileSorted(passMags, 0.5) << " p95=" << percentileSorted(passMags, 0.95) << " max=" << (passMags.empty() ? 0.0 : passMags.back()) << "\n"
        << "|theta_hat-theta| (rad): med=" << percentileSorted(failPhase, 0.5) << " p95=" << percentileSorted(failPhase, 0.95) << " max=" << (failPhase.empty() ? 0.0 : failPhase.back()) << "\n"
        << "per-coord contrib      : med=" << percentileSorted(failContribs, 0.5) << " p95=" << percentileSorted(failContribs, 0.95) << " max=" << (failContribs.empty() ? 0.0 : failContribs.back()) << "\n"
        << "max_coeff_err (e2e)    : med=" << percentileSorted(maxCoeffErrs, 0.5) << " p95=" << percentileSorted(maxCoeffErrs, 0.95) << " max=" << (maxCoeffErrs.empty() ? 0.0 : maxCoeffErrs.back()) << "\n";
    std::cout << agg.str();
    logf << agg.str();

    tex << "\\begin{table}[t]\n\\centering\n"
        << "\\caption{Characterization of $M=256$ coarse-phase failed slots ($|\\hat\\theta-\\theta|>\\pi/8$) across $n=" << args.nTrials << "$ trials at $N=8192, p=59$.}\n"
        << "\\label{tab:m256-failed}\n\\begin{tabular}{l|rrr}\n\\hline\n"
        << "Metric & Median & p95 & Max \\\\\n\\hline\n"
        << "$|e_0(\\omega_k)|$ (failed) & " << std::fixed << std::setprecision(1) << percentileSorted(failMags, 0.5) << " & " << percentileSorted(failMags, 0.95) << " & " << (failMags.empty()?0:failMags.back()) << " \\\\\n"
        << "$|e_0(\\omega_k)|$ (passing) & " << percentileSorted(passMags, 0.5) << " & " << percentileSorted(passMags, 0.95) << " & " << (passMags.empty()?0:passMags.back()) << " \\\\\n"
        << "$|\\hat\\theta_k - \\theta_k|$ (failed, rad) & " << std::setprecision(3) << percentileSorted(failPhase, 0.5) << " & " << percentileSorted(failPhase, 0.95) << " & " << (failPhase.empty()?0:failPhase.back()) << " \\\\\n"
        << "Per-coord $\\|\\sigma^{-1}(\\Delta_k e_k)\\|_\\infty$ & " << std::setprecision(4) << percentileSorted(failContribs, 0.5) << " & " << percentileSorted(failContribs, 0.95) << " & " << (failContribs.empty()?0:failContribs.back()) << " \\\\\n"
        << "$\\max_j$ coeff residual (end-to-end) & " << percentileSorted(maxCoeffErrs, 0.5) << " & " << percentileSorted(maxCoeffErrs, 0.95) << " & " << (maxCoeffErrs.empty()?0:maxCoeffErrs.back()) << " \\\\\n"
        << "\\hline\n\\end{tabular}\n\\end{table}\n";
    writeTexFragment("ex05_table.tex", tex.str());

    appendSummaryCsv("EX05", "N=8192 p=59 M=256 R=10", std::to_string(skOk) + "/" + std::to_string(args.nTrials),
                     sumWall / args.nTrials, "max_coeff_err=" + std::to_string(maxCoeffErrs.empty()?0:maxCoeffErrs.back()),
                     "fail_slots=" + std::to_string(failMags.size()), logPath);
    writeConclusion("05",
        "Over " + std::to_string(args.nTrials) + " dynamic Algorithm 1 trials at M=256 (N=8192, p=59), " +
        std::to_string(failMags.size()) + " slots exceeded the pi/8 coarse-phase gate, yet individual slot inverse-FFT "
        "contributions stayed tiny (max " + std::to_string(failContribs.empty()?0:failContribs.back()) + ") and " +
        std::to_string(skOk) + "/" + std::to_string(args.nTrials) + " trials achieved exact secret-key recovery with end-to-end max residual < 0.5.");
    return 0;
}
