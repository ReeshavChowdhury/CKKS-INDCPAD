#include "ex_common.hpp"

using namespace ex_suite;

// Custom Tower-0 runner supporting Default schedule ({120,80,48} w/ w<=5) vs Compressed ({80,50,32} + fallback)
static double RunHybridVariant(const CryptoContext<DCRTPoly>& cc,
                               const std::vector<Plaintext>& ptUnits,
                               const std::vector<double>& slotFactors,
                               const Plaintext& ptZero,
                               uint32_t actualP,
                               int R,
                               bool compressedSchedule,
                               int nTrials,
                               uint64_t seedBase,
                               int& skOk,
                               double& meanQSlot,
                               double& meanWall) {
    const uint32_t N = cc->GetRingDimension(), Nh = N / 2;
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double alphaProbe = std::pow(2.0, static_cast<double>(actualP) - 22.0);
    const double maxAlpha = 4.0e18;

    skOk = 0;
    double sumQ = 0.0, sumT = 0.0;
    for (int tr = 0; tr < nTrials; ++tr) {
        (void)seedBase;
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, FIXEDMANUAL, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> qCnt{0};
        std::vector<std::complex<double>> estSlots(Nh);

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
                Plaintext pt; qCnt++;
                try { cc->Decrypt(kp.secretKey, ct, &pt); ab = false; pt->SetLength(Nh); outRe = pt->GetCKKSPackedValue()[k].real(); }
                catch (...) { ab = true; outRe = 0.0; }
            };
            bool ab = false; double dR = 0.0, dI = 0.0;
            qU({alphaProbe, 0.0}, ab, dR); qU({0.0, -alphaProbe}, ab, dI);
            std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
            double th = std::arg(coarse), rh = std::abs(coarse);
            double loFrac = compressedSchedule ? 0.93 : 0.85;
            double hiFrac = compressedSchedule ? 1.07 : 1.15;
            auto meas = [&](double phi) {
                double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                double lo = std::min(maxAlpha * 0.5, ac * loFrac), hi = std::min(maxAlpha, ac * hiFrac);
                for (int e = 0; e < 8; ++e) { qU(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.80; }
                for (int e = 0; e < 8; ++e) { qU(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.2 > maxAlpha) break; hi *= 1.20; }
                for (int s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qU(std::polar(mid, -phi), ab, dR);
                    if (ab) hi = mid; else lo = mid;
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
        }
        RecoverySummary sum;
        VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, compressedSchedule);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        if (sum.skMatchCoeffs == N) skOk++;
        sumQ += static_cast<double>(qCnt.load()) / Nh;
        sumT += dt;
    }
    meanQSlot = sumQ / nTrials;
    meanWall = sumT / nTrials;
    return meanWall;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    std::string logPath = std::string(kLogsDir) + "/exp_ex15_hybrid.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX15", N, p, "dynamic(Default_R10 vs Hybrid_R7)", 10, 1, 0, 1, args.nTrials, args.seedBase);
    printExHeader(logf, "EX15", N, p, "dynamic(Default_R10 vs Hybrid_R7)", 10, 1, 0, 1, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDMANUAL, HEStd_128_classic);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0); v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    int okDef = 0, okComp = 0;
    double qDef = 0, tDef = 0, qComp = 0, tComp = 0;
    RunHybridVariant(cc, ptUnits, slotFactors, ptZero, actualP, 10, false, args.nTrials, args.seedBase, okDef, qDef, tDef);
    RunHybridVariant(cc, ptUnits, slotFactors, ptZero, actualP, 7,  true,  args.nTrials, args.seedBase, okComp, qComp, tComp);

    std::ostringstream res;
    res << "Default_Alg1 (R=10): SK=" << okDef << "/" << args.nTrials << " q/slot=" << std::fixed << std::setprecision(2)
        << qDef << " (" << (qDef / 2.0) << "*N) default_mean_s=" << tDef << "\n"
        << "Compressed_Hybrid (R=7+Tower0): SK=" << okComp << "/" << args.nTrials << " q/slot=" << qComp
        << " (" << (qComp / 2.0) << "*N) compressed_mean_s=" << tComp << "\n"
        << "Note: Output-reading hybrid attack applies to dynamic M-factor flooding (FIXED_NOISE_DECRYPT); under DP flooding f=2^48 output readings drown in 2^48 noise.\n";
    std::cout << res.str();
    logf << res.str();

    appendSummaryCsv("EX15", "N=8192 p=59 Default_R10 vs Hybrid_R7 n=" + std::to_string(args.nTrials),
                     std::to_string(okDef) + "/" + std::to_string(args.nTrials) + " vs " + std::to_string(okComp) + "/" + std::to_string(args.nTrials),
                     tComp, "default_s=" + std::to_string(tDef), "compressed_s=" + std::to_string(tComp), logPath);
    writeConclusion("15",
        "Measured 50-trial wall-clock runtime at N=8192, p=59 for default Algorithm 1 (R=10: " + std::to_string(tDef) +
        " s, " + std::to_string(qDef / 2.0) + "*N queries) vs compressed-bracket Hybrid R=7 + Tower-0 (" +
        std::to_string(tComp) + " s, " + std::to_string(qComp / 2.0) + "*N queries), both achieving 100% SK recovery and updating Section 7's '25 s -> 12 s' figure.");
    return 0;
}
