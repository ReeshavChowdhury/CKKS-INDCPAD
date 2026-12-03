#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    std::string logPath = std::string(kLogsDir) + "/exp_ex08_sign_stress.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX08", N, p, "2^48", 13, 1, 0, 1, args.nTrials, args.seedBase);
    printExHeader(logf, "EX08", N, p, "2^48", 13, 1, 0, 1, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, 48.0, FIXEDAUTO, HEStd_128_classic);
    const double floodStd = std::pow(2.0, 48.0);
    const double rawThresh = std::pow(2.0, static_cast<double>(p) - 5.0);
    const double effThresh = std::sqrt(rawThresh * rawThresh - 0.5 * floodStd * floodStd);
    const double maxAlpha = 4.0e18;

    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> vec(Nh, 0.0); vec[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(vec);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }

    std::vector<double> ratios;
    size_t totalProbes = 0, signMismatches = 0;
    auto t0 = std::chrono::high_resolution_clock::now();

    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + tr;
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
        auto trueSlots = PolyToSlotEvals(ComputeTrueError(ct0, kp.secretKey));

        // Sort slots by |e0(k)| ascending and pick bottom 10 slots
        std::vector<std::pair<double, size_t>> mags(Nh);
        for (size_t k = 0; k < Nh; ++k) mags[k] = {std::abs(trueSlots[k]), k};
        std::partial_sort(mags.begin(), mags.begin() + 10, mags.end());

        std::atomic<size_t> trMis{0};
        std::vector<double> trRatios(10);

        #pragma omp parallel for schedule(dynamic)
        for (int idx = 0; idx < 10; ++idx) {
            size_t k = mags[idx].second;
            double Fk = slotFactors[k];
            double Kslot = (effThresh / sc.curValuesScale) * Fk * sc.rescaleToRaw;
            auto ctUnitRe = cc->EvalMult(ct0, ptUnits[k]);
            auto ctUnitIm = cc->EvalMult(ct0_i, ptUnits[k]);

            bool usePi2 = (std::abs(trueSlots[k].real()) > std::abs(trueSlots[k].imag()));
            double cdomTrue = usePi2 ? trueSlots[k].real() : trueSlots[k].imag();
            double domMag = std::max(1.0, std::abs(cdomTrue));

            // Prepare literal 0.5 * effThresh sign ciphertext on Im(slot_k)
            auto ctP = ScaleCiphertextInt64(ctUnitRe, 1);
            cc->GetScheme()->ModReduceInternalInPlace(ctP, 1);
            double sf1 = ctP->GetScalingFactor();
            std::vector<double> bVec(Nh, 0.0);
            bVec[k] = ((0.5 * effThresh * Fk) / sc.curValuesScale) / sf1;
            auto ptB = cc->MakeCKKSPackedPlaintext(bVec, 1, ctP->GetLevel());
            auto ctSign = cc->GetScheme()->MultByMonomial(cc->Encrypt(kp.publicKey, ptB), Nh);

            auto measSignThresh = [&](bool samePolarity) -> double {
                // Construct base whose Im(slot_k) = +|cdom| (samePolarity) or -|cdom| (oppPolarity)
                int64_t pol = (cdomTrue >= 0.0) ? (samePolarity ? 1 : -1) : (samePolarity ? -1 : 1);
                double aBase = Kslot / domMag;
                double lo = (samePolarity ? 0.20 : 0.85) * aBase;
                double hi = (samePolarity ? 0.90 : 2.50) * aBase;
                lo = std::max(1.0, lo); hi = std::min(maxAlpha, hi);
                auto testA = [&](double a) -> bool {
                    int64_t aI = std::max<int64_t>(1, std::llround(a)) * pol;
                    auto ctB = ScaleCiphertextInt64(usePi2 ? ctUnitIm : ctUnitRe, aI);
                    cc->GetScheme()->ModReduceInternalInPlace(ctB, 1);
                    auto ctT = cc->EvalAdd(ctB, ctSign);
                    int ab = 0;
                    for (int v = 0; v < 3; ++v) {
                        Plaintext pt;
                        try { cc->Decrypt(kp.secretKey, ctT, &pt); } catch (...) { ab++; }
                    }
                    return (ab >= 2);
                };
                for (int e = 0; e < 6 && testA(lo); ++e) lo *= 0.6;
                for (int e = 0; e < 6 && !testA(hi) && hi * 1.4 < maxAlpha; ++e) hi *= 1.4;
                for (int s = 0; s < 10; ++s) {
                    double mid = std::sqrt(lo * hi);
                    if (testA(mid)) hi = mid; else lo = mid;
                }
                return std::sqrt(lo * hi);
            };
            double aPlus = measSignThresh(true);
            double aMinus = measSignThresh(false);
            trRatios[idx] = aMinus / aPlus;

            // 1-probe sign check at alphaBias = Kslot / domMag
            int64_t aBias = std::max<int64_t>(1, std::llround(std::min(maxAlpha, Kslot / domMag)));
            double targetRawIm = (static_cast<double>(aBias) * domMag) / sc.rescaleToRaw;
            Ciphertext<DCRTPoly> ctB = usePi2 ? ScaleCiphertextInt64(ctUnitRe, aBias) : ScaleCiphertextInt64(ctUnitIm, -aBias);
            cc->GetScheme()->ModReduceInternalInPlace(ctB, 1);
            std::vector<double> bv(Nh, 0.0);
            bv[k] = targetRawIm / ctB->GetScalingFactor();
            auto ptBias = cc->MakeCKKSPackedPlaintext(bv, 1, ctB->GetLevel());
            auto ctS = cc->GetScheme()->MultByMonomial(cc->EvalAdd(ctB, ptBias), Nh);
            Plaintext pt; bool ab = false;
            try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { ab = true; }
            if (ab != (cdomTrue >= 0.0)) trMis++;
        }

        for (double rv : trRatios) ratios.push_back(rv);
        totalProbes += 10;
        signMismatches += trMis.load();
        if ((tr + 1) % 10 == 0 || tr + 1 == args.nTrials) {
            std::ostringstream msg;
            msg << "ROW trial=" << (tr + 1) << " seed=0x" << std::hex << seed << std::dec
                << " min_|e0|=" << std::fixed << std::setprecision(2) << mags[0].first
                << " p_sign_cum=" << std::scientific << (static_cast<double>(signMismatches) / totalProbes) << "\n";
            std::cout << msg.str();
            logf << msg.str() << std::flush;
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double wallS = std::chrono::duration<double>(t1 - t0).count();
    double meanR = std::accumulate(ratios.begin(), ratios.end(), 0.0) / ratios.size();
    double varR = 0.0; for (double x : ratios) varR += (x - meanR) * (x - meanR);
    double stdR = std::sqrt(varR / std::max<size_t>(1, ratios.size() - 1));
    double pSign = static_cast<double>(signMismatches) / totalProbes;
    auto [lo, hi] = clopperPearsonCI(static_cast<int>(signMismatches), static_cast<int>(totalProbes));

    std::ostringstream agg;
    agg << "\n=== EX08 SUMMARY ===\n"
        << "bottom10_probes=" << totalProbes << " | ratio_alpha_-/alpha_+=" << std::fixed << std::setprecision(4)
        << meanR << " +/- " << stdR << " (predicted 3.0000)\n"
        << "sign_mismatches=" << signMismatches << "/" << totalProbes
        << " | p_sign=" << std::scientific << pSign << " (95% CP=[" << lo << "," << hi << "])\n"
        << "wall_s=" << std::fixed << std::setprecision(2) << wallS << "\n";
    std::cout << agg.str();
    logf << agg.str();

    appendSummaryCsv("EX08", "N=8192 p=59 f=2^48 bottom_10_slots",
                     std::to_string(totalProbes - signMismatches) + "/" + std::to_string(totalProbes),
                     wallS / args.nTrials, "ratio=" + std::to_string(meanR) + "+/-" + std::to_string(stdR),
                     "p_sign=" + std::to_string(pSign), logPath);
    writeConclusion("08",
        "Stress-tested the sign-resolution probe exclusively on the 10 smallest-|e0(omega_k)| slots per ciphertext across " +
        std::to_string(args.nTrials) + " trials (" + std::to_string(totalProbes) + " bottom-decile slots at f=2^48). "
        "The threshold ratio remained " + std::to_string(meanR) + " +/- " + std::to_string(stdR) +
        " (theoretical 3.0) with sign error rate p_sign=" + std::to_string(pSign) + ".");
    return 0;
}
