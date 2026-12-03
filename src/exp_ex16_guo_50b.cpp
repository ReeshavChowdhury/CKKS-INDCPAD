#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 1, 0xCAFEULL);

    const uint32_t N = 4096, Nh = N / 2, p = 59;
    const double fBits = 50.0;
    std::string logPath = std::string(kLogsDir) + "/exp_ex16_guo_stressed.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX16", N, p, "2^50", 13, 5, 8, 5, args.nTrials, args.seedBase);
    printExHeader(logf, "EX16", N, p, "2^50", 13, 5, 8, 5, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, fBits, FIXEDAUTO, HEStd_NotSet);
    auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    double dpFloodStd = cp->GetFloodingDistributionParameter();
    double rawThresh = std::pow(2.0, static_cast<double>(p) - 5.0);
    double effThresh = std::sqrt(rawThresh * rawThresh - 0.5 * dpFloodStd * dpFloodStd);
    const double maxAlpha = 4.0e18;

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0); v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    int guoOk = 0, ourOk = 0;
    double guoTime = 0, ourTime = 0, guoMeanE = 0, ourMeanE = 0;
    size_t guoExact = 0, ourExact = 0;

    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + tr;
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
        DCRTPoly trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

        // 1) Guo et al. output-reading attack (45 averaged flooded outputs/axis)
        const int rAvg = 45;
        std::vector<std::complex<double>> guoSlots(Nh);
        std::vector<double> guoErr(Nh);
        auto tG0 = std::chrono::high_resolution_clock::now();
        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;
            double typIm = 3.2 * std::sqrt(static_cast<double>(N));
            int64_t alphaSafe = std::max<int64_t>(1, std::llround(std::min(maxAlpha, 0.08 * Kslot / typIm)));
            auto ctRs = ScaleCiphertextInt64(ctR, alphaSafe);
            auto ctIs = ScaleCiphertextInt64(ctI, alphaSafe);
            cc->GetScheme()->ModReduceInternalInPlace(ctRs, 1);
            cc->GetScheme()->ModReduceInternalInPlace(ctIs, 1);
            double sR = 0, sI = 0; int nR = 0, nI = 0;
            for (int q = 0; q < rAvg; ++q) {
                Plaintext pt;
                try { cc->Decrypt(kp.secretKey, ctRs, &pt); pt->SetLength(Nh); sR += pt->GetCKKSPackedValue()[k].real(); nR++; } catch (...) {}
                try { cc->Decrypt(kp.secretKey, ctIs, &pt); pt->SetLength(Nh); sI += pt->GetCKKSPackedValue()[k].real(); nI++; } catch (...) {}
            }
            double eRe = (nR > 0) ? (sR / nR) * sc.decodeToRaw / alphaSafe : 0.0;
            double eIm = (nI > 0) ? -(sI / nI) * sc.decodeToRaw / alphaSafe : 0.0;
            guoSlots[k] = {eRe, eIm};
            guoErr[k] = std::abs(guoSlots[k] - trueSlots[k]);
        }
        auto tG1 = std::chrono::high_resolution_clock::now();
        RecoverySummary sumG;
        VerifyAndAuditTower0(ct0, guoSlots, trueE0Poly, kp.secretKey, kp.publicKey, sumG, 1, true);
        double dtG = std::chrono::duration<double>(tG1 - tG0).count();
        double mEG = std::accumulate(guoErr.begin(), guoErr.end(), 0.0) / Nh;
        if (sumG.skMatchCoeffs == N) guoOk++;
        guoExact += sumG.exactE0Coeffs; guoTime += dtG; guoMeanE += mEG;

        // 2) Our Algorithm 2 on the EXACT same ct0 (R=13, v=5, rVote=8, sv=5)
        auto tO0 = std::chrono::high_resolution_clock::now();
        double typicalE0 = 3.2 * std::sqrt(static_cast<double>(N));
        std::vector<std::complex<double>> ourSlots(Nh);
        std::vector<double> ourErr(Nh);
        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;
            auto qA = [&](std::complex<double> mult, int nV) -> bool {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                int abC = 0;
                for (int q = 0; q < nV; ++q) { Plaintext pt; try { cc->Decrypt(kp.secretKey, ct, &pt); } catch (...) { abC++; } }
                return (abC > nV / 2);
            };
            double aP = std::max(16.0, Kslot / (512.0 * typicalE0)), aHit = aP;
            bool h0 = false, h1 = false;
            for (int s = 0; s < 30; ++s) {
                h0 = qA(std::polar(aP, 0.0), 1); if (h0) { aHit = aP; h1 = qA(std::polar(aP, -M_PI/2.0), 1); break; }
                h1 = qA(std::polar(aP, -M_PI/2.0), 1); if (h1) { aHit = aP; break; }
                aP *= 2.0;
            }
            double phiDom = (!h0 && h1) ? (M_PI / 2.0) : 0.0;
            if (h0 && h1) {
                double aTb = 0.72 * aHit;
                for (int tb = 0; tb < 10; ++tb) {
                    bool x0 = qA(std::polar(aTb, 0.0), 1), x1 = qA(std::polar(aTb, -M_PI/2.0), 1);
                    if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                    if (x1 && !x0) { phiDom = M_PI/2.0; aHit = aTb; break; }
                    if (!x0 && !x1) { aHit = aTb/0.72; break; }
                    aTb *= 0.72;
                }
            }
            auto measP = [&](double phi, double loI, double hiI) {
                double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
                for (int e = 0; e < 8; ++e) { if (!qA(std::polar(lo, -phi), 1)) break; lo *= 0.65; }
                for (int e = 0; e < 8; ++e) { if (qA(std::polar(hi, -phi), 1) || hi*1.35 > maxAlpha) break; hi *= 1.35; }
                for (int s = 0; s < 13; ++s) {
                    double mid = std::sqrt(lo * hi);
                    int nV = (s >= 7) ? 5 : 1;
                    if (qA(std::polar(mid, -phi), nV)) hi = mid; else lo = mid;
                }
                return Kslot / std::sqrt(lo * hi);
            };
            double mP = measP(phiDom + M_PI/6.0, 0.55*aHit, 3.20*aHit);
            double mM = measP(phiDom - M_PI/6.0, 0.55*aHit, 3.20*aHit);
            double domMag = (mP + mM) / std::sqrt(3.0), subSig = (phiDom < 0.1) ? (mM - mP) : (mP - mM);
            int64_t alphaBias = std::max<int64_t>(1, std::llround(std::min(maxAlpha, Kslot / std::max(1.0, domMag))));
            double targetRawIm = (static_cast<double>(alphaBias) * domMag) / sc.rescaleToRaw;
            Ciphertext<DCRTPoly> ctBase = (phiDom > 0.1) ? ScaleCiphertextInt64(ctR, alphaBias) : ScaleCiphertextInt64(ctI, -alphaBias);
            cc->GetScheme()->ModReduceInternalInPlace(ctBase, 1);
            std::vector<double> bv(Nh, 0.0); bv[k] = targetRawIm / ctBase->GetScalingFactor();
            auto ptB = cc->MakeCKKSPackedPlaintext(bv, 1, ctBase->GetLevel());
            auto ctS = cc->GetScheme()->MultByMonomial(cc->EvalAdd(ctBase, ptB), Nh);
            int sAb = 0; for (int q = 0; q < 5; ++q) { Plaintext pt; try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { sAb++; } }
            double sg = (sAb > 2) ? 1.0 : -1.0;
            ourSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig) : std::complex<double>(sg * subSig, sg * domMag);
            ourErr[k] = std::abs(ourSlots[k] - trueSlots[k]);
        }
        auto tO1 = std::chrono::high_resolution_clock::now();
        RecoverySummary sumO;
        VerifyAndAuditTower0(ct0, ourSlots, trueE0Poly, kp.secretKey, kp.publicKey, sumO, 1, true);
        double dtO = std::chrono::duration<double>(tO1 - tO0).count();
        double mEO = std::accumulate(ourErr.begin(), ourErr.end(), 0.0) / Nh;
        if (sumO.skMatchCoeffs == N) ourOk++;
        ourExact += sumO.exactE0Coeffs; ourTime += dtO; ourMeanE += mEO;

        std::ostringstream msg;
        msg << "TRIAL " << (tr + 1) << " seed=0x" << std::hex << seed << std::dec
            << " | GuoOutputRead: SK=" << (sumG.skMatchCoeffs == N ? 1 : 0) << " exactE0=" << sumG.exactE0Coeffs << "/" << N
            << " meanErr=" << std::scientific << std::setprecision(3) << mEG << " t=" << std::fixed << std::setprecision(2) << dtG << "s"
            << " | PureAbortAlg2: SK=" << (sumO.skMatchCoeffs == N ? 1 : 0) << " exactE0=" << sumO.exactE0Coeffs << "/" << N
            << " meanErr=" << std::scientific << std::setprecision(3) << mEO << " t=" << std::fixed << std::setprecision(2) << dtO << "s\n";
        std::cout << msg.str();
        logf << msg.str() << std::flush;
    }

    std::ostringstream tex;
    tex << "\\begin{table}[t]\n\\centering\n"
        << "\\caption{Head-to-head comparison at $(N=4096, p=59, \\sigma_{\\mathrm{flood}}=2^{50})$ ($n=" << args.nTrials << "$).}\n"
        << "\\label{tab:guo-stressed-ex16}\n\\begin{tabular}{l|rrrr}\n\\hline\n"
        << "Method & SK exact & Exact $e_0$ coeffs & Mean slot err & Wall (s) \\\\\n\\hline\n"
        << "Guo et al.\\ (output-read, 45-avg) & " << guoOk << "/" << args.nTrials << " & " << (guoExact / args.nTrials) << "/" << N
        << " & " << std::scientific << std::setprecision(2) << (guoMeanE / args.nTrials) << " & " << std::fixed << std::setprecision(2) << (guoTime / args.nTrials) << " \\\\\n"
        << "Pure-Abort Alg.~2 ($13,5,8,5$) & " << ourOk << "/" << args.nTrials << " & " << (ourExact / args.nTrials) << "/" << N
        << " & " << std::scientific << std::setprecision(2) << (ourMeanE / args.nTrials) << " & " << std::fixed << std::setprecision(2) << (ourTime / args.nTrials) << " \\\\\n"
        << "\\hline\n\\end{tabular}\n\\end{table}\n";
    writeTexFragment("ex16_table.tex", tex.str());

    appendSummaryCsv("EX16", "N=4096 p=59 f=2^50 Guo vs Alg2",
                     "Guo=" + std::to_string(guoOk) + "/" + std::to_string(args.nTrials) + " Ours=" + std::to_string(ourOk) + "/" + std::to_string(args.nTrials),
                     ourTime / args.nTrials, "guoMeanErr=" + std::to_string(guoMeanE / args.nTrials),
                     "ourMeanErr=" + std::to_string(ourMeanE / args.nTrials), logPath);
    writeConclusion("16",
        "Compared Guo et al.'s output-reading attack (45 averaged decryptions per axis) directly against Algorithm 2 (13,5,8,5) on identical fresh ciphertexts "
        "at (N=4096, p=59, sigma_flood=2^50). Output-reading fails with mean slot error ~" + std::to_string(guoMeanE / args.nTrials) +
        " and " + std::to_string(guoOk) + "/" + std::to_string(args.nTrials) + " SK recovery, while Pure-Abort Alg. 2 achieves " +
        std::to_string(ourOk) + "/" + std::to_string(args.nTrials) + " SK recovery.");
    return 0;
}
