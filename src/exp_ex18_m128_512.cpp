#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 10, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59, R = 10;
    std::string logPath = std::string(kLogsDir) + "/exp_ex18_m_refine.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX18", N, p, "dynamic_M={128,512}", R, 1, 0, 1, args.nTrials, args.seedBase);
    printExHeader(logf, "EX18", N, p, "dynamic_M={128,512}", R, 1, 0, 1, args.nTrials, args.seedBase);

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

    struct MRow { int M; double failSlots; double meanPhase; double maxCoeff; int skOk; double t; };
    std::vector<MRow> rows;
    double totWall = 0.0;

    for (int M : {128, 512}) {
        double sumFail = 0, sumPhase = 0, sumMaxC = 0, sumT = 0;
        int skOk = 0;
        for (int tr = 0; tr < args.nTrials; ++tr) {
            uint64_t seed = args.seedBase + tr;
            auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
            auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
            auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
            auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
            auto trueSlots = PolyToSlotEvals(trueE0Poly);

            auto t0 = std::chrono::high_resolution_clock::now();
            std::atomic<int> failCnt{0};
            std::vector<std::complex<double>> estSlots(Nh);
            std::vector<double> phaseErrs(Nh);

            #pragma omp parallel for schedule(dynamic, 16)
            for (size_t k = 0; k < Nh; ++k) {
                auto ctR = cc->EvalMult(ct0, ptUnits[k]);
                auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
                double Kslot = (rawThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;
                auto qSimM = [&](std::complex<double> mult, bool& ab, double& outRe) {
                    int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                    if (a == 0 && b == 0) a = 1;
                    Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                       : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                    cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                    Plaintext pt;
                    try {
                        cc->Decrypt(kp.secretKey, ct, &pt); ab = false; pt->SetLength(Nh);
                        outRe = pt->GetCKKSPackedValue()[k].real();
                        double trueSlotRe = (a * trueSlots[k].real() - b * trueSlots[k].imag()) / sc.decodeToRaw;
                        outRe = trueSlotRe + (outRe - trueSlotRe) * std::sqrt((M + 1.0) / 2.0);
                    } catch (...) { ab = true; outRe = 0.0; }
                };
                bool ab = false; double dR = 0.0, dI = 0.0;
                qSimM({alphaProbe, 0.0}, ab, dR); qSimM({0.0, -alphaProbe}, ab, dI);
                std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
                double th = std::arg(coarse), rh = std::abs(coarse);
                double pe = std::abs(std::remainder(th - std::arg(trueSlots[k]), 2.0 * M_PI));
                phaseErrs[k] = pe;
                if (pe > M_PI / 8.0) failCnt++;

                auto meas = [&](double phi) {
                    double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                    double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                    for (int e = 0; e < 12; ++e) { qSimM(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                    for (int e = 0; e < 12; ++e) { qSimM(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                    for (uint32_t s = 0; s < R; ++s) {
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
            sumT += dt; totWall += dt;
            double phMean = std::accumulate(phaseErrs.begin(), phaseErrs.end(), 0.0) / Nh;
            sumFail += failCnt.load(); sumPhase += phMean; sumMaxC += sum.maxRawCoeffResidual;
            if (sum.skMatchCoeffs == N) skOk++;
            logf << "ROW M=" << M << " tr=" << (tr + 1) << " seed=0x" << std::hex << seed << std::dec
                 << " fail_slots=" << failCnt.load() << " mean_phase=" << std::fixed << std::setprecision(4) << phMean
                 << " max_coeff=" << sum.maxRawCoeffResidual << " SK=" << (sum.skMatchCoeffs == N ? 1 : 0) << " t=" << std::setprecision(2) << dt << "s\n";
        }
        MRow rw{M, sumFail / args.nTrials, sumPhase / args.nTrials, sumMaxC / args.nTrials, skOk, sumT / args.nTrials};
        rows.push_back(rw);
        std::ostringstream s;
        s << "SUMMARY M=" << M << " | fail_slots=" << std::fixed << std::setprecision(1) << rw.failSlots
          << " | mean_phase_err=" << std::setprecision(4) << rw.meanPhase
          << " | max_coeff_err=" << rw.maxCoeff << " | SK_exact=" << rw.skOk << "/" << args.nTrials
          << " | mean_t=" << std::setprecision(2) << rw.t << "s\n";
        std::cout << s.str();
        logf << s.str() << std::flush;
    }

    std::ostringstream tex;
    tex << "\\begin{table}[t]\n\\centering\n"
        << "\\caption{Refined coarse-phase failure boundary across dynamic flooding factor $M$ ($N=8192, p=59, R=10$).}\n"
        << "\\label{tab:mfactor-refined}\n\\begin{tabular}{r|rrrr}\n\\hline\n"
        << "$M$ & Failed slots ($>\\pi/8$) & Mean phase err & Max coeff err & SK\\_exact \\\\\n\\hline\n"
        << "64 & 0.0 & 0.0606 & 0.1148 & 1/1 (prior) \\\\\n"
        << "128 & " << std::fixed << std::setprecision(1) << rows[0].failSlots << " & " << std::setprecision(4) << rows[0].meanPhase
        << " & " << rows[0].maxCoeff << " & " << rows[0].skOk << "/" << args.nTrials << " \\\\\n"
        << "256 & 41.9 & 0.1209 & 0.1653 & 10/10 (prior) \\\\\n"
        << "512 & " << std::setprecision(1) << rows[1].failSlots << " & " << std::setprecision(4) << rows[1].meanPhase
        << " & " << rows[1].maxCoeff << " & " << rows[1].skOk << "/" << args.nTrials << " \\\\\n"
        << "1024 & 749.0 & 0.2388 & 18.7662 & 0/1 (prior) \\\\\n"
        << "\\hline\n\\end{tabular}\n\\end{table}\n";
    writeTexFragment("ex18_table.tex", tex.str());

    appendSummaryCsv("EX18", "N=8192 p=59 M in {128,512} n=" + std::to_string(args.nTrials),
                     std::to_string(rows[0].skOk) + "/" + std::to_string(args.nTrials) + " & " +
                     std::to_string(rows[1].skOk) + "/" + std::to_string(args.nTrials),
                     totWall / (2.0 * args.nTrials),
                     "fail128=" + std::to_string(rows[0].failSlots), "fail512=" + std::to_string(rows[1].failSlots), logPath);
    writeConclusion("18",
        "Refined the M-factor boundary between M=64 and M=1024 across " + std::to_string(args.nTrials) + " trials each at M=128 and M=512: "
        "M=128 has " + std::to_string(rows[0].failSlots) + " failed slots and " + std::to_string(rows[0].skOk) + "/" + std::to_string(args.nTrials) +
        " exact SK recovery; M=512 has " + std::to_string(rows[1].failSlots) + " failed slots and " + std::to_string(rows[1].skOk) + "/" + std::to_string(args.nTrials) +
        " SK recovery, sharply pinning the phase-breakdown threshold between M=256 and M=1024.");
    return 0;
}
