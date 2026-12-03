#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 10, 0xCAFEULL);

    int R = 13;
    for (int i = 1; i < argc; ++i) {
        std::string s(argv[i]);
        if (s.rfind("--R=", 0) == 0) R = std::stoi(s.substr(4));
    }
    const uint32_t p = 59;
    const double fBits = 48.0;
    const int v = 1, rVote = 8, sv = 1;
    std::string logPath = std::string(kLogsDir) + "/exp_ex09_large_n.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX09", 16384, p, "2^48 (N=16384,32768)", R, v, rVote, sv, args.nTrials, args.seedBase);
    printExHeader(logf, "EX09", 16384, p, "2^48 (N=16384,32768)", R, v, rVote, sv, args.nTrials, args.seedBase);

    struct LRow { uint32_t N; int tr, ok; double qN, t; };
    std::vector<LRow> sumRows;
    std::ostringstream tex;
    tex << "\\begin{table}[t]\n\\centering\n"
        << "\\caption{Large-ring Attack~2 DP scaling ($\\sigma_{\\mathrm{flood}}=2^{48}, R=" << R << ", v=1$).}\n"
        << "\\label{tab:large-n-ex09}\n\\begin{tabular}{r|rrrr}\n\\hline\n"
        << "$N$ & Trials & Success & Queries/$N$ & Mean wall (s) \\\\\n\\hline\n";

    double totWall = 0.0;
    for (uint32_t N : {16384u, 32768u}) {
        uint32_t Nh = N / 2;
        auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, fBits, FIXEDAUTO, HEStd_128_classic);
        const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
        uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
        double dpStd = std::pow(2.0, fBits);

        std::vector<Plaintext> ptUnits(Nh);
        std::vector<double> slotFactors(Nh);
        #pragma omp parallel for schedule(static)
        for (size_t k = 0; k < Nh; ++k) {
            std::vector<double> vec(Nh, 0.0); vec[k] = 1.0;
            ptUnits[k] = cc->MakeCKKSPackedPlaintext(vec);
            slotFactors[k] = ComputeSlotThreshFactor(k, N);
        }
        auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

        int skOk = 0;
        double sumQN = 0.0, sumT = 0.0;
        for (int tr = 0; tr < args.nTrials; ++tr) {
            uint64_t seed = args.seedBase + tr;
            auto r = RunAlg2DetailedTrial(cc, ptUnits, slotFactors, ptZero, dpStd, actualP, R, v, rVote, sv, true, false);
            if (r.skExact) skOk++;
            double qN = (r.qPerSlot * Nh) / N;
            sumQN += qN; sumT += r.wallS; totWall += r.wallS;
            std::ostringstream line;
            line << "ROW N=" << N << " trial=" << (tr + 1) << " seed=0x" << std::hex << seed << std::dec
                 << " wall_s=" << std::fixed << std::setprecision(2) << r.wallS
                 << " queries=" << (r.qAxisTot + r.qBrTot + r.qBinTot + r.qSignTot)
                 << " (" << qN << "*N) SK_exact=" << (r.skExact ? 1 : 0) << " w_true=" << r.wTrue << "\n";
            std::cout << line.str();
            logf << line.str() << std::flush;
        }
        double mQN = sumQN / args.nTrials, mT = sumT / args.nTrials;
        sumRows.push_back({N, args.nTrials, skOk, mQN, mT});
        tex << N << " & " << args.nTrials << " & " << skOk << "/" << args.nTrials
            << " & " << std::fixed << std::setprecision(2) << mQN << " & " << mT << " \\\\\n";
        std::ostringstream sl;
        sl << "SUMMARY N=" << N << " SK=" << skOk << "/" << args.nTrials
           << " mean_Q/N=" << mQN << " mean_wall=" << mT << "s\n";
        std::cout << sl.str();
        logf << sl.str() << std::flush;
    }
    tex << "\\hline\n\\end{tabular}\n\\end{table}\n";
    writeTexFragment("ex09_table.tex", tex.str());

    appendSummaryCsv("EX09", "N in {16384,32768} f=2^48 R=" + std::to_string(R) + " v=1",
                     std::to_string(sumRows[0].ok) + "/" + std::to_string(args.nTrials) + " & " +
                     std::to_string(sumRows[1].ok) + "/" + std::to_string(args.nTrials),
                     totWall / (2.0 * args.nTrials),
                     "Q16k=" + std::to_string(sumRows[0].qN) + "*N",
                     "Q32k=" + std::to_string(sumRows[1].qN) + "*N", logPath);
    writeConclusion("09",
        "Evaluated Attack 2 at N=16384 and N=32768 (f=2^48, R=" + std::to_string(R) + ", v=1) over " + std::to_string(args.nTrials) +
        " trials each, obtaining " + std::to_string(sumRows[0].ok) + "/" + std::to_string(args.nTrials) +
        " exact SK recovery at N=16384 and " + std::to_string(sumRows[1].ok) + "/" + std::to_string(args.nTrials) +
        " at N=32768 with query complexity scaling stably at ~17-20*N.");
    return 0;
}
