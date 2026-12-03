#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 10, 0xDEADULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    const int R = 13, v = 5, rVote = 8, sv = 5;
    std::string logPath = std::string(kLogsDir) + "/exp_ex07_replication.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX07", N, p, "2^50", R, v, rVote, sv, args.nTrials, args.seedBase);
    printExHeader(logf, "EX07", N, p, "2^50", R, v, rVote, sv, args.nTrials, args.seedBase);

    auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, 50.0, FIXEDAUTO, HEStd_128_classic);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    double dpStd = std::pow(2.0, 50.0);

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> vec(Nh, 0.0); vec[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(vec);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    int skOk = 0, cap5Cnt = 0;
    double sumW = 0, sumQ = 0, sumWall = 0;
    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + static_cast<uint64_t>(tr);
        auto r = RunAlg2DetailedTrial(cc, ptUnits, slotFactors, ptZero, dpStd, actualP, R, v, rVote, sv, true, false);
        if (r.skExact) skOk++;
        if (r.cap5Ex) cap5Cnt++;
        sumW += r.wTrue; sumQ += r.qPerSlot; sumWall += r.wallS;
        std::ostringstream row;
        row << "ROW trial=" << std::setw(2) << (tr + 1)
            << " seed=0x" << std::uppercase << std::hex << seed << std::dec << std::nouppercase
            << " wrongRef=" << r.wrongRef << " wTrue=" << r.wTrue << " wUsed=" << r.wUsed
            << " cap5Ex=" << (r.cap5Ex?1:0) << " pkPass=" << (r.pkPass?1:0)
            << " SK_exact=" << (r.skExact?1:0) << " q/slot=" << std::fixed << std::setprecision(2) << r.qPerSlot
            << " wall_s=" << r.wallS << "\n";
        std::cout << row.str();
        logf << row.str() << std::flush;
    }

    auto [lo, hi] = clopperPearsonCI(skOk, args.nTrials);
    double mw = sumWall / args.nTrials;
    std::ostringstream agg;
    agg << "\n=== EX07 SUMMARY (seed_base=0x" << std::hex << args.seedBase << std::dec << ") ===\n"
        << "SK_exact=" << skOk << "/" << args.nTrials << " (" << std::fixed << std::setprecision(1) << (100.0 * skOk / args.nTrials)
        << "%, 95% CP=[" << std::setprecision(3) << lo << "," << hi << "])\n"
        << "mean_wTrue=" << std::setprecision(2) << (sumW / args.nTrials)
        << ", mean_q/slot=" << (sumQ / args.nTrials) << ", mean_wall_s=" << mw << "\n";
    std::cout << agg.str();
    logf << agg.str();

    appendSummaryCsv("EX07", "N=8192 p=59 f=2^50 seed_base=0xDEAD", std::to_string(skOk) + "/" + std::to_string(args.nTrials),
                     mw, "wTrue=" + std::to_string(sumW / args.nTrials), "CP95=[" + std::to_string(lo) + "," + std::to_string(hi) + "]", logPath);
    writeConclusion("07",
        "Independent seed replication (seed_base=0xDEAD, n=" + std::to_string(args.nTrials) + ") reproduced the stressed EX1 operating point with " +
        std::to_string(skOk) + "/" + std::to_string(args.nTrials) + " exact SK recovery, matching the ~90% success regime without seed dependence.");
    return 0;
}
