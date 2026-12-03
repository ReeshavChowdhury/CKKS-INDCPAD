#include "ex_common.hpp"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    const int R = 13, v = 5, rVote = 8, sv = 5;
    const double fBits = 50.0;

    std::string logPath = std::string(kLogsDir) + "/exp_ex01_stressed_50trials.log";
    std::string slotCsvPath = std::string(kLogsDir) + "/exp_ex01_per_slot.csv";
    std::ofstream logf(logPath);
    std::ofstream slotf(slotCsvPath);
    slotf << "trial,seed,k,phi_dom,c_axis_count,c_br_count,binary_count,c_sign_count,alpha_lo,alpha_hi,sign,sign_probe_correct\n";

    auto emitHeader = [&](std::ostream& os) {
        printExHeader(os, "EX01", N, p, "2^50", R, v, rVote, sv, args.nTrials, args.seedBase);
        os << "per_slot_trace_csv: " << slotCsvPath << "\n";
    };
    emitHeader(std::cout);
    emitHeader(logf);

    auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, fBits, FIXEDAUTO, HEStd_128_classic);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double dpFloodStd = std::pow(2.0, fBits);

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> vec(Nh, 0.0); vec[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(vec);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    int skOk = 0, pkOk = 0, cap5Cnt = 0;
    double sumW = 0.0, sumWUsed = 0.0, sumQSlot = 0.0, sumWall = 0.0, sumWrongRef = 0.0;
    size_t totCands = 0, totSFP = 0, totPkFA = 0;

    for (int tr = 0; tr < args.nTrials; ++tr) {
        uint64_t seed = args.seedBase + static_cast<uint64_t>(tr);
        auto r = RunAlg2DetailedTrial(cc, ptUnits, slotFactors, ptZero, dpFloodStd, actualP,
                                      R, v, rVote, sv, true /*enableW6Fallback*/, true /*keepSlotTraces*/);
        for (const auto& s : r.slots) {
            slotf << tr << ",0x" << std::hex << seed << std::dec << "," << s.k << ","
                  << std::fixed << std::setprecision(4) << s.phiDom << ","
                  << s.cAxis << "," << s.cBr << "," << s.cBin << "," << s.cSign << ","
                  << std::scientific << std::setprecision(4) << s.alphaLo << "," << s.alphaHi << ","
                  << s.sign << "," << (s.signCorrect ? 1 : 0) << "\n";
        }
        if (r.skExact) skOk++;
        if (r.pkPass) pkOk++;
        if (r.cap5Ex) cap5Cnt++;
        sumW += r.wTrue; sumWUsed += r.wUsed; sumQSlot += r.qPerSlot; sumWall += r.wallS; sumWrongRef += r.wrongRef;
        totCands += r.candsTested; totSFP += r.scalarFPs; totPkFA += r.pkFAs;

        std::ostringstream row;
        row << "ROW trial=" << std::setw(2) << (tr + 1)
            << " seed=0x" << std::uppercase << std::hex << seed << std::dec << std::nouppercase
            << " wrongRef=" << std::setw(5) << r.wrongRef
            << " wTrue=" << std::setw(2) << r.wTrue
            << " wUsed=" << std::setw(2) << r.wUsed
            << " maxWatt=" << r.maxWatt
            << " cap5Ex=" << (r.cap5Ex ? 1 : 0)
            << " pkLogInf=" << std::fixed << std::setprecision(2) << r.pkLogInf
            << " pkPass=" << (r.pkPass ? 1 : 0)
            << " SK_exact=" << (r.skExact ? 1 : 0)
            << " wall_s=" << r.wallS
            << " total_queries_per_slot=" << r.qPerSlot
            << " c_axis=" << (static_cast<double>(r.qAxisTot) / Nh)
            << " c_br=" << (static_cast<double>(r.qBrTot) / Nh)
            << " B=" << (static_cast<double>(r.qBinTot) / Nh)
            << " c_sign=" << (static_cast<double>(r.qSignTot) / Nh) << "\n";
        std::cout << row.str();
        logf << row.str() << std::flush;
    }

    auto [cpLo, cpHi] = clopperPearsonCI(skOk, args.nTrials);
    double meanWall = sumWall / args.nTrials;
    double meanW = sumW / args.nTrials;
    double meanQ = sumQSlot / args.nTrials;

    std::ostringstream agg;
    agg << "\n=== EX01 AGGREGATE ===\n"
        << "SK_exact: " << skOk << "/" << args.nTrials << " (" << std::fixed << std::setprecision(1)
        << (100.0 * skOk / args.nTrials) << "%), 95% Clopper-Pearson CI: ["
        << std::setprecision(4) << cpLo << ", " << cpHi << "]\n"
        << "mean_w_true: " << std::setprecision(3) << meanW
        << ", mean_w_used: " << (sumWUsed / args.nTrials)
        << ", cap5Ex: " << cap5Cnt << "/" << args.nTrials << "\n"
        << "mean_queries_per_slot: " << std::setprecision(2) << meanQ
        << " (" << (meanQ / 2.0) << "*N), mean_wrongRef: " << (sumWrongRef / args.nTrials)
        << ", mean_wall_s: " << meanWall << "\n"
        << "Tower0_totals: cands=" << totCands << ", scalarFPs=" << totSFP << ", pkFA=" << totPkFA << "\n";
    std::cout << agg.str();
    logf << agg.str();

    std::ostringstream sr, m1, m2;
    sr << skOk << "/" << args.nTrials;
    m1 << "q/slot=" << std::fixed << std::setprecision(2) << meanQ << " w_true=" << std::setprecision(2) << meanW;
    m2 << "CP95=[" << std::setprecision(3) << cpLo << "," << cpHi << "]";
    appendSummaryCsv("EX01", "N=8192 p=59 f=2^50 R=13 v=5 r_vote=8 sv=5", sr.str(), meanWall, m1.str(), m2.str(), logPath);

    std::ostringstream conc;
    conc << "Across " << args.nTrials << " independent trials at (N=8192, p=59, sigma_flood=2^50, R=13, v=5, r_vote=8, s_v=5) "
         << "with Tier-0 fallback (w<=6), Algorithm 2 achieved " << skOk << "/" << args.nTrials << " ("
         << std::fixed << std::setprecision(1) << (100.0 * skOk / args.nTrials) << "%, 95% Clopper-Pearson CI ["
         << std::setprecision(3) << cpLo << ", " << cpHi << "]) exact secret-key recovery, mean w_true="
         << std::setprecision(2) << meanW << ", " << meanQ << " queries/slot (" << (meanQ / 2.0) << "*N), and "
         << totPkFA << " public-key false accepts at " << meanWall << " s/trial.";
    writeConclusion("01", conc.str());
    return 0;
}
