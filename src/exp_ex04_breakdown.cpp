#include "ex_common.hpp"
#include <regex>

using namespace ex_suite;

int main(int argc, char** argv) {
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);
    (void)args;
    std::string inLog = std::string(kLogsDir) + "/exp_ex01_stressed_50trials.log";
    std::string outLog = std::string(kLogsDir) + "/exp_ex04_breakdown.log";
    std::string outTex1 = std::string(kLogsDir) + "/exp_ex04_breakdown_table.tex";

    std::ifstream ifs(inLog);
    std::ofstream logf(outLog);
    printExHeader(logf, "EX04", 8192, 59, "2^50", 13, 5, 8, 5, 0, args.seedBase);

    if (!ifs.good()) {
        std::cerr << "[EX04] Missing " << inLog << ". Run exp_ex01 first.\n";
        logf << "ERROR: missing " << inLog << "\n";
        return 1;
    }

    struct Row { int tr; long wrongRef; int wTrue, wUsed, maxWatt, cap5Ex; double pkLogInf; int pkPass, skExact; double wall; };
    std::vector<Row> rows;
    std::string line;
    std::regex re("ROW trial=\\s*(\\d+) seed=0x[0-9A-Fa-f]+ wrongRef=\\s*(\\d+) wTrue=\\s*(\\d+) wUsed=\\s*(\\d+) maxWatt=(\\d+) cap5Ex=(\\d+) pkLogInf=([0-9.]+) pkPass=(\\d+) SK_exact=(\\d+) wall_s=([0-9.]+)");
    while (std::getline(ifs, line)) {
        std::smatch m;
        if (std::regex_search(line, m, re)) {
            rows.push_back({std::stoi(m[1]), std::stol(m[2]), std::stoi(m[3]), std::stoi(m[4]),
                            std::stoi(m[5]), std::stoi(m[6]), std::stod(m[7]), std::stoi(m[8]),
                            std::stoi(m[9]), std::stod(m[10])});
        }
    }

    std::ostringstream tex;
    tex << "\\begin{table}[t]\n\\centering\n"
        << "\\caption{Per-trial breakdown at the stressed cell $(N=8192, p=59, \\sigma_{\\mathrm{flood}}=2^{50}, n="
        << rows.size() << ")$.}\n\\label{tab:breakdown}\n"
        << "\\begin{tabular}{r|rrrrrrrrr}\n\\hline\n"
        << "Trial & wrongRef & $w_{\\text{true}}$ & $w_{\\text{used}}$ & maxWatt & cap5Ex & pkLogInf & pkPass & SK & Wall(s) \\\\\n\\hline\n";

    double sumWr = 0, sumWt = 0, sumWu = 0, sumMw = 0, sumWall = 0, sumPkInf = 0;
    int sumCap = 0, sumPk = 0, sumSk = 0;
    for (const auto& r : rows) {
        tex << r.tr << " & " << r.wrongRef << " & " << r.wTrue << " & " << r.wUsed << " & "
            << r.maxWatt << " & " << r.cap5Ex << " & " << std::fixed << std::setprecision(2) << r.pkLogInf
            << " & " << r.pkPass << " & " << (r.skExact ? "1" : "0") << " & " << r.wall << " \\\\\n";
        sumWr += r.wrongRef; sumWt += r.wTrue; sumWu += r.wUsed; sumMw += r.maxWatt;
        sumCap += r.cap5Ex; sumPkInf += r.pkLogInf; sumPk += r.pkPass; sumSk += r.skExact; sumWall += r.wall;
    }
    double nd = std::max<size_t>(1, rows.size());
    tex << "\\hline\n"
        << "Aggregate & " << std::fixed << std::setprecision(1) << (sumWr / nd)
        << " & " << std::setprecision(2) << (sumWt / nd) << " & " << (sumWu / nd)
        << " & " << (sumMw / nd) << " & " << sumCap << "/" << rows.size()
        << " & " << (sumPkInf / nd) << " & " << sumPk << "/" << rows.size()
        << " & " << sumSk << "/" << rows.size() << " & " << (sumWall / nd) << " \\\\\n"
        << "\\hline\n\\end{tabular}\n\\end{table}\n";

    { std::ofstream o1(outTex1); o1 << tex.str(); }
    writeTexFragment("ex04_table.tex", tex.str());
    logf << "Parsed " << rows.size() << " rows from " << inLog << " -> emitted " << outTex1 << "\n";
    appendSummaryCsv("EX04", "postprocess EX01 rows=" + std::to_string(rows.size()),
                     std::to_string(sumSk) + "/" + std::to_string(rows.size()), 0.0,
                     "mean_wTrue=" + std::to_string(sumWt / nd), "cap5Ex=" + std::to_string(sumCap), outLog);
    writeConclusion("04",
        "Post-processed " + std::to_string(rows.size()) + " rows from EX01 into standalone LaTeX table tab:breakdown, obtaining " +
        std::to_string(sumSk) + "/" + std::to_string(rows.size()) + " exact secret-key recoveries with aggregate mean w_true=" +
        std::to_string(sumWt / nd) + " and mean wall-clock " + std::to_string(sumWall / nd) + " s.");
    return 0;
}
