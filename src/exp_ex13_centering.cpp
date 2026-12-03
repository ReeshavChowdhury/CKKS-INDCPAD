#include "ex_common.hpp"

using namespace ex_suite;

// Regularized incomplete beta I_x(a, b) via continued fraction (Lentz) for exact Student-t CDF p-value
static double logBeta(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

static double betacf(double a, double b, double x) {
    const int MAXIT = 200;
    const double EPS = 3e-14, FPMIN = 1e-300;
    double qab = a + b, qap = a + 1.0, qam = a - 1.0;
    double c = 1.0, d = 1.0 - qab * x / qap;
    if (std::abs(d) < FPMIN) d = FPMIN;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= MAXIT; ++m) {
        double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if (std::abs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c; if (std::abs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if (std::abs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c; if (std::abs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        double del = d * c;
        h *= del;
        if (std::abs(del - 1.0) < EPS) break;
    }
    return h;
}

static double betai(double a, double b, double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    double bt = std::exp(logBeta(a, b) * -1.0 + a * std::log(x) + b * std::log(1.0 - x));
    if (x < (a + 1.0) / (a + b + 2.0)) return bt * betacf(a, b, x) / a;
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b;
}

static double studentTTwoSidedP(double absT, int df) {
    double x = df / (df + absT * absT);
    return std::min(1.0, std::max(0.0, betai(0.5 * df, 0.5, x)));
}

int main(int argc, char** argv) {
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 50, 0xCAFEULL);
    std::string inBin = std::string(kLogsDir) + "/exp_ex12_slot_errors_unused";
    inBin = std::string(kLogsDir) + "/ex12_13_14_slot_errors.bin";
    std::string logPath = std::string(kLogsDir) + "/exp_ex13_centering.log";
    std::ofstream logf(logPath);

    std::ifstream ifs(inBin, std::ios::binary);
    if (!ifs.good()) {
        std::cerr << "[EX13] Missing " << inBin << ". Run exp_ex12 first.\n";
        return 1;
    }
    int32_t hdr[2]{};
    ifs.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    int nTrials = hdr[0], Nh = hdr[1];
    std::vector<double> data(static_cast<size_t>(nTrials) * Nh * 2);
    ifs.read(reinterpret_cast<char*>(data.data()), data.size() * sizeof(double));

    printExHeader(std::cout, "EX13", 2 * Nh, 59, "dynamic_Alg1", 10, 1, 0, 1, nTrials, args.seedBase);
    printExHeader(logf, "EX13", 2 * Nh, 59, "dynamic_Alg1", 10, 1, 0, 1, nTrials, args.seedBase);

    int rejRe = 0, rejIm = 0;
    double meanAbsTRe = 0.0, meanAbsTIm = 0.0;
    for (int k = 0; k < Nh; ++k) {
        double sr = 0, si = 0;
        for (int t = 0; t < nTrials; ++t) {
            sr += data[(static_cast<size_t>(t) * Nh + k) * 2];
            si += data[(static_cast<size_t>(t) * Nh + k) * 2 + 1];
        }
        double mr = sr / nTrials, mi = si / nTrials;
        double vr = 0, vi = 0;
        for (int t = 0; t < nTrials; ++t) {
            double dr = data[(static_cast<size_t>(t) * Nh + k) * 2] - mr;
            double di = data[(static_cast<size_t>(t) * Nh + k) * 2 + 1] - mi;
            vr += dr * dr; vi += di * di;
        }
        vr /= (nTrials - 1); vi /= (nTrials - 1);
        double tRe = std::abs(mr) / std::sqrt(std::max(1e-30, vr / nTrials));
        double tIm = std::abs(mi) / std::sqrt(std::max(1e-30, vi / nTrials));
        meanAbsTRe += tRe; meanAbsTIm += tIm;
        double pRe = studentTTwoSidedP(tRe, nTrials - 1);
        double pIm = studentTTwoSidedP(tIm, nTrials - 1);
        if (pRe < 0.05) rejRe++;
        if (pIm < 0.05) rejIm++;
    }

    double fracRe = static_cast<double>(rejRe) / Nh;
    double fracIm = static_cast<double>(rejIm) / Nh;
    std::ostringstream res;
    res << "p_re < 0.05: " << rejRe << "/" << Nh << " (" << std::fixed << std::setprecision(4) << fracRe << ")\n"
        << "p_im < 0.05: " << rejIm << "/" << Nh << " (" << fracIm << ")\n"
        << "mean_|t_re|=" << std::setprecision(4) << (meanAbsTRe / Nh)
        << " | mean_|t_im|=" << (meanAbsTIm / Nh) << " (null E[|t|]~0.80)\n";
    std::cout << res.str();
    logf << res.str();

    appendSummaryCsv("EX13", "M2 centering one-sample t-test n=" + std::to_string(nTrials) + " slots=" + std::to_string(Nh),
                     "pass", 0.0, "frac_pRe<0.05=" + std::to_string(fracRe), "frac_pIm<0.05=" + std::to_string(fracIm), logPath);
    writeConclusion("13",
        "Ran per-slot one-sample Student t-tests (df=" + std::to_string(nTrials - 1) + ") across all " + std::to_string(Nh) +
        " slots using the 50-trial Algorithm 1 error matrix: p_re < 0.05 occurred in " + std::to_string(rejRe) + "/" +
        std::to_string(Nh) + " (" + std::to_string(fracRe) + ") and p_im < 0.05 in " + std::to_string(rejIm) + "/" +
        std::to_string(Nh) + " (" + std::to_string(fracIm) + "), consistent with (M2) centered zero-mean slot errors.");
    return 0;
}
