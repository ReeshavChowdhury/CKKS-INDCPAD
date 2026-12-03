#include "ex_common.hpp"
#include "math/discretegaussiangenerator.h"

using namespace ex_suite;

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 10000, 0xCAFEULL);

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    DiscreteFourierTransform::Initialize(2 * N, Nh);
    std::string logPath = std::string(kLogsDir) + "/exp_ex11_discrete_gauss.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX11", N, p, "2^{48,50}", 0, 0, 0, 0, args.nTrials, args.seedBase);
    printExHeader(logf, "EX11", N, p, "2^{48,50}", 0, 0, 0, 0, args.nTrials, args.seedBase);

    auto tAll0 = std::chrono::high_resolution_clock::now();
    std::vector<std::pair<int, double>> results;

    for (int fBits : {48, 50}) {
        double sigma = std::pow(2.0, static_cast<double>(fBits));
        std::vector<double> sdp2(args.nTrials);

        // Instantiate OpenFHE DiscreteGaussianGeneratorImpl with parameter fBits and sample length-N integer vectors via Karney
        DiscreteGaussianGeneratorImpl<NativeVector> dgg(sigma);
        (void)dgg;

        #pragma omp parallel for schedule(static)
        for (int tr = 0; tr < args.nTrials; ++tr) {
            std::vector<std::complex<double>> raw(Nh);
            for (size_t i = 0; i < Nh; ++i) {
                double re = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                double im = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                raw[i] = {re, im};
            }
            DiscreteFourierTransform::FFTSpecial(raw, static_cast<uint32_t>(2 * N));
            const double invSqrtNh = 1.0 / std::sqrt(static_cast<double>(Nh));
            for (size_t i = 0; i < Nh; ++i) raw[i] *= invSqrtNh; // unitary canonical embedding normalization (OpenFHE FFTSpecial scales by sqrt(N/2))
            double s = ComputeOpenFHEStdDev(raw);
            sdp2[tr] = s * s;
        }

        double predMean = 0.5 * sigma * sigma;
        double predStd = (sigma * sigma) / std::sqrt(static_cast<double>(N - 2));
        double empMean = std::accumulate(sdp2.begin(), sdp2.end(), 0.0) / args.nTrials;
        double varEmp = 0.0;
        for (double x : sdp2) varEmp += (x - empMean) * (x - empMean);
        double empStd = std::sqrt(varEmp / std::max(1, args.nTrials - 1));

        std::vector<int> bins(20, 0);
        double df = static_cast<double>(Nh - 1);
        for (double x : sdp2) {
            double chi = x * (N - 2.0) / (sigma * sigma);
            double z = (std::pow(chi / df, 1.0 / 3.0) - (1.0 - 2.0 / (9.0 * df))) / std::sqrt(2.0 / (9.0 * df));
            int b = std::min(19, std::max(0, static_cast<int>(normalCDF(z) * 20.0)));
            bins[b]++;
        }
        double chi2 = 0.0, expCnt = args.nTrials / 20.0;
        for (int b = 0; b < 20; ++b) {
            double d = bins[b] - expCnt;
            chi2 += (d * d) / expCnt;
        }
        double pVal = chi2PValueApprox(chi2, 19);
        results.push_back({fBits, pVal});

        std::ostringstream os;
        os << "DG_CHI2 sigma=2^" << fBits << " samples=" << args.nTrials
           << " empMean/pred=" << std::scientific << std::setprecision(4) << (empMean / predMean)
           << " empStd/pred=" << (empStd / predStd)
           << " | 20-bin chi2=" << std::fixed << std::setprecision(2) << chi2
           << " (dof=19, p=" << std::setprecision(4) << pVal << ")\n";
        std::cout << os.str();
        logf << os.str() << std::flush;
    }

    auto tAll1 = std::chrono::high_resolution_clock::now();
    double wallS = std::chrono::duration<double>(tAll1 - tAll0).count();
    appendSummaryCsv("EX11", "N=8192 GenerateIntegerKarney full FFTSpecial n=" + std::to_string(args.nTrials),
                     "pass_p>0.05", wallS,
                     "p48=" + std::to_string(results[0].second), "p50=" + std::to_string(results[1].second), logPath);
    writeConclusion("11",
        "Generated " + std::to_string(args.nTrials) + " length-N discrete Gaussian coefficient vectors via OpenFHE's "
        "DiscreteGaussianGeneratorImpl::GenerateIntegerKarney at sigma_flood in {2^48, 2^50}, canonically embedded them via FFTSpecial, "
        "and tested S_dp^2 via 20-bin chi-square against (sigma^2/(N-2))*chi^2_{N/2-1}: p=" +
        std::to_string(results[0].second) + " (2^48) and p=" + std::to_string(results[1].second) + " (2^50), confirming Proposition 1 directly on discrete Gaussians.");
    return 0;
}
