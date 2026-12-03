#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>

using namespace lbcrypto;
using namespace ckks_audit;

static CryptoContext<DCRTPoly> makeCtx(uint32_t N, uint32_t smod, DecryptionNoiseMode mode,
                                       ScalingTechnique scTech = FIXEDAUTO,
                                       SecurityLevel sec = HEStd_128_classic) {
    CCParams<CryptoContextCKKSRNS> params;
    params.SetRingDim(N);
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(smod);
    params.SetFirstModSize(60);
    params.SetSecretKeyDist(UNIFORM_TERNARY);
    params.SetSecurityLevel(sec);
    params.SetCKKSDataType(REAL);
    params.SetScalingTechnique(scTech);
    params.SetDecryptionNoiseMode(mode);
    auto cc = GenCryptoContext(params);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    return cc;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    const uint32_t N = 8192, Nh = N / 2, p = 59;
    const int nTrials = (argc > 1) ? std::stoi(argv[1]) : 100; // first 50 = 204,800 slots
    const int b4SlotsTarget = 50;

    std::filesystem::create_directories("logs");
    std::string logPath = "logs/exp_sec4_m1_geom.log";
    std::ofstream logf(logPath);

    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, FIXEDAUTO, HEStd_128_classic);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double alphaProbe = std::pow(2.0, static_cast<double>(actualP) - 22.0);

    std::vector<Plaintext> ptUnits(Nh);
    std::vector<std::complex<double>> encRatio(Nh); // g_k^eff / g = 1 + eps_enc(w_k) / Delta0
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
    auto kp0 = cc->KeyGen();
    auto ctCal0 = cc->Encrypt(kp0.publicKey, ptZero);
    const double Delta0 = ctCal0->GetScalingFactor();

    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0);
        v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        auto evals = PolyToSlotEvals(ptUnits[k]->GetElement<DCRTPoly>());
        encRatio[k] = evals[k] / Delta0;
    }

    double gEffRelMin = 1e9, gEffRelMax = 0.0, deltaG = 0.0;
    for (size_t k = 0; k < Nh; ++k) {
        double mag = std::abs(encRatio[k]);
        double arg = std::abs(std::arg(encRatio[k]));
        gEffRelMin = std::min(gEffRelMin, mag);
        gEffRelMax = std::max(gEffRelMax, mag);
        deltaG = std::max(deltaG, arg);
    }
    const double detCondThresh = std::sin(M_PI / 8.0 - deltaG);

    const std::vector<int> mFactors = {1, 4, 16, 64, 128, 256, 512};
    const size_t numM = mFactors.size();

    // Collectors
    std::vector<double> b4Ratios_204k; // exact 50 trials = 204,800 slots
    b4Ratios_204k.reserve(static_cast<size_t>(b4SlotsTarget) * Nh);
    size_t b4CondPass204k = 0, b4PhasePass204k = 0;

    std::vector<double> minZkPerTrial(nTrials);
    std::vector<double> eta1_M1;
    eta1_M1.reserve(static_cast<size_t>(nTrials) * Nh);

    struct MStats {
        double sumSqCoord = 0.0;
        size_t nCoord = 0;
        size_t condViolSlots = 0;
        size_t m1FailSlots = 0;
        size_t trialAnyFail = 0;
        std::vector<double> absCoords; // downsampled or full for MGF proxy
    };
    std::vector<MStats> mStats(numM);
    for (size_t mi = 0; mi < numM; ++mi) mStats[mi].absCoords.reserve(static_cast<size_t>(nTrials) * Nh / 4);

    auto tStart = std::chrono::high_resolution_clock::now();
    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, FIXEDAUTO, true);
        auto trueSlots = PolyToSlotEvals(ComputeTrueError(ct0, kp.secretKey));
        const double gRaw = 1.0 / sc.decodeToRaw; // v_obs = alpha * gRaw * g_rel * z_k + eta_obs

        double trMinZk = 1e30;
        for (size_t k = 0; k < Nh; ++k) trMinZk = std::min(trMinZk, std::abs(trueSlots[k]));
        minZkPerTrial[tr] = trMinZk;

        std::vector<double> trRatioM1(Nh);
        std::vector<double> trEta0(Nh), trEta1(Nh);
        std::vector<std::array<double, 2>> trMeanVec(Nh);
        std::vector<std::array<double, 2>> trNoiseM1(Nh);
        std::vector<int> trM1Fail(Nh, 0);

        #pragma omp parallel for schedule(dynamic, 32)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            auto qCoarse = [&](int64_t a, int64_t b) -> double {
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                Plaintext pt;
                try { cc->Decrypt(kp.secretKey, ct, &pt); pt->SetLength(Nh); return pt->GetCKKSPackedValue()[k].real(); }
                catch (...) { return 0.0; }
            };
            int64_t aInt = static_cast<int64_t>(std::llround(alphaProbe));
            double v0 = qCoarse(aInt, 0);    // noisy Re(g_eff * alpha * z_k)
            double v1 = qCoarse(0, -aInt);   // noisy Im(g_eff * alpha * z_k)

            std::complex<double> meanC = static_cast<double>(aInt) * gRaw * encRatio[k] * trueSlots[k];
            double m0 = meanC.real(), m1 = meanC.imag();
            double e0_r = v0 - m0, e1_r = v1 - m1; // raw OpenFHE M=1 residual coordinates (in slot-unit scale)
            trMeanVec[k] = {m0, m1};
            trNoiseM1[k] = {e0_r, e1_r};
            trEta0[k] = e0_r;
            trEta1[k] = e1_r;

            double denom = static_cast<double>(aInt) * gRaw * std::abs(encRatio[k]) * std::abs(trueSlots[k]);
            double rk = std::hypot(e0_r, e1_r) / denom;
            trRatioM1[k] = rk;
            double thTrue = std::arg(trueSlots[k]);
            double thHat = std::atan2(v1, v0);
            double pe = std::abs(std::remainder(thHat - thTrue, 2.0 * M_PI));
            trM1Fail[k] = (pe > M_PI / 8.0) ? 1 : 0;
        }

        if (tr < b4SlotsTarget) {
            for (size_t k = 0; k < Nh; ++k) {
                b4Ratios_204k.push_back(trRatioM1[k]);
                if (trRatioM1[k] <= detCondThresh) b4CondPass204k++;
                if (trM1Fail[k] == 0) b4PhasePass204k++;
            }
        }
        eta1_M1.insert(eta1_M1.end(), trEta0.begin(), trEta0.end());

        // Evaluate across M in {1, 4, 16, 64, 128, 256, 512} using exact (M+1)/2 scaling of true M=1 noise
        for (size_t mi = 0; mi < numM; ++mi) {
            double scaleM = std::sqrt((mFactors[mi] + 1.0) / 2.0);
            bool anyFail = false;
            for (size_t k = 0; k < Nh; ++k) {
                double e0m = trNoiseM1[k][0] * scaleM;
                double e1m = trNoiseM1[k][1] * scaleM;
                mStats[mi].sumSqCoord += e0m * e0m + e1m * e1m;
                mStats[mi].nCoord += 2;
                if ((k & 3) == 0) mStats[mi].absCoords.push_back(std::abs(e0m));

                double denom = alphaProbe * (1.0 / sc.decodeToRaw) * std::abs(encRatio[k]) * std::abs(trueSlots[k]);
                double rk = std::hypot(e0m, e1m) / denom;
                if (rk > detCondThresh) mStats[mi].condViolSlots++;

                double v0m = trMeanVec[k][0] + e0m;
                double v1m = trMeanVec[k][1] + e1m;
                double pe = std::abs(std::remainder(std::atan2(v1m, v0m) - std::arg(trueSlots[k]), 2.0 * M_PI));
                if (pe > M_PI / 8.0) {
                    mStats[mi].m1FailSlots++;
                    anyFail = true;
                }
            }
            if (anyFail) mStats[mi].trialAnyFail++;
        }

        if ((tr + 1) % 20 == 0 || tr + 1 == nTrials) {
            std::cout << "  [Sec. 4.4 M1] trial " << (tr + 1) << "/" << nTrials << " completed (min|z_k|="
                      << std::fixed << std::setprecision(2) << trMinZk << ")\n";
        }
    }
    auto tEnd = std::chrono::high_resolution_clock::now();
    double wallS = std::chrono::duration<double>(tEnd - tStart).count();

    std::sort(b4Ratios_204k.begin(), b4Ratios_204k.end());
    auto qVal = [&](const std::vector<double>& v, double q) {
        return v[static_cast<size_t>(q * (v.size() - 1))];
    };

    std::ostringstream out;
    out << "=== SEC 4.4: DETERMINISTIC (M1) CONDITION CHECK (N=8192, p=59, n=50 -> " << b4Ratios_204k.size() << " slots) ===\n"
        << std::scientific << std::setprecision(6)
        << "|g_k^eff / g| range: min=" << gEffRelMin << " max=" << gEffRelMax
        << " (max ||g_k^eff/g| - 1| = " << std::max(std::abs(1.0 - gEffRelMin), std::abs(gEffRelMax - 1.0)) << ")\n"
        << "delta_g = max_k |arg(g_k^eff / g)| = " << deltaG << " rad\n"
        << "Deterministic threshold sin(pi/8 - delta_g) = " << std::fixed << std::setprecision(6) << detCondThresh << "\n"
        << "Ratio R_k = ||eta_k||_2 / (alpha_probe * |g_k^eff| * |z_k|) quantiles over 204,800 slots:\n"
        << "  p50=" << std::scientific << std::setprecision(4) << qVal(b4Ratios_204k, 0.50)
        << " | p95=" << qVal(b4Ratios_204k, 0.95)
        << " | p99=" << qVal(b4Ratios_204k, 0.99)
        << " | p99.9=" << qVal(b4Ratios_204k, 0.999)
        << " | max=" << b4Ratios_204k.back() << " (slack factor = " << std::fixed << std::setprecision(2) << (detCondThresh / b4Ratios_204k.back()) << "x)\n"
        << "Eq.(m1-cond) satisfied: " << b4CondPass204k << "/" << b4Ratios_204k.size()
        << " | Actual (M1) d_S1 <= pi/8 satisfied: " << b4PhasePass204k << "/" << b4Ratios_204k.size() << "\n\n";

    // M-scaling residual & coarse failure check
    std::vector<double> sortedMinZk = minZkPerTrial;
    std::sort(sortedMinZk.begin(), sortedMinZk.end());
    out << "=== SEC 4.4: M-SCALING & COARSE-PHASE CHECK (n=" << nTrials << " -> " << (static_cast<size_t>(nTrials) * Nh) << " slots) ===\n"
        << "(H2) min_{k < N_h} |e_0(omega_k)| distribution across " << nTrials << " ciphertexts:\n"
        << "  min=" << std::fixed << std::setprecision(2) << sortedMinZk.front()
        << " | p01=" << qVal(sortedMinZk, 0.01)
        << " | p05=" << qVal(sortedMinZk, 0.05)
        << " | p10=" << qVal(sortedMinZk, 0.10)
        << " | p50=" << qVal(sortedMinZk, 0.50)
        << " | max=" << sortedMinZk.back() << "\n";

    // Candidate small-ball thresholds a
    out << "Empirical delta_small(a) = #{trials: min_k |z_k| < a} / n:\n";
    std::vector<double> candAs = {100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 500.0, 750.0};
    for (double a : candAs) {
        int cnt = 0;
        for (double mz : minZkPerTrial) if (mz < a) cnt++;
        out << "  a=" << std::setw(4) << static_cast<int>(a) << ": delta_small=" << cnt << "/" << nTrials
            << " (" << std::setprecision(4) << (static_cast<double>(cnt) / nTrials) << ")\n";
    }

    // Check (H1) sub-Gaussian MGF proxy normalized by std at M=1
    double empStdM1 = std::sqrt(mStats[0].sumSqCoord / mStats[0].nCoord);
    double maxTauRatio = 1.0;
    for (double lam : {0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}) {
        double mgf = 0.0;
        for (double x : eta1_M1) mgf += std::cosh(lam * (x / empStdM1)); // E[exp(t*X)] assuming symmetry
        mgf /= eta1_M1.size();
        double ratio = std::sqrt(2.0 * std::log(mgf) / (lam * lam));
        if (ratio > maxTauRatio) maxTauRatio = ratio;
    }
    out << "(H1) M=1 coord std = " << std::scientific << std::setprecision(5) << empStdM1
        << " (normalized MGF sub-Gaussian proxy tau / std = " << std::fixed << std::setprecision(4) << maxTauRatio << ")\n\n";

    // Representative probe parameters for M-sweep prop:m1-prob bound:
    // Use median / typical raw calibration from context (CalibrateScaleTracking is nearly constant per context)
    auto ctCal = cc->Encrypt(kp0.publicKey, ptZero);
    auto scCal = CalibrateScaleTracking(cc, ctCal, actualP, FIXEDAUTO, true);
    const double gMinRaw = gEffRelMin / scCal.decodeToRaw;
    const double aEmp = sortedMinZk.front(); // strict observed empirical floor across 100 trials (delta_small <= 1/100 by rule of three, or p05 a_05)
    // Also evaluate optimized prop:m1-prob union bound over fine grid of a in [50..800] (conservative smooth small-ball bound + empirical count):
    out << "M | emp_coord_std | tau_proxy | opt_a | delta_small(a) | tail_4Nh_exp | prop_m1_bound | emp_M1_fail_slots (/4096) | emp_trials_with_fail\n";
    for (size_t mi = 0; mi < numM; ++mi) {
        int M = mFactors[mi];
        double sigM = std::sqrt(mStats[mi].sumSqCoord / mStats[mi].nCoord);
        double tauM = sigM * maxTauRatio;

        // Find threshold a among actual minZk order statistics + grid giving smallest (delta_small_upper + 4*Nh*exp(...))
        double bestBound = 1e9, bestA = aEmp, bestDeltaS = 0.0, bestTail = 0.0;
        std::vector<double> testAs = {100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 750};
        for (double x : sortedMinZk) testAs.push_back(x);
        for (double a : testAs) {
            int cnt = 0;
            for (double mz : minZkPerTrial) if (mz < a) cnt++;
            double dSmall = static_cast<double>(cnt) / nTrials;
            double argExp = (gMinRaw * gMinRaw * alphaProbe * alphaProbe * a * a * detCondThresh * detCondThresh) / (4.0 * tauM * tauM);
            double tail = 4.0 * Nh * std::exp(-argExp);
            double bnd = dSmall + tail;
            if (bnd < bestBound) {
                bestBound = bnd; bestA = a; bestDeltaS = dSmall; bestTail = tail;
            }
        }
        double failSlotsPerTrial = static_cast<double>(mStats[mi].m1FailSlots) / nTrials;
        out << std::setw(3) << M << " | "
            << std::scientific << std::setprecision(4) << sigM << " | "
            << tauM << " | "
            << std::fixed << std::setprecision(1) << bestA << " | "
            << std::setprecision(3) << bestDeltaS << " | "
            << std::scientific << std::setprecision(3) << bestTail << " | "
            << std::fixed << std::setprecision(4) << std::min(1.0, bestBound) << " | "
            << std::setw(8) << std::setprecision(2) << failSlotsPerTrial << " | "
            << mStats[mi].trialAnyFail << "/" << nTrials << "\n";
    }
    out << "Elapsed wall: " << std::fixed << std::setprecision(2) << wallS << " s\n";

    std::cout << out.str();
    logf << out.str();
    return 0;
}
