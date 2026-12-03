#pragma once

#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace ex_suite {

using namespace lbcrypto;
using namespace ckks_audit;

static constexpr const char* kLogsDir = "logs";
static constexpr const char* kTexDir  = "logs/tex";
static constexpr const char* kSummaryCsv = "logs/summary_ex.csv";

inline std::string isoTimestampNow() {
    auto now = std::chrono::system_clock::now();
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
    localtime_r(&t, &tm);
    char buf[64];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%S%z", &tm);
    return std::string(buf);
}

struct ExCliArgs {
    int nTrials = 10;
    uint64_t seedBase = 0xCAFEULL;
    std::string mode = "default";
};

inline ExCliArgs parseExArgs(int argc, char** argv, int defaultTrials, uint64_t defaultSeed = 0xCAFEULL) {
    ExCliArgs out;
    out.nTrials = defaultTrials;
    out.seedBase = defaultSeed;
    for (int i = 1; i < argc; ++i) {
        std::string s(argv[i]);
        if (s.rfind("--n_trials=", 0) == 0) {
            out.nTrials = std::stoi(s.substr(11));
        } else if (s.rfind("--seed_base=", 0) == 0) {
            std::string val = s.substr(12);
            out.seedBase = std::stoull(val, nullptr, 0);
        } else if (s.rfind("--mode=", 0) == 0) {
            out.mode = s.substr(7);
        }
    }
    return out;
}

inline void ensureLogDirs() {
    std::filesystem::create_directories(kLogsDir);
    std::filesystem::create_directories(kTexDir);
}

inline void printExHeader(std::ostream& os,
                          const std::string& exTag,
                          uint32_t N,
                          uint32_t p,
                          const std::string& sigmaStr,
                          int R,
                          int v,
                          int rVote,
                          int sv,
                          int trials,
                          uint64_t seedBase) {
    os << "=== " << exTag << " START ===\n"
       << "timestamp: " << isoTimestampNow() << "\n"
       << "commit: 1306d14f\n"
       << "compiler: g++ " << __VERSION__ << " (-std=c++17 -O3 -fopenmp)\n"
       << "NATIVEINT: " << NATIVEINT << ", CKKS_M_FACTOR: " << CKKS_M_FACTOR << "\n"
       << "N: " << N << ", p: " << p << ", sigma_flood: " << sigmaStr
       << ", R: " << R << ", v: " << v << ", r_vote: " << rVote << ", s_v: " << sv << "\n"
       << "trials: " << trials << ", seed_base: 0x" << std::uppercase << std::hex << seedBase << std::dec << std::nouppercase << "\n"
       << std::flush;
}

// Exact Clopper-Pearson binomial 95% confidence interval via binomial PMF recursion + binary search
inline double binomUpperTail(int k, int n, double p) {
    if (k <= 0) return 1.0;
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0;
    // sum_{i=k}^n C(n,i) p^i (1-p)^{n-i} computed in log space stably
    double sum = 0.0;
    double lgammaN1 = std::lgamma(n + 1.0);
    double lp = std::log(p), lq = std::log(1.0 - p);
    for (int i = k; i <= n; ++i) {
        double logPmf = lgammaN1 - std::lgamma(i + 1.0) - std::lgamma(n - i + 1.0) + i * lp + (n - i) * lq;
        sum += std::exp(logPmf);
    }
    return std::min(1.0, sum);
}

inline std::pair<double, double> clopperPearsonCI(int k, int n, double alpha = 0.05) {
    if (n <= 0) return {0.0, 1.0};
    double lo = 0.0, hi = 1.0;
    if (k == 0) {
        lo = 0.0;
    } else {
        double a = 0.0, b = static_cast<double>(k) / n;
        for (int it = 0; it < 60; ++it) {
            double mid = 0.5 * (a + b);
            if (binomUpperTail(k, n, mid) >= 0.5 * alpha) b = mid; else a = mid;
        }
        lo = 0.5 * (a + b);
    }
    if (k == n) {
        hi = 1.0;
    } else {
        double a = static_cast<double>(k) / n, b = 1.0;
        for (int it = 0; it < 60; ++it) {
            double mid = 0.5 * (a + b);
            double lowerTail = 1.0 - binomUpperTail(k + 1, n, mid);
            if (lowerTail >= 0.5 * alpha) a = mid; else b = mid;
        }
        hi = 0.5 * (a + b);
    }
    return {lo, hi};
}

inline void appendSummaryCsv(const std::string& exId,
                             const std::string& params,
                             const std::string& successRate,
                             double meanWallS,
                             const std::string& metric1,
                             const std::string& metric2,
                             const std::string& logPath) {
    ensureLogDirs();
    bool exists = std::filesystem::exists(kSummaryCsv);
    std::ofstream ofs(kSummaryCsv, std::ios::app);
    if (!exists || std::filesystem::file_size(kSummaryCsv) == 0) {
        ofs << "ex_id,parameters,success_rate,mean_wall_s,key_metric_1,key_metric_2,log_path\n";
    }
    ofs << "\"" << exId << "\",\"" << params << "\",\"" << successRate << "\","
        << std::fixed << std::setprecision(2) << meanWallS << ",\""
        << metric1 << "\",\"" << metric2 << "\",\"" << logPath << "\"\n";
}

inline void writeConclusion(const std::string& exNum, const std::string& text) {
    ensureLogDirs();
    std::string p = std::string(kLogsDir) + "/ex" + exNum + "_conclusion.txt";
    std::ofstream ofs(p);
    ofs << text << "\n";
}

inline void writeTexFragment(const std::string& filename, const std::string& tex) {
    ensureLogDirs();
    std::string p = std::string(kTexDir) + "/" + filename;
    std::ofstream ofs(p);
    ofs << tex;
}

inline CryptoContext<DCRTPoly> makeCtx(uint32_t N,
                                       uint32_t smod,
                                       DecryptionNoiseMode mode,
                                       double targetFloodBits = 0.0,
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
    if (mode == NOISE_FLOODING_DECRYPT && targetFloodBits > 0.0) {
        params.SetExecutionMode(EXEC_EVALUATION);
        params.SetNoiseEstimate(targetFloodBits - (15.0 + std::log2(std::sqrt(12.0))));
    }
    auto cc = GenCryptoContext(params);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    return cc;
}

struct SlotTrace {
    size_t k = 0;
    double phiDom = 0.0;
    double truePhiDom = 0.0;
    size_t cAxis = 0;
    size_t cBr = 0;
    size_t cBin = 0;
    size_t cSign = 0;
    double alphaLo = 0.0;
    double alphaHi = 0.0;
    int sign = 1;
    bool signCorrect = true;
    bool axisStrictMatch = true;
    bool axisLem3Match = true;
};

struct Alg2DetailedResult {
    bool skExact = false;
    bool pkPass = false;
    double pkLogInf = 0.0;
    size_t skMatch = 0;
    size_t exactE0Coeffs = 0;
    size_t wrongRef = 0;
    int wTrue = 0;
    int wUsed = 0;
    int maxWatt = 0;
    bool cap5Ex = false;
    double wallS = 0.0;
    double qPerSlot = 0.0;
    size_t qAxisTot = 0, qBrTot = 0, qBinTot = 0, qSignTot = 0;
    size_t axStrictErr = 0, axLem3Err = 0, signErr = 0;
    size_t candsTested = 0, scalarFPs = 0, pkFAs = 0;
    std::vector<size_t> stepWrong, stepTotal;
    std::vector<SlotTrace> slots;
};

// Complete Algorithm 2 implementation matching all global conventions & sign correction eta
inline Alg2DetailedResult RunAlg2DetailedTrial(
    const CryptoContext<DCRTPoly>& cc,
    const std::vector<Plaintext>& ptUnits,
    const std::vector<double>& slotFactors,
    const Plaintext& ptZero,
    double dpFloodStd,
    uint32_t actualP,
    int R,
    int votes,
    int rVote1Idx,
    int signVotes,
    bool enableW6Fallback,
    bool keepSlotTraces = false) {

    const size_t N = cc->GetRingDimension();
    const size_t Nh = N / 2;
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double effThresh = std::sqrt(std::max(1.0, rawThresh * rawThresh - 0.5 * dpFloodStd * dpFloodStd));
    const double typicalE0 = 3.2 * std::sqrt(static_cast<double>(N));
    const double maxAlpha = 4.0e18;
    const int rVote0Idx = rVote1Idx - 1;

    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
    auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
    auto sc = CalibrateScaleTracking(cc, ct0, actualP, FIXEDAUTO, true);
    auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
    auto trueSlots = PolyToSlotEvals(trueE0Poly);

    auto t0 = std::chrono::high_resolution_clock::now();
    std::atomic<size_t> qAx{0}, qBr{0}, qBin{0}, qSg{0};
    std::atomic<size_t> axStErr{0}, axL3Err{0}, sgErr{0}, wrRef{0};
    std::vector<std::atomic<size_t>> stW(R), stT(R);
    for (int r = 0; r < R; ++r) { stW[r] = 0; stT[r] = 0; }

    std::vector<std::complex<double>> estSlots(Nh);
    std::vector<SlotTrace> slotTraces;
    if (keepSlotTraces) slotTraces.resize(Nh);

    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t k = 0; k < Nh; ++k) {
        auto ctR = cc->EvalMult(ct0, ptUnits[k]);
        auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
        double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

        size_t lAx = 0, lBr = 0, lBin = 0, lSg = 0;
        auto qAbort = [&](std::complex<double> mult, int nV, size_t& lCtr) -> bool {
            int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
            if (a == 0 && b == 0) a = 1;
            Ciphertext<DCRTPoly> ct = (a && b)
                ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
            cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
            int abC = 0;
            for (int v = 0; v < nV; ++v) {
                Plaintext pt;
                lCtr++;
                try { cc->Decrypt(kp.secretKey, ct, &pt); }
                catch (...) { abC++; }
            }
            return (abC > nV / 2);
        };

        // Stage 1: Axis-selection ramp
        double aP = std::max(16.0, Kslot / (512.0 * typicalE0));
        bool h0 = false, h1 = false;
        double aHit = aP;
        for (int step = 0; step < 30; ++step) {
            h0 = qAbort(std::polar(aP, 0.0), 1, lAx);
            if (h0) { aHit = aP; h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1, lAx); break; }
            h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1, lAx);
            if (h1) { aHit = aP; break; }
            if (aP * 2.0 > maxAlpha) { aHit = maxAlpha; break; }
            aP *= 2.0;
        }
        double phiDom = 0.0;
        if (h0 && !h1) phiDom = 0.0;
        else if (h1 && !h0) phiDom = M_PI / 2.0;
        else if (h0 && h1) {
            double aTb = 0.72 * aHit;
            for (int tb = 0; tb < 10; ++tb) {
                bool x0 = qAbort(std::polar(aTb, 0.0), 1, lAx);
                bool x1 = qAbort(std::polar(aTb, -M_PI / 2.0), 1, lAx);
                if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                if (x1 && !x0) { phiDom = M_PI / 2.0; aHit = aTb; break; }
                if (!x0 && !x1) { aHit = aTb / 0.72; break; }
                aTb *= 0.72;
            }
        }
        double absX = std::abs(trueSlots[k].real()), absY = std::abs(trueSlots[k].imag());
        double truePhiDom = (absY >= absX) ? 0.0 : (M_PI / 2.0);
        bool axStrictOk = (std::abs(phiDom - truePhiDom) < 0.1);
        double trueDom = (phiDom < 0.1) ? absY : absX;
        double trueSub = (phiDom < 0.1) ? absX : absY;
        bool axLem3Ok = axStrictOk || (trueSub <= 1.4 * trueDom); // equivalently |c_sub|/|c_dom_true| > 1/1.4
        if (!axStrictOk) axStErr++;
        if (!axLem3Ok) axL3Err++;

        // Stage 2: Bracketing + +/-pi/6 binary search
        double aLoLast = 0.0, aHiLast = 0.0;
        auto measP = [&](double phi, double loI, double hiI) -> double {
            double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
            for (int e = 0; e < 8; ++e) { if (!qAbort(std::polar(lo, -phi), 1, lBr)) break; lo *= 0.65; }
            for (int e = 0; e < 8; ++e) { if (qAbort(std::polar(hi, -phi), 1, lBr) || hi * 1.35 > maxAlpha) break; hi *= 1.35; }
            double projTrue = std::abs((std::polar(1.0, -phi) * trueSlots[k]).imag());
            double alphaTrue = Kslot / std::max(1e-6, projTrue);
            for (int s = 0; s < R; ++s) {
                double mid = std::sqrt(lo * hi);
                int nV = (s >= rVote0Idx) ? votes : 1;
                bool dec = qAbort(std::polar(mid, -phi), nV, lBin);
                stT[s]++;
                if (dec != (mid >= alphaTrue)) { stW[s]++; wrRef++; }
                if (dec) hi = mid; else lo = mid;
            }
            aLoLast = lo; aHiLast = hi;
            return Kslot / std::sqrt(lo * hi);
        };
        double mP = measP(phiDom + M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
        double mM = measP(phiDom - M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
        double domMag = (mP + mM) / std::sqrt(3.0);
        double subSig = (phiDom < 0.1) ? (mM - mP) : (mP - mM);

        // Stage 3: Sign-resolution probe with eta = +1 for phiDom=0, eta = -1 for phiDom=pi/2 on ct(alpha, phiDom)
        // Here Scale(ctR, alpha) rotates via MultByMonomial(Nh) -> +i*alpha*x_k (at pi/2), while Scale(ctI, -alpha) gives Re=+alpha*y_k -> MultByMonomial -> +i*alpha*y_k (at 0)
        int64_t alphaBias = std::max<int64_t>(1, std::llround(std::min(maxAlpha, Kslot / std::max(1.0, domMag))));
        double targetRawIm = (static_cast<double>(alphaBias) * domMag) / sc.rescaleToRaw;
        Ciphertext<DCRTPoly> ctBase = (phiDom > 0.1) ? ScaleCiphertextInt64(ctR, alphaBias)
                                                     : ScaleCiphertextInt64(ctI, -alphaBias);
        cc->GetScheme()->ModReduceInternalInPlace(ctBase, 1);
        std::vector<double> bv(Nh, 0.0);
        bv[k] = targetRawIm / ctBase->GetScalingFactor();
        auto ptB = cc->MakeCKKSPackedPlaintext(bv, 1, ctBase->GetLevel());
        auto ctS = cc->GetScheme()->MultByMonomial(cc->EvalAdd(ctBase, ptB), Nh);
        int sAb = 0;
        for (int v = 0; v < signVotes; ++v) {
            Plaintext pt; lSg++;
            try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { sAb++; }
        }
        bool signPos = (sAb > signVotes / 2);
        double trueCdomVal = (phiDom > 0.1) ? trueSlots[k].real() : trueSlots[k].imag();
        bool sMatch = (signPos == (trueCdomVal >= 0.0));
        if (!sMatch) sgErr++;

        double sg = signPos ? 1.0 : -1.0;
        estSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig)
                                     : std::complex<double>(sg * subSig, sg * domMag);

        qAx += lAx; qBr += lBr; qBin += lBin; qSg += lSg;
        if (keepSlotTraces) {
            slotTraces[k] = {k, phiDom, truePhiDom, lAx, lBr, lBin, lSg, aLoLast, aHiLast, signPos ? 1 : -1, sMatch, axStrictOk, axLem3Ok};
        }
    }

    RecoverySummary sum;
    Tower0Audit au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, enableW6Fallback);
    auto t1 = std::chrono::high_resolution_clock::now();

    Alg2DetailedResult res;
    res.skExact = (sum.skMatchCoeffs == N);
    res.pkPass = sum.pkCheckPassed;
    res.pkLogInf = sum.pkLogInf;
    res.skMatch = sum.skMatchCoeffs;
    res.exactE0Coeffs = sum.exactE0Coeffs;
    res.wrongRef = wrRef.load();
    res.wTrue = au.wTrue;
    res.wUsed = static_cast<int>(sum.borderlineFlipsUsed);
    res.maxWatt = au.flipsAttemptedMaxW;
    res.cap5Ex = au.exceededCap5;
    res.wallS = std::chrono::duration<double>(t1 - t0).count();
    res.qAxisTot = qAx.load(); res.qBrTot = qBr.load(); res.qBinTot = qBin.load(); res.qSignTot = qSg.load();
    res.qPerSlot = static_cast<double>(res.qAxisTot + res.qBrTot + res.qBinTot + res.qSignTot) / Nh;
    res.axStrictErr = axStErr.load(); res.axLem3Err = axL3Err.load(); res.signErr = sgErr.load();
    res.candsTested = au.candsTested; res.scalarFPs = au.scalarFPs; res.pkFAs = au.pkFalseAccepts;
    res.stepWrong.resize(R); res.stepTotal.resize(R);
    for (int r = 0; r < R; ++r) { res.stepWrong[r] = stW[r].load(); res.stepTotal[r] = stT[r].load(); }
    if (keepSlotTraces) res.slots = std::move(slotTraces);
    return res;
}

}  // namespace ex_suite
