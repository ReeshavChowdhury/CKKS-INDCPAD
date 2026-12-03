#include "openfhe_audit_utils.hpp"
#include "cryptocontext.h"
#include "encoding/ckkspackedencoding.h"
#include <atomic>
#include <fstream>
#include <numeric>
#include <sstream>

using namespace lbcrypto;
using namespace ckks_audit;

static CryptoContext<DCRTPoly> makeCtx(uint32_t N, uint32_t smod, DecryptionNoiseMode mode,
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

// Reproduces Table 3 (tab:full-flood) rows 1 & 2: Algorithm 2 at N=4096 (Dynamic p=55, and DP f=2^50 p=59)
static void RunAlg2At4096(bool isDP, double fBits, int R, int votes, int rVoteZeroIdx, int signVotes,
                          int nTrials, const std::string& label) {
    const uint32_t N = 4096, Nh = N / 2;
    const uint32_t p = isDP ? 59u : 55u;
    ScalingTechnique st = isDP ? FIXEDAUTO : FIXEDMANUAL;
    DecryptionNoiseMode dmode = isDP ? NOISE_FLOODING_DECRYPT : FIXED_NOISE_DECRYPT;
    auto cc = makeCtx(N, p, dmode, fBits, st, HEStd_NotSet);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double dpFloodStd = isDP ? cp->GetFloodingDistributionParameter() : 0.0;
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double effThresh = isDP ? std::sqrt(rawThresh * rawThresh - 0.5 * dpFloodStd * dpFloodStd) : rawThresh;
    const double typicalE0 = 3.2 * std::sqrt(static_cast<double>(N));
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

    int skOk = 0;
    double sumQ = 0.0, sumT = 0.0, sumWtrue = 0.0, sumWused = 0.0;
    int wUsedDenom = 0;

    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, st, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> qCnt{0};
        std::vector<std::complex<double>> estSlots(Nh);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

            auto qAbort = [&](std::complex<double> mult, int nV) -> bool {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                int abC = 0;
                for (int v = 0; v < nV; ++v) {
                    Plaintext pt; qCnt++;
                    try { cc->Decrypt(kp.secretKey, ct, &pt); } catch (...) { abC++; }
                }
                return (abC > nV / 2);
            };

            double aP = std::max(16.0, Kslot / (256.0 * typicalE0));
            bool h0 = false, h1 = false;
            double aHit = aP;
            for (int step = 0; step < 30; ++step) {
                h0 = qAbort(std::polar(aP, 0.0), 1);
                if (h0) { aHit = aP; h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1); break; }
                h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1);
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
                    bool x0 = qAbort(std::polar(aTb, 0.0), 1);
                    bool x1 = qAbort(std::polar(aTb, -M_PI / 2.0), 1);
                    if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                    if (x1 && !x0) { phiDom = M_PI / 2.0; aHit = aTb; break; }
                    if (!x0 && !x1) { aHit = aTb / 0.72; break; }
                    aTb *= 0.72;
                }
            }

            auto measP = [&](double phi, double loI, double hiI) -> double {
                double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
                for (int e = 0; e < 8; ++e) { if (!qAbort(std::polar(lo, -phi), 1)) break; lo *= 0.65; }
                for (int e = 0; e < 8; ++e) { if (qAbort(std::polar(hi, -phi), 1) || hi * 1.35 > maxAlpha) break; hi *= 1.35; }
                for (int s = 0; s < R; ++s) {
                    double mid = std::sqrt(lo * hi);
                    int nV = (s >= rVoteZeroIdx) ? votes : 1;
                    if (qAbort(std::polar(mid, -phi), nV)) hi = mid; else lo = mid;
                }
                return Kslot / std::sqrt(lo * hi);
            };
            double mP = measP(phiDom + M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
            double mM = measP(phiDom - M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
            double domMag = (mP + mM) / std::sqrt(3.0);
            double subSig = (phiDom < 0.1) ? (mM - mP) : (mP - mM);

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
                Plaintext pt; qCnt++;
                try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { sAb++; }
            }
            double sg = (sAb > signVotes / 2) ? 1.0 : -1.0;
            estSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig)
                                         : std::complex<double>(sg * subSig, sg * domMag);
        }

        RecoverySummary sum;
        auto au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        if (sum.skMatchCoeffs == N) {
            skOk++;
            if (!au.exceededCap5) { sumWused += sum.borderlineFlipsUsed; wUsedDenom++; }
        }
        sumQ += qCnt.load();
        sumT += dt;
        sumWtrue += au.wTrue;
        if ((tr + 1) % 10 == 0 || tr + 1 == nTrials) {
            std::cout << "  [" << label << " " << (tr + 1) << "/" << nTrials << "] ok=" << (sum.skMatchCoeffs == N)
                      << " wTrue=" << au.wTrue << " q=" << std::fixed << std::setprecision(2)
                      << (static_cast<double>(qCnt.load()) / N) << "*N t=" << dt << "s\n" << std::flush;
        }
    }
    std::cout << "[TAB3 SUMMARY: " << label << "] N=" << N << " p=" << actualP
              << " | Success=" << skOk << "/" << nTrials
              << " | Queries/N=" << std::fixed << std::setprecision(2) << (sumQ / (nTrials * N))
              << " | w_true=" << (sumWtrue / nTrials)
              << " | w_used=" << (wUsedDenom > 0 ? (sumWused / wUsedDenom) : 0.0)
              << " | mean_t=" << (sumT / nTrials) << "s\n" << std::flush;
}

// Reproduces Table 9 (tab:hybrid) & Table 10 (tab:large-n Dynamic rows 1 & 3):
// Tight-bracket Algorithm 1 + Tower-0 (dynamic flooding) with no speculative boundary queries
// unless all R bisections abort or all R pass (out-of-bracket fallback).
static void RunDynamicCompressed(uint32_t N, uint32_t p, int R, double halfWidthFrac,
                                 ScalingTechnique st, SecurityLevel sec, int nTrials,
                                 bool enableFallback, const std::string& label) {
    const uint32_t Nh = N / 2;
    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, st, sec);
    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double alphaProbe = std::pow(2.0, static_cast<double>(actualP) - 22.0);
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

    int skOk = 0;
    double sumQ = 0.0, sumT = 0.0;
    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, st, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> qCnt{0};
        std::vector<std::complex<double>> estSlots(Nh);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (rawThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;
            auto qU = [&](std::complex<double> mult, bool& ab, double& outRe) {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                Plaintext pt; qCnt++;
                try { cc->Decrypt(kp.secretKey, ct, &pt); ab = false; pt->SetLength(Nh); outRe = pt->GetCKKSPackedValue()[k].real(); }
                catch (...) { ab = true; outRe = 0.0; }
            };
            bool ab = false; double dR = 0.0, dI = 0.0;
            qU({alphaProbe, 0.0}, ab, dR);
            qU({0.0, -alphaProbe}, ab, dI);
            std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
            double th = std::arg(coarse), rh = std::abs(coarse);

            auto meas = [&](double phi) -> double {
                double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                double lo = std::min(maxAlpha * 0.5, ac * (1.0 - halfWidthFrac));
                double hi = std::min(maxAlpha, ac * (1.0 + halfWidthFrac));
                int abCnt = 0;
                for (int s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qU(std::polar(mid, -phi), ab, dR);
                    if (ab) { hi = mid; abCnt++; } else lo = mid;
                }
                // Only pay extra expansion queries if binary search hit an extreme boundary (out of bracket)
                if (abCnt == R) {
                    for (int e = 0; e < 8; ++e) {
                        double test = lo * 0.85;
                        qU(std::polar(test, -phi), ab, dR);
                        hi = lo; lo = test;
                        if (!ab) break;
                    }
                    for (int s = 0; s < R; ++s) {
                        double mid = 0.5 * (lo + hi);
                        qU(std::polar(mid, -phi), ab, dR);
                        if (ab) hi = mid; else lo = mid;
                    }
                } else if (abCnt == 0) {
                    for (int e = 0; e < 8; ++e) {
                        double test = std::min(maxAlpha, hi * 1.15);
                        qU(std::polar(test, -phi), ab, dR);
                        lo = hi; hi = test;
                        if (ab || hi >= maxAlpha * 0.99) break;
                    }
                    for (int s = 0; s < R; ++s) {
                        double mid = 0.5 * (lo + hi);
                        qU(std::polar(mid, -phi), ab, dR);
                        if (ab) hi = mid; else lo = mid;
                    }
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
        }
        RecoverySummary sum;
        auto au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, enableFallback);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        if (sum.skMatchCoeffs == N) skOk++;
        sumQ += static_cast<double>(qCnt.load()) / N;
        sumT += dt;
        if (nTrials <= 10 || (tr + 1) % 10 == 0 || tr + 1 == nTrials) {
            std::cout << "  [" << label << " " << (tr + 1) << "/" << nTrials << "] ok=" << (sum.skMatchCoeffs == N)
                      << " wTrue=" << au.wTrue << " q=" << std::fixed << std::setprecision(2)
                      << (static_cast<double>(qCnt.load()) / N) << "*N t=" << dt << "s\n" << std::flush;
        }
    }
    std::cout << "[HYBRID/LARGE-N SUMMARY: " << label << "] N=" << N << " p=" << actualP << " R=" << R
              << " | Success=" << skOk << "/" << nTrials
              << " | Queries/N=" << std::fixed << std::setprecision(2) << (sumQ / nTrials)
              << " | Mean T_c=" << (sumT / nTrials) << "s\n" << std::flush;
}

// Reproduces Table 11 (tab:guo): N=4096, p=59 across log2(sigma) in {40, 44, 48, 50}
static void RunGuoComparisonAllLevels(int nTrials) {
    const uint32_t N = 4096, Nh = N / 2, p = 59;
    std::cout << "\n==================== TABLE 11 (tab:guo): GUO ET AL. VS PURE-ABORT ALG 2 (N=4096, p=59) ====================\n";
    for (double fBits : {40.0, 44.0, 48.0, 50.0}) {
        auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, fBits, FIXEDAUTO, HEStd_NotSet);
        auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
        double dpFloodStd = cp->GetFloodingDistributionParameter();
        double rawThresh = std::pow(2.0, static_cast<double>(p) - 5.0);
        double effThresh = std::sqrt(rawThresh * rawThresh - 0.5 * dpFloodStd * dpFloodStd);
        const double maxAlpha = 4.0e18;
        const int R = 13;
        const int votes = (fBits >= 50.0) ? 5 : 1;
        const int signVotes = (fBits >= 50.0) ? 5 : 1;
        const int rVote0 = 7;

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
        size_t guoExact = 0, ourExact = 0;
        for (int tr = 0; tr < nTrials; ++tr) {
            auto kp = cc->KeyGen();
            cc->EvalMultKeyGen(kp.secretKey);
            auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
            auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
            auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
            DCRTPoly trueE0Poly = ComputeTrueError(ct0, kp.secretKey);

            // Guo et al. output reading (45 queries/axis)
            const int rAvg = 45;
            std::vector<std::complex<double>> guoSlots(Nh);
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
            }
            RecoverySummary sumG;
            VerifyAndAuditTower0(ct0, guoSlots, trueE0Poly, kp.secretKey, kp.publicKey, sumG, 1, true);
            if (sumG.skMatchCoeffs == N) guoOk++;
            guoExact += sumG.exactE0Coeffs;

            // Pure-Abort Alg 2 on same ct0
            double typicalE0 = 3.2 * std::sqrt(static_cast<double>(N));
            std::vector<std::complex<double>> ourSlots(Nh);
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
                    h0 = qA(std::polar(aP, 0.0), 1); if (h0) { aHit = aP; h1 = qA(std::polar(aP, -M_PI / 2.0), 1); break; }
                    h1 = qA(std::polar(aP, -M_PI / 2.0), 1); if (h1) { aHit = aP; break; }
                    aP *= 2.0;
                }
                double phiDom = (!h0 && h1) ? (M_PI / 2.0) : 0.0;
                if (h0 && h1) {
                    double aTb = 0.72 * aHit;
                    for (int tb = 0; tb < 10; ++tb) {
                        bool x0 = qA(std::polar(aTb, 0.0), 1), x1 = qA(std::polar(aTb, -M_PI / 2.0), 1);
                        if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                        if (x1 && !x0) { phiDom = M_PI / 2.0; aHit = aTb; break; }
                        if (!x0 && !x1) { aHit = aTb / 0.72; break; }
                        aTb *= 0.72;
                    }
                }
                auto measP = [&](double phi, double loI, double hiI) {
                    double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
                    for (int e = 0; e < 8; ++e) { if (!qA(std::polar(lo, -phi), 1)) break; lo *= 0.65; }
                    for (int e = 0; e < 8; ++e) { if (qA(std::polar(hi, -phi), 1) || hi * 1.35 > maxAlpha) break; hi *= 1.35; }
                    for (int s = 0; s < R; ++s) {
                        double mid = std::sqrt(lo * hi);
                        int nV = (s >= rVote0) ? votes : 1;
                        if (qA(std::polar(mid, -phi), nV)) hi = mid; else lo = mid;
                    }
                    return Kslot / std::sqrt(lo * hi);
                };
                double mP = measP(phiDom + M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
                double mM = measP(phiDom - M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
                double domMag = (mP + mM) / std::sqrt(3.0), subSig = (phiDom < 0.1) ? (mM - mP) : (mP - mM);
                int64_t alphaBias = std::max<int64_t>(1, std::llround(std::min(maxAlpha, Kslot / std::max(1.0, domMag))));
                double targetRawIm = (static_cast<double>(alphaBias) * domMag) / sc.rescaleToRaw;
                Ciphertext<DCRTPoly> ctBase = (phiDom > 0.1) ? ScaleCiphertextInt64(ctR, alphaBias) : ScaleCiphertextInt64(ctI, -alphaBias);
                cc->GetScheme()->ModReduceInternalInPlace(ctBase, 1);
                std::vector<double> bv(Nh, 0.0); bv[k] = targetRawIm / ctBase->GetScalingFactor();
                auto ptB = cc->MakeCKKSPackedPlaintext(bv, 1, ctBase->GetLevel());
                auto ctS = cc->GetScheme()->MultByMonomial(cc->EvalAdd(ctBase, ptB), Nh);
                int sAb = 0; for (int q = 0; q < signVotes; ++q) { Plaintext pt; try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { sAb++; } }
                double sg = (sAb > signVotes / 2) ? 1.0 : -1.0;
                ourSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig) : std::complex<double>(sg * subSig, sg * domMag);
            }
            RecoverySummary sumO;
            VerifyAndAuditTower0(ct0, ourSlots, trueE0Poly, kp.secretKey, kp.publicKey, sumO, 1, true);
            if (sumO.skMatchCoeffs == N) ourOk++;
            ourExact += sumO.exactE0Coeffs;
        }
        std::cout << "  log2(sigma)=" << static_cast<int>(fBits)
                  << " | Guo: SK=" << guoOk << "/" << nTrials << " exact_coeffs=" << (guoExact / nTrials) << "/" << N
                  << " | This_paper: SK=" << ourOk << "/" << nTrials << " exact_coeffs=" << (ourExact / nTrials) << "/" << N << "\n" << std::flush;
    }
}

// Reproduces Table 7 (tab:breakdown) stratified 4-category table directly from logs/exp_ex01_stressed_50trials.log
static void RunTable7StratifiedPostprocess(const std::string& logPath) {
    std::ifstream in(logPath);
    if (!in) {
        std::cerr << "Could not open " << logPath << " (run EX01 first).\n";
        return;
    }
    struct Stratum { int cnt = 0; double wTrue = 0, wUsed = 0, pkLogInf = 0; int skOk = 0; };
    Stratum st[2][2]; // [cap5Ex][sk]
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("ROW ", 0) != 0) continue;
        auto getVal = [&](const std::string& key) -> double {
            size_t pos = line.find(key);
            if (pos == std::string::npos) return 0.0;
            pos += key.size();
            while (pos < line.size() && line[pos] == ' ') pos++;
            return std::stod(line.substr(pos));
        };
        int wT = static_cast<int>(getVal("wTrue="));
        int wU = static_cast<int>(getVal("wUsed="));
        int cap5 = static_cast<int>(getVal("cap5Ex="));
        int sk = static_cast<int>(getVal("SK_exact="));
        double pkL = getVal("pkLogInf=");
        auto& s = st[cap5 ? 1 : 0][sk ? 1 : 0];
        s.cnt++; s.wTrue += wT; s.wUsed += wU; s.pkLogInf += pkL; s.skOk += sk;
    }
    std::cout << "\n==================== TABLE 7 (tab:breakdown) STRATIFIED SUMMARY ====================\n";
    const int order[4][2] = {{0, 1}, {1, 1}, {0, 0}, {1, 0}};
    Stratum agg;
    for (int i = 0; i < 4; ++i) {
        int c = order[i][0], k = order[i][1];
        const auto& s = st[c][k];
        agg.cnt += s.cnt; agg.wTrue += s.wTrue; agg.wUsed += s.wUsed; agg.pkLogInf += s.pkLogInf; agg.skOk += s.skOk;
        double d = std::max(1, s.cnt);
        std::cout << "  cap5Ex=" << c << ", SK=" << k << " | Count=" << s.cnt
                  << " | mean wTrue=" << std::fixed << std::setprecision(2) << (s.wTrue / d)
                  << " | mean wUsed=" << (s.wUsed / d)
                  << " | mean pkLogInf=" << (s.pkLogInf / d)
                  << " | SK=" << s.skOk << "/" << s.cnt << "\n";
    }
    double d = std::max(1, agg.cnt);
    std::cout << "  Aggregate        | Count=" << agg.cnt
              << " | mean wTrue=" << std::fixed << std::setprecision(2) << (agg.wTrue / d)
              << " | mean wUsed=" << (agg.wUsed / d)
              << " | mean pkLogInf=" << (agg.pkLogInf / d)
              << " | SK=" << agg.skOk << "/" << agg.cnt << "\n";
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string mode = (argc > 1) ? argv[1] : "all";
    int nOv = (argc > 2) ? std::stoi(argv[2]) : -1;

    if (mode == "tab3_4096" || mode == "all") {
        int nt = (nOv > 0) ? nOv : 50;
        RunAlg2At4096(false, 0.0,  13, 1, 7, 1, nt, "TAB3_Dyn_N4096_p55");
        RunAlg2At4096(true,  50.0, 13, 5, 7, 5, nt, "TAB3_DP50_N4096_p59");
    }
    if (mode == "tab9_hybrid" || mode == "all") {
        int nt = (nOv > 0) ? nOv : 50;
        RunDynamicCompressed(4096, 55, 6, 0.05, FIXEDMANUAL, HEStd_NotSet,      nt, true,  "TAB9_Hybrid_N4096_R6");
        RunDynamicCompressed(8192, 59, 7, 0.07, FIXEDMANUAL, HEStd_128_classic, nt, true,  "TAB9_Hybrid_N8192_R7");
    }
    if (mode == "tab10_largen_dyn" || mode == "all") {
        int nt = (nOv > 0) ? nOv : 1;
        RunDynamicCompressed(16384, 59, 8, 0.07, FIXEDMANUAL, HEStd_128_classic, nt, false, "TAB10_Dyn_N16384_R8");
        RunDynamicCompressed(32768, 59, 8, 0.07, FIXEDMANUAL, HEStd_128_classic, nt, false, "TAB10_Dyn_N32768_R8");
    }
    if (mode == "tab11_guo" || mode == "all") {
        int nt = (nOv > 0) ? nOv : 1;
        RunGuoComparisonAllLevels(nt);
    }
    if (mode == "tab7_stratum" || mode == "all") {
        RunTable7StratifiedPostprocess("logs/exp_ex01_stressed_50trials.log");
    }
    return 0;
}
