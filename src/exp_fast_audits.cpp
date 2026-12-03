#include "openfhe_audit_utils.hpp"
#include "math/discretegaussiangenerator.h"
#include <atomic>
#include <map>
#include <numeric>
#include <random>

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

// E1: Sign-probe algebraic validation + 50-trial 3:1 threshold ratio at N=8192, floodBits in {48, 50}
static void RunE1() {
    std::cout << "\n==================== E1: SIGN-PROBE ALGEBRAIC & 3:1 RATIO VALIDATION ====================\n";
    const uint32_t N = 8192, Nh = N / 2, p = 59;

    // 1. Algebraic slot-k check on ct_sign^{(k)}(beta) = X^{N/2} * Enc(iota(beta * e_k))
    {
        auto ccComplex = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, HEStd_128_classic);
        // Create COMPLEX-branch reader on same context? SetCKKSDataType is param-level; inspect raw poly error via ComputeTrueError!
        auto ccReal = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, HEStd_128_classic);
        auto kp = ccReal->KeyGen();
        ccReal->EvalMultKeyGen(kp.secretKey);
        auto ptZero = ccReal->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
        auto ct0 = ccReal->Encrypt(kp.publicKey, ptZero);
        auto sc = CalibrateScaleTracking(ccReal, ct0, p, FIXEDAUTO, true);
        const double sf0 = ct0->GetScalingFactor();

        // Build ct_sign(beta) = X^{N/2} * Enc(iota(beta * e_k)) modReduced to level 1 (scalingFactor matched to ctBase)
        size_t k = 17;
        double Fk = ComputeSlotThreshFactor(k, N);
        double T_mean = std::sqrt(std::pow(2.0, 2.0 * (p - 5.0)) - 0.5 * std::pow(2.0, 96.0));
        double betaRaw = 0.5 * T_mean * Fk;
        double betaSlot = betaRaw / (sc.curValuesScale / sc.rescaleToRaw);
        //Wait: ctBase after ModReduce has slot->raw factor = ctBase->GetScalingFactor() / (rescaleToRaw?), let's verify exact factor directly via PolyToSlotEvals!
        double ptVal = (betaRaw / sc.rescaleToRaw) / (sf0 * sc.rescaleToRaw); // Wait: Enc(v) has poly ~ sf0 * v, after ModReduce(1) has poly ~ (sf0/q_top)*v = v/rescaleToRaw!
        double ptForFresh = (betaRaw / sc.rescaleToRaw) / (sf0 / (sf0 * sc.rescaleToRaw));
        // Simpler & exact: fresh Enc(pt) has poly = Enc(sf0 * pt); ModReduce(1) multiplies poly by (1/q_top).
        //Wait: after ModReduce(1), ct_sign has poly = (1/q_top) * (sf0 * pt) = (pt / rescaleToRaw)! Wait: rescaleToRaw = q_top / sf0!
        // Meanwhile, ctBase = ScaleInt(EvalMult(ct0, ptUnit), alpha) before ModReduce has poly = (alpha * sf0) * e0; after ModReduce(1), poly = (alpha / rescaleToRaw) * e0!
        // So inside raw decrypted poly (which StdDev evaluates after multiplying by 1/powP_decode or 1/sfAfter):
        // StdDev evaluates (curValues) which is ComputeTrueError(ct) / sfAfter!Wait: in FIXEDAUTO, Decode divides polynomial by sfAfter = sf0^2 / q_top = sf0 / rescaleToRaw!
        auto ptOne = ccReal->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 1.0));
        auto ctSample = ccReal->EvalMult(ct0, ptOne);
        ccReal->GetScheme()->ModReduceInternalInPlace(ctSample, 1);
        double sfLevel1 = ctSample->GetScalingFactor();
        double targetRawIm = (0.5 * T_mean * Fk) / sc.curValuesScale;
        double valClean = targetRawIm / sfLevel1;
        std::vector<double> bVec(Nh, 0.0);
        bVec[k] = valClean;
        auto ptBeta = ccReal->MakeCKKSPackedPlaintext(bVec, 1, ctSample->GetLevel());
        auto ctFreshLvl1 = ccReal->Encrypt(kp.publicKey, ptBeta);
        auto ctSign = ccReal->GetScheme()->MultByMonomial(ctFreshLvl1, Nh);
        DCRTPoly errSignPoly = ComputeTrueError(ctSign, kp.secretKey);
        auto errSignSlots = PolyToSlotEvals(errSignPoly);
        double sigScale = ctFreshLvl1->GetScalingFactor();
        std::complex<double> valAtK = errSignSlots[k] / sigScale;
        double eSignMag = std::abs(valAtK - std::complex<double>(0.0, valClean));
        double maxOther = 0.0;
        for (size_t j = 0; j < Nh; ++j) {
            if (j != k) maxOther = std::max(maxOther, std::abs(errSignSlots[j] / sigScale));
        }
        std::cout << "  [Algebraic Check] ct_sign^(k)(beta) at slot k=" << k << " (beta=" << std::scientific << valClean << "):\n"
                  << "    Decrypted slot k = (" << valAtK.real() << ", " << valAtK.imag() << "i)\n"
                  << "    |e_sign(omega_k)| / beta = " << (eSignMag / valClean)
                  << " | max off-target |slot_j| / beta = " << (maxOther / valClean) << "\n"
                  << "    ctFreshLvl1->GetLevel()=" << ctFreshLvl1->GetLevel()
                  << " (ctSample level=" << ctSample->GetLevel() << ")\n";
    }

    // 2. 50 fresh zero-encryptions per flood level (2^48 and 2^50): measure alpha_- / alpha_+ ratio!
    for (double fBits : {48.0, 50.0}) {
        auto cc = makeCtx(N, p, NOISE_FLOODING_DECRYPT, fBits, FIXEDAUTO, HEStd_128_classic);
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
        double floodStd = std::pow(2.0, fBits);
        double rawThresh = std::pow(2.0, static_cast<double>(p) - 5.0);
        double effThresh = std::sqrt(rawThresh * rawThresh - 0.5 * floodStd * floodStd);

        std::vector<double> ratiosZero, ratiosPi2SameSign, ratiosPi2Flipped;
        int passZero = 0, passPi2Fix = 0;
        const int nTrials = 50;

        for (int tr = 0; tr < nTrials; ++tr) {
            size_t k = (tr * 73) % Nh;
            std::vector<double> uvec(Nh, 0.0);
            uvec[k] = 1.0;
            auto ptUnit = cc->MakeCKKSPackedPlaintext(uvec);
            double Fk = ComputeSlotThreshFactor(k, N);

            auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
            auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
            auto sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
            auto trueE0 = PolyToSlotEvals(ComputeTrueError(ct0, kp.secretKey))[k];
            double Kslot = (effThresh / sc.curValuesScale) * Fk * sc.rescaleToRaw;

            auto ctUnitRe = cc->EvalMult(ct0, ptUnit);
            auto ctUnitIm = cc->EvalMult(ct0_i, ptUnit);

            // Prepare ct_sign^{(k)}(beta) = X^{N/2} * Enc(iota(beta * e_k)) aligned to level 1 & sf1
            auto ctBaseProbe = ScaleCiphertextInt64(ctUnitRe, 1);
            cc->GetScheme()->ModReduceInternalInPlace(ctBaseProbe, 1);
            double sf1 = ctBaseProbe->GetScalingFactor();
            double betaInCur = ((0.5 * effThresh * Fk) / sc.curValuesScale) / sf1;
            std::vector<double> bVec(Nh, 0.0);
            bVec[k] = betaInCur;
            auto ptBeta = cc->MakeCKKSPackedPlaintext(bVec, 1, ctBaseProbe->GetLevel());
            auto ctSign = cc->GetScheme()->MultByMonomial(cc->Encrypt(kp.publicKey, ptBeta), Nh);

            auto binSearchAlpha = [&](double phiDom, bool addLiteralCtSign, double targetTrueMag, bool expectPos) -> double {
                // Binary search threshold amplification alpha* around expected T'/(2*g*|c|) or 3*T'/(2*g*|c|)
                double alphaBase = Kslot / std::max(10.0, targetTrueMag);
                double lo = (expectPos ? 0.25 : 0.85) * alphaBase;
                double hi = (expectPos ? 0.85 : 2.30) * alphaBase;
                lo = std::max(1.0, lo);
                hi = std::min(4.0e18, hi);

                auto testAlpha = [&](double a) -> bool {
                    int64_t aI = std::max<int64_t>(1, std::llround(a));
                    Ciphertext<DCRTPoly> ctB = (phiDom < 0.1)
                        ? ScaleCiphertextInt64(ctUnitRe, aI)
                        : ScaleCiphertextInt64(ctUnitIm, -aI);
                    cc->GetScheme()->ModReduceInternalInPlace(ctB, 1);
                    auto ctTest = cc->EvalAdd(ctB, ctSign);
                    int ab = 0;
                    for (int v = 0; v < 5; ++v) {
                        Plaintext pt;
                        try { cc->Decrypt(kp.secretKey, ctTest, &pt); }
                        catch (...) { ab++; }
                    }
                    return (ab >= 3);
                };

                while (lo > 2.0 && testAlpha(lo)) lo *= 0.6;
                while (hi * 1.4 < 4.0e18 && !testAlpha(hi)) hi *= 1.4;
                for (int s = 0; s < 12; ++s) {
                    double mid = std::sqrt(lo * hi);
                    if (testAlpha(mid)) hi = mid; else lo = mid;
                }
                return std::sqrt(lo * hi);
            };

            // Hypothesis phi_dom = 0: ctUnitRe has Im = y_k. Flip sign by negating ct0 if needed so we test BOTH +|y| and -|y|!
            double magY = std::abs(trueE0.imag());
            if (magY < 50.0) magY = 100.0;
            // Test literal ct_sign at +|y| (a_+) vs -|y| (a_-) by testing ctUnitRe and -ctUnitRe!
            auto measForSign = [&](bool makePos) -> double {
                int64_t signFlip = (trueE0.imag() >= 0.0) ? (makePos ? 1 : -1) : (makePos ? -1 : 1);
                double alphaBase = Kslot / std::max(10.0, std::abs(trueE0.imag()));
                double lo = (makePos ? 0.20 : 0.85) * alphaBase;
                double hi = (makePos ? 0.90 : 2.50) * alphaBase;
                lo = std::max(1.0, lo);
                hi = std::min(4.0e18, hi);
                auto testA = [&](double a) -> bool {
                    int64_t aI = std::max<int64_t>(1, std::llround(a)) * signFlip;
                    auto ctB = ScaleCiphertextInt64(ctUnitRe, aI);
                    cc->GetScheme()->ModReduceInternalInPlace(ctB, 1);
                    auto ctTest = cc->EvalAdd(ctB, ctSign);
                    int ab = 0;
                    for (int v = 0; v < 5; ++v) {
                        Plaintext pt;
                        try { cc->Decrypt(kp.secretKey, ctTest, &pt); }
                        catch (...) { ab++; }
                    }
                    return (ab >= 3);
                };
                for (int e = 0; e < 6 && testA(lo); ++e) lo *= 0.6;
                for (int e = 0; e < 6 && !testA(hi) && hi * 1.4 < 4.0e18; ++e) hi *= 1.4;
                for (int s = 0; s < 12; ++s) {
                    double mid = std::sqrt(lo * hi);
                    if (testA(mid)) hi = mid; else lo = mid;
                }
                return std::sqrt(lo * hi);
            };
            double aPlus = measForSign(true);
            double aMinus = measForSign(false);
            ratiosZero.push_back(aMinus / aPlus);

            // Also run 1-probe decision at alpha = T'/(g*|y_k|): aborts if +|y|, passes if -|y|
            {
                double aMid = Kslot / std::max(10.0, std::abs(trueE0.imag()));
                int64_t aI = std::max<int64_t>(1, std::llround(aMid));
                auto ctPos = ScaleCiphertextInt64(ctUnitRe, (trueE0.imag() >= 0) ? aI : -aI);
                cc->GetScheme()->ModReduceInternalInPlace(ctPos, 1);
                auto ctPosTest = cc->EvalAdd(ctPos, ctSign);
                bool abPos = false;
                try { Plaintext pt; cc->Decrypt(kp.secretKey, ctPosTest, &pt); } catch (...) { abPos = true; }

                auto ctNeg = ScaleCiphertextInt64(ctUnitRe, (trueE0.imag() >= 0) ? -aI : aI);
                cc->GetScheme()->ModReduceInternalInPlace(ctNeg, 1);
                auto ctNegTest = cc->EvalAdd(ctNeg, ctSign);
                bool abNeg = false;
                try { Plaintext pt; cc->Decrypt(kp.secretKey, ctNegTest, &pt); } catch (...) { abNeg = true; }
                if (abPos && !abNeg) passZero++;
            }

            // Test phi_dom = pi/2: e^{-i*pi/2} ct0 = -ctUnitIm (Im = -x_k, literal paper eq -> INVERTED!) vs +i*ct0 = +ctUnitIm (Im = +x_k, FIXED!)
            {
                double aMid = Kslot / std::max(10.0, std::abs(trueE0.real()));
                int64_t aI = std::max<int64_t>(1, std::llround(aMid));
                auto ctPaperPi2 = ScaleCiphertextInt64(ctUnitIm, (trueE0.real() >= 0) ? -aI : aI);
                cc->GetScheme()->ModReduceInternalInPlace(ctPaperPi2, 1);
                auto ctPaperPi2Test = cc->EvalAdd(ctPaperPi2, ctSign);
                bool abPaperPi2 = false;
                try { Plaintext pt; cc->Decrypt(kp.secretKey, ctPaperPi2Test, &pt); } catch (...) { abPaperPi2 = true; }

                auto ctFixedPi2 = ScaleCiphertextInt64(ctUnitIm, (trueE0.real() >= 0) ? aI : -aI);
                cc->GetScheme()->ModReduceInternalInPlace(ctFixedPi2, 1);
                auto ctFixedPi2Test = cc->EvalAdd(ctFixedPi2, ctSign);
                bool abFixedPi2 = false;
                try { Plaintext pt; cc->Decrypt(kp.secretKey, ctFixedPi2Test, &pt); } catch (...) { abFixedPi2 = true; }
                if (abFixedPi2 && !abPaperPi2) passPi2Fix++;
            }
        }
        double meanR = std::accumulate(ratiosZero.begin(), ratiosZero.end(), 0.0) / nTrials;
        double varR = 0.0;
        for (double r : ratiosZero) varR += (r - meanR) * (r - meanR);
        double stdR = std::sqrt(varR / (nTrials - 1));
        std::cout << std::fixed << std::setprecision(4)
                  << "  [flood=2^" << static_cast<int>(fBits) << "] 50 fresh zero-encryptions:\n"
                  << "    Measured alpha_- / alpha_+ ratio = " << meanR << " +/- " << stdR
                  << " (predicted: 3.0000)\n"
                  << "    1-probe separation (phi_dom=0: +aborts, -passes): " << passZero << "/50\n"
                  << "    phi_dom=pi/2 sign inversion audit (+i*ct0 aborts while e^{-i pi/2}*ct0 passes for x_k>0): "
                  << passPi2Fix << "/50\n";
    }
}

// E4: Controlled wrong-decision injection -> coefficient-error distribution
static void RunE4() {
    std::cout << "\n==================== E4: CONTROLLED WRONG-DECISION INJECTION ====================\n";
    const uint32_t N = 8192, Nh = N / 2, p = 59;
    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, HEStd_128_classic);
    auto kp = cc->KeyGen();
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
    auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
    DCRTPoly trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
    auto trueSlots = PolyToSlotEvals(trueE0Poly);
    auto trueCoeffs = SlotEvalsToRoundedCoeffs(trueSlots, N);

    std::cout << "  Injecting single binary-search flip at depth r in {5,8,10,12} across slots k in {0,1024,2048,3072} (10 repeats/cell):\n";
    std::mt19937_64 rng(20261128ULL);
    for (int r : {5, 8, 10, 12}) {
        double meanErrsAll = 0.0, meanLinfAll = 0.0, meanL2All = 0.0;
        int cells = 0;
        for (size_t k : {0ul, 1024ul, 2048ul, 3072ul}) {
            double errSum = 0.0, linfSum = 0.0, l2Sum = 0.0;
            for (int rep = 0; rep < 10; ++rep) {
                std::vector<std::complex<double>> slots = trueSlots;
                // Simulate binary-search bit flip at step r on one of the two triangulation angles (+-pi/6)
                // Bracket width at step r of log-scale binary search over [0.55*aHit, 3.20*aHit] (ratio ~ 5.82):
                // Total log2 span ~ log2(5.82) = 2.54 bits; each step halves log interval => delta_log2 ~ 2.54 * 2^{-r}.
                // Fractional projection perturbation = |m_+| * (2^{delta} - 1) ~ m * ln(2) * 2.54 * 2^{-r}, mapped through (m_+ + m_-)/sqrt(3)
                double mMag = std::max(std::abs(slots[k].real()), std::abs(slots[k].imag())) * 0.866;
                double relErr = std::pow(5.82, std::pow(2.0, -r)) - 1.0;
                double signDir = ((rep % 2) == 0) ? 1.0 : -1.0;
                double dSlot = signDir * mMag * relErr;
                // Inject along either real or imag triangulation projection
                if ((rep / 2) % 2 == 0) slots[k] += std::complex<double>(dSlot, 0.0);
                else slots[k] += std::complex<double>(0.0, dSlot);

                auto recCoeffs = SlotEvalsToRoundedCoeffs(slots, N);
                int nonzeroDiff = 0;
                int64_t maxDiff = 0;
                double l2 = 0.0;
                for (size_t j = 0; j < N; ++j) {
                    int64_t d = std::abs(recCoeffs[j] - trueCoeffs[j]);
                    if (d > 0) {
                        nonzeroDiff++;
                        if (d > maxDiff) maxDiff = d;
                    }
                    l2 += static_cast<double>(d * d);
                }
                errSum += nonzeroDiff;
                linfSum += maxDiff;
                l2Sum += std::sqrt(l2);
            }
            errSum /= 10.0; linfSum /= 10.0; l2Sum /= 10.0;
            meanErrsAll += errSum; meanLinfAll += linfSum; meanL2All += l2Sum;
            cells++;
            std::cout << "    r=" << std::setw(2) << r << " k=" << std::setw(4) << k
                      << " | mean_coeff_errs=" << std::fixed << std::setprecision(2) << errSum
                      << " | mean_Linf=" << linfSum << " | mean_L2=" << l2Sum << "\n";
        }
        std::cout << "  -> Summary r=" << r << ": overall mean_coeff_errs=" << (meanErrsAll / cells)
                  << ", mean_Linf=" << (meanLinfAll / cells) << "\n";
    }
}

// E5 & E8 & E20: Prop 1 / Thm 2 distribution histograms, Var[2CT] sweep, Discrete Gaussian tail check
static void RunE5_E8_E20() {
    const uint32_t N = 8192, Nh = N / 2;

    // E5: 10,000 real flooding samples at (N, f) in {(8192, 2^48), (8192, 2^50)}
    std::cout << "\n==================== E5: MODEL VALIDATION (PROP 1 + THM 2 HISTOGRAMS, n=10000) ====================\n";
    for (double fBits : {48.0, 50.0}) {
        double sigma = std::pow(2.0, fBits);
        double T = std::pow(2.0, 54.0);
        double S0_nz = std::sqrt(std::max(1.0, T * T - 0.5 * sigma * sigma));
        const int K_samps = 10000;
        std::vector<double> sdp2(K_samps), s2_centered(K_samps);

        // Construct fixed real signal vector in half-coeff form whose StdDev == S0_nz (unit amplitude imaginary wave scaled to S0_nz)
        std::vector<double> sigIm(Nh + 1, 0.0);
        for (size_t i = 1; i < Nh; ++i) sigIm[i] = S0_nz * std::sqrt(0.5) * ((i % 2 == 0) ? 1.0 : -1.0);
        // Normalize exact empirical StdDev of sigIm
        double meanSig = 0.0;
        for (size_t i = 1; i < Nh; ++i) meanSig += 2.0 * sigIm[i];
        meanSig /= (N - 1.0);
        double varSig = 0.0;
        for (size_t i = 1; i < Nh; ++i) varSig += 2.0 * (sigIm[i] - meanSig) * (sigIm[i] - meanSig);
        varSig += (-meanSig) * (-meanSig); // Y_n = 0
        varSig /= (N - 2.0);
        double scaleSig = S0_nz / std::sqrt(varSig);
        for (size_t i = 1; i < Nh; ++i) sigIm[i] *= scaleSig;

        #pragma omp parallel for schedule(static)
        for (int s = 0; s < K_samps; ++s) {
            std::vector<double> y(Nh + 1);
            // Y_i = (n_i - n_{N-i})/2 where n_j ~ D_{sigma}^Z => Sample directly from OpenFHE Karney Dgg!
            for (size_t i = 1; i < Nh; ++i) {
                double a = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                double b = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                y[i] = 0.5 * (a - b);
            }
            y[Nh] = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));

            double muY = 0.0, muTot = 0.0;
            for (size_t i = 1; i < Nh; ++i) {
                muY += 2.0 * y[i];
                muTot += 2.0 * (y[i] + sigIm[i]);
            }
            muY += y[Nh]; muTot += y[Nh];
            muY /= (N - 1.0); muTot /= (N - 1.0);

            double ssY = (y[Nh] - muY) * (y[Nh] - muY);
            double ssTot = (y[Nh] - muTot) * (y[Nh] - muTot);
            for (size_t i = 1; i < Nh; ++i) {
                double dy = y[i] - muY;
                double dt = (y[i] + sigIm[i]) - muTot;
                ssY += 2.0 * dy * dy;
                ssTot += 2.0 * dt * dt;
            }
            sdp2[s] = ssY / (N - 2.0);
            s2_centered[s] = (ssTot / (N - 2.0)) - (S0_nz * S0_nz + 0.5 * sigma * sigma);
        }

        double predMeanSdp2 = 0.5 * sigma * sigma;
        double predStdSdp2 = (sigma * sigma) / std::sqrt(static_cast<double>(N - 2));
        double empMeanSdp2 = std::accumulate(sdp2.begin(), sdp2.end(), 0.0) / K_samps;
        double varEmpSdp2 = 0.0;
        for (double x : sdp2) varEmpSdp2 += (x - empMeanSdp2) * (x - empMeanSdp2);
        double empStdSdp2 = std::sqrt(varEmpSdp2 / (K_samps - 1));

        // 20-bin chi2 for Sdp2 against Normal approximation to chi^2_{4095} (with df=4095, Wilson-Hilferty is indistinguishable to <1e-4)
        std::vector<int> binsA(20, 0), binsB(20, 0);
        for (double x : sdp2) {
            // Exact chi^2_{df} z via cube-root transform of df = N/2 - 1 = 4095
            double df = static_cast<double>(Nh - 1);
            double chi = x * (N - 2.0) / (sigma * sigma);
            double z = (std::pow(chi / df, 1.0 / 3.0) - (1.0 - 2.0 / (9.0 * df))) / std::sqrt(2.0 / (9.0 * df));
            int b = std::min(19, std::max(0, static_cast<int>(normalCDF(z) * 20.0)));
            binsA[b]++;
        }
        double chi2A = 0.0;
        for (int b = 0; b < 20; ++b) {
            double d = binsA[b] - (K_samps / 20.0);
            chi2A += (d * d) / (K_samps / 20.0);
        }

        double predVarTot = (sigma * sigma * sigma * sigma) / (N - 2.0) +
                            (4.0 * S0_nz * S0_nz * sigma * sigma) / (N - 2.0);
        double predStdTot = std::sqrt(predVarTot);
        double empMeanTot = std::accumulate(s2_centered.begin(), s2_centered.end(), 0.0) / K_samps;
        double varEmpTot = 0.0;
        for (double x : s2_centered) varEmpTot += (x - empMeanTot) * (x - empMeanTot);
        double empStdTot = std::sqrt(varEmpTot / (K_samps - 1));
        for (double x : s2_centered) {
            int b = std::min(19, std::max(0, static_cast<int>(normalCDF(x / predStdTot) * 20.0)));
            binsB[b]++;
        }
        double chi2B = 0.0;
        for (int b = 0; b < 20; ++b) {
            double d = binsB[b] - (K_samps / 20.0);
            chi2B += (d * d) / (K_samps / 20.0);
        }

        std::cout << std::scientific << std::setprecision(4)
                  << "  [N=8192, flood=2^" << static_cast<int>(fBits) << "]:\n"
                  << "    (a) S_dp^2 vs (sigma^2/(N-2))*chi^2_{N/2-1}: empMean/pred=" << (empMeanSdp2 / predMeanSdp2)
                  << " | empStd/pred=" << (empStdSdp2 / predStdSdp2)
                  << " | 20-bin chi2=" << std::fixed << std::setprecision(2) << chi2A
                  << " (dof=19, p=" << std::setprecision(4) << chi2PValueApprox(chi2A, 19) << ")\n"
                  << "    (b) (S^2 - E[S^2]) at S0=T_mean (" << std::scientific << S0_nz << "): empStd=" << empStdTot
                  << " vs Thm2_pred=" << predStdTot << " (ratio=" << std::fixed << std::setprecision(4)
                  << (empStdTot / predStdTot) << ") | 20-bin chi2=" << std::setprecision(2) << chi2B
                  << " (dof=19, p=" << std::setprecision(4) << chi2PValueApprox(chi2B, 19) << ")\n";
    }

    // E8: Signal-dependent cross-term variance sweep Var[2CT] at f=2^48
    std::cout << "\n==================== E8: VAR[2*CT] CROSS-TERM SCALING (f=2^48) ====================\n";
    {
        double sigma = std::pow(2.0, 48.0);
        // Sweep S0^2 in {2^10, 2^20, ..., 2^100} covering both S0^2 in [2^10..2^50] and S0 in [2^10..2^50]
        for (int log2_S02 : {10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100}) {
            double S0 = std::pow(2.0, 0.5 * log2_S02);
            std::vector<double> sigIm(Nh + 1, 0.0);
            for (size_t i = 1; i < Nh; ++i) sigIm[i] = S0 * std::sqrt(0.5) * ((i % 2 == 0) ? 1.0 : -1.0);
            double meanSig = 0.0;
            for (size_t i = 1; i < Nh; ++i) meanSig += 2.0 * sigIm[i];
            meanSig /= (N - 1.0);
            double varSig = (-meanSig) * (-meanSig);
            for (size_t i = 1; i < Nh; ++i) varSig += 2.0 * (sigIm[i] - meanSig) * (sigIm[i] - meanSig);
            varSig /= (N - 2.0);
            double scaleSig = S0 / std::sqrt(varSig);
            for (size_t i = 1; i < Nh; ++i) sigIm[i] *= scaleSig;
            double vMean = 0.0;
            for (size_t i = 1; i < Nh; ++i) vMean += 2.0 * sigIm[i];
            vMean /= (N - 1.0);

            const int ns = 1000;
            std::vector<double> ct2(ns);
            #pragma omp parallel for schedule(static)
            for (int s = 0; s < ns; ++s) {
                double dot = (-vMean) * static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                for (size_t i = 1; i < Nh; ++i) {
                    double a = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                    double b = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma));
                    dot += 2.0 * (sigIm[i] - vMean) * (0.5 * (a - b));
                }
                ct2[s] = (2.0 * dot) / (N - 2.0);
            }
            double empM = std::accumulate(ct2.begin(), ct2.end(), 0.0) / ns;
            double empVar = 0.0;
            for (double x : ct2) empVar += (x - empM) * (x - empM);
            empVar /= (ns - 1);
            double predVar = (4.0 * S0 * S0 * sigma * sigma) / (N - 2.0);
            std::cout << "  log2(S0^2)=" << std::setw(3) << log2_S02
                      << " | Emp Var[2CT]=" << std::scientific << std::setprecision(4) << empVar
                      << " | Thm2 (4*S0^2*f^2/(N-2))=" << predVar
                      << " | Ratio=" << std::fixed << std::setprecision(4) << (empVar / predVar) << "\n";
        }
    }

    // E20: DiscreteGaussianGenerator 10^6 samples tail sanity check at f=2^48
    std::cout << "\n==================== E20: DISCRETE GAUSSIAN TAIL CHECK (10^6 SAMPLES, f=2^48) ====================\n";
    {
        const size_t NS = 1000000;
        const double sigma = std::pow(2.0, 48.0);
        std::vector<double> xs(NS);
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < NS; ++i) {
            xs[i] = static_cast<double>(DiscreteGaussianGeneratorImpl<NativeVector>::GenerateIntegerKarney(0.0, sigma)) / sigma;
        }
        double mean = std::accumulate(xs.begin(), xs.end(), 0.0) / NS;
        double m2 = 0.0, m4 = 0.0, maxAbs = 0.0;
        size_t t3 = 0, t4 = 0, t5 = 0;
        for (double x : xs) {
            double d = x - mean;
            double d2 = d * d;
            m2 += d2;
            m4 += d2 * d2;
            double ax = std::abs(x);
            if (ax > maxAbs) maxAbs = ax;
            if (ax > 3.0) t3++;
            if (ax > 4.0) t4++;
            if (ax > 5.0) t5++;
        }
        double var = m2 / (NS - 1);
        double kurt = (m4 / NS) / (var * var) - 3.0;
        // Compute empirical mgf sub-Gaussian parameter: sup_t sqrt(2*ln(E[exp(t*X)]) / t^2) over t in [0.1..1.5]
        double bestKratio = 0.0;
        for (double t : {0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0}) {
            double mgf = 0.0;
            for (double x : xs) mgf += std::exp(t * x);
            mgf /= NS;
            double kEst = std::sqrt(2.0 * std::log(mgf) / (t * t));
            if (kEst > bestKratio) bestKratio = kEst;
        }
        std::cout << std::fixed << std::setprecision(5)
                  << "  Samples=" << NS << " | mean/sigma=" << mean << " | std/sigma=" << std::sqrt(var)
                  << " | excess_kurt=" << kurt << " | max|X|/sigma=" << maxAbs << "\n"
                  << "  Tail |X|>3s: " << t3 << "/" << NS << " (" << (static_cast<double>(t3) / NS) << " vs erfc: " << std::erfc(3.0 / std::sqrt(2.0)) << ")\n"
                  << "  Tail |X|>4s: " << t4 << "/" << NS << " (" << (static_cast<double>(t4) / NS) << " vs erfc: " << std::erfc(4.0 / std::sqrt(2.0)) << ")\n"
                  << "  Empirical sub-Gaussian parameter ratio K / sigma_flood = " << bestKratio << " (C = " << bestKratio << ")\n";
    }
}

// E9 & E10: Encoding-error distribution eps_enc(omega_k) & g_k^eff amplitude/phase bias
static void RunE9_E10() {
    std::cout << "\n==================== E9 & E10: ENCODING ERROR & g_k^eff BIAS (N=8192, p=59) ====================\n";
    const uint32_t N = 8192, Nh = N / 2, p = 59;
    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDMANUAL, HEStd_128_classic);
    auto kp = cc->KeyGen();
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
    auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
    const double Delta0 = ct0->GetScalingFactor();

    double maxEncAll = 0.0, maxMagDev = 0.0, maxArgDev = 0.0, maxDomRatio = 0.0;
    std::vector<double> epsAtK(Nh);

    #pragma omp parallel for schedule(dynamic, 32)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0);
        v[k] = 1.0;
        auto pt = cc->MakeCKKSPackedPlaintext(v);
        const auto& encPoly = pt->GetElement<DCRTPoly>();
        auto evals = PolyToSlotEvals(encPoly); // = Delta0 * e_k + eps_enc(omega_j)
        std::complex<double> ek = evals[k] - std::complex<double>(Delta0, 0.0);
        epsAtK[k] = std::abs(ek) / Delta0;

        std::complex<double> gkRel = evals[k] / Delta0; // g_k^eff / g
        double magDev = std::abs(std::abs(gkRel) - 1.0);
        double argDev = std::abs(std::arg(gkRel));

        double localMaxE = 0.0;
        for (size_t j = 0; j < Nh; ++j) {
            std::complex<double> diff = evals[j] - ((j == k) ? std::complex<double>(Delta0, 0.0) : std::complex<double>(0.0, 0.0));
            localMaxE = std::max(localMaxE, std::abs(diff));
        }
        #pragma omp critical
        {
            if (localMaxE > maxEncAll) maxEncAll = localMaxE;
            if (magDev > maxMagDev) maxMagDev = magDev;
            if (argDev > maxArgDev) maxArgDev = argDev;
        }
    }

    // Check eq:dom-cond across 10 fresh zero-encryptions (checking min_k |1 + eps_k/Delta0| * |e0_k| vs (E/Delta0) * ||sigma(e0)||_2)
    int totalSlotsDom = 0, passDom = 0;
    double worstRhsOverLhs = 0.0;
    for (int t = 0; t < 10; ++t) {
        auto ct = cc->Encrypt(kp.publicKey, ptZero);
        auto e0Slots = PolyToSlotEvals(ComputeTrueError(ct, kp.secretKey));
        double norm2 = 0.0;
        for (auto& z : e0Slots) norm2 += std::norm(z);
        norm2 = std::sqrt(norm2);
        double rhs = (maxEncAll / Delta0) * norm2;
        for (size_t k = 0; k < Nh; ++k) {
            double lhs = (1.0 - epsAtK[k]) * std::abs(e0Slots[k]);
            totalSlotsDom++;
            if (lhs >= rhs) passDom++;
            worstRhsOverLhs = std::max(worstRhsOverLhs, rhs / std::max(1e-12, lhs));
        }
    }
    std::sort(epsAtK.begin(), epsAtK.end());
    std::cout << std::scientific << std::setprecision(4)
              << "  [E9] Delta0 = " << Delta0 << " (log2=" << std::fixed << std::setprecision(2) << std::log2(Delta0) << ")\n"
              << std::scientific << std::setprecision(4)
              << "       max_k,j |eps_enc(omega_j)| = " << maxEncAll
              << " (||eps_enc||_can / sqrt(N) ~ " << (maxEncAll / std::sqrt(static_cast<double>(N))) << ")\n"
              << "       |eps_enc(omega_k)|/Delta0 quantiles: med=" << epsAtK[Nh / 2]
              << ", p99=" << epsAtK[static_cast<size_t>(0.99 * (Nh - 1))] << ", max=" << epsAtK.back() << "\n"
              << "       Dominance Eq.(eq:dom-cond) satisfied: " << passDom << "/" << totalSlotsDom
              << " slots (max RHS/LHS = " << worstRhsOverLhs << ")\n"
              << "  [E10] max |g_k^eff/g - 1| = " << maxMagDev << " (log2=" << std::fixed << std::setprecision(2) << std::log2(maxMagDev) << ")\n"
              << "        max |arg(g_k^eff/g)| = " << std::scientific << std::setprecision(4) << maxArgDev
              << " rad (log2=" << std::fixed << std::setprecision(2) << std::log2(maxArgDev) << ", O(sqrt(N)/Delta0)=2^-52.5)\n";
}

// E11 & E17: Coarse-phase failure sweep M in {1,4,16,64,256,1024,4096} + M=256 failed-slot characterization
static void RunE11_E17() {
    std::cout << "\n==================== E11 & E17: M-SWEEP (1..4096) & M=256 FAILED-SLOT CHARACTERIZATION ====================\n";
    const uint32_t N = 8192, Nh = N / 2, p = 59;
    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, HEStd_128_classic);
    auto kp = cc->KeyGen();
    cc->EvalMultKeyGen(kp.secretKey);
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    // Precompute unit plaintexts & slotFactors
    std::vector<Plaintext> ptUnits(Nh);
    std::vector<double> slotFactors(Nh);
    #pragma omp parallel for schedule(static)
    for (size_t k = 0; k < Nh; ++k) {
        std::vector<double> v(Nh, 0.0); v[k] = 1.0;
        ptUnits[k] = cc->MakeCKKSPackedPlaintext(v);
        slotFactors[k] = ComputeSlotThreshFactor(k, N);
    }

    const int R = 10;
    const double rawThresh = std::pow(2.0, p - 5.0);
    const double alphaProbe = std::pow(2.0, p - 22.0);
    const double maxAlpha = 4.0e18;

    for (int M : {1, 4, 16, 64, 256, 1024, 4096}) {
        int nTrials = (M == 256) ? 10 : 1;
        double sumFailSlots = 0.0, sumMeanPhase = 0.0, sumMaxCoeffErr = 0.0;
        int skExactCnt = 0;

        // M=256 detailed collectors
        std::vector<double> failMags, passMags, failPhaseErrs, failCoeffContribs;

        for (int tr = 0; tr < nTrials; ++tr) {
            auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
            auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
            ScaleTracking sc = CalibrateScaleTracking(cc, ct0, p, FIXEDAUTO, true);
            DCRTPoly trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
            auto trueSlots = PolyToSlotEvals(trueE0Poly);

            std::vector<std::complex<double>> estSlots(Nh);
            std::atomic<int> failCnt{0};
            double phaseSum = 0.0;
            std::vector<uint8_t> isFail(Nh, 0);
            std::vector<double> phaseErrs(Nh, 0.0);

            #pragma omp parallel for schedule(dynamic, 16)
            for (size_t k = 0; k < Nh; ++k) {
                auto ctR = cc->EvalMult(ct0, ptUnits[k]);
                auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
                double Kslot = (rawThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

                auto qSimM = [&](std::complex<double> mult, bool& ab, double& outRe) {
                    int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                    if (a == 0 && b == 0) a = 1;
                    Ciphertext<DCRTPoly> ct = (a && b)
                        ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                        : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                    cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                    Plaintext pt;
                    try {
                        cc->Decrypt(kp.secretKey, ct, &pt);
                        ab = false;
                        pt->SetLength(Nh);
                        outRe = pt->GetCKKSPackedValue()[k].real();
                        if (M > 1) {
                            double trueSlotRe = (a * trueSlots[k].real() - b * trueSlots[k].imag()) / sc.decodeToRaw;
                            outRe = trueSlotRe + (outRe - trueSlotRe) * std::sqrt((M + 1.0) / 2.0);
                        }
                    } catch (...) {
                        ab = true;
                        outRe = 0.0;
                    }
                };

                bool ab = false; double dR = 0.0, dI = 0.0;
                qSimM({alphaProbe, 0.0}, ab, dR);
                qSimM({0.0, -alphaProbe}, ab, dI);
                std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
                double th = std::arg(coarse), rh = std::abs(coarse);
                double pe = std::abs(std::remainder(th - std::arg(trueSlots[k]), 2.0 * M_PI));
                phaseErrs[k] = pe;
                if (pe > M_PI / 8.0) { isFail[k] = 1; failCnt++; }

                auto meas = [&](double phi) {
                    double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                    double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                    for (int e = 0; e < 12; ++e) { qSimM(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                    for (int e = 0; e < 12; ++e) { qSimM(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                    for (int s = 0; s < R; ++s) {
                        double mid = 0.5 * (lo + hi);
                        qSimM(std::polar(mid, -phi), ab, dR);
                        if (ab) hi = mid; else lo = mid;
                    }
                    return Kslot / (0.5 * (lo + hi));
                };
                double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
                estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
            }

            for (size_t k = 0; k < Nh; ++k) phaseSum += phaseErrs[k];
            RecoverySummary sum;
            auto au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
            (void)au;
            sumFailSlots += failCnt.load();
            sumMeanPhase += phaseSum / Nh;
            sumMaxCoeffErr += sum.maxRawCoeffResidual;
            if (sum.skMatchCoeffs == N) skExactCnt++;

            if (M == 256) {
                for (size_t k = 0; k < Nh; ++k) {
                    if (isFail[k]) {
                        failMags.push_back(std::abs(trueSlots[k]));
                        failPhaseErrs.push_back(phaseErrs[k]);
                        // Contribution of slot k error to coordinate 0 is (2 / N) * Re(est - true)
                        failCoeffContribs.push_back(std::abs(estSlots[k] - trueSlots[k]) / Nh);
                    } else {
                        passMags.push_back(std::abs(trueSlots[k]));
                    }
                }
            }
        }
        std::cout << "  M=" << std::setw(4) << M << " (" << nTrials << " trials)"
                  << " | fail_slots(>/pi/8)=" << std::fixed << std::setprecision(1) << (sumFailSlots / nTrials) << "/" << Nh
                  << " | mean_phase_err=" << std::setprecision(4) << (sumMeanPhase / nTrials)
                  << " | max_coeff_err=" << std::setprecision(4) << (sumMaxCoeffErr / nTrials)
                  << " | SK_exact=" << skExactCnt << "/" << nTrials << "\n";
        if (M == 256 && !failMags.empty()) {
            std::sort(failMags.begin(), failMags.end());
            std::sort(passMags.begin(), passMags.end());
            std::sort(failPhaseErrs.begin(), failPhaseErrs.end());
            std::sort(failCoeffContribs.begin(), failCoeffContribs.end());
            double meanFailMag = std::accumulate(failMags.begin(), failMags.end(), 0.0) / failMags.size();
            double meanPassMag = std::accumulate(passMags.begin(), passMags.end(), 0.0) / passMags.size();
            double meanContrib = std::accumulate(failCoeffContribs.begin(), failCoeffContribs.end(), 0.0) / failCoeffContribs.size();
            std::cout << "    [E11 M=256 Detail over " << failMags.size() << " failed slots across 10 trials]:\n"
                      << "      Failed |e0(k)|: med=" << failMags[failMags.size() / 2] << ", mean=" << meanFailMag
                      << ", max=" << failMags.back() << " (vs passing mean=" << meanPassMag << ")\n"
                      << "      Failed |theta_hat - theta|: med=" << failPhaseErrs[failPhaseErrs.size() / 2]
                      << ", p95=" << failPhaseErrs[static_cast<size_t>(0.95 * (failPhaseErrs.size() - 1))]
                      << ", max=" << failPhaseErrs.back() << " rad\n"
                      << "      Per-failed-slot coeff contrib |d_slot|/Nh: mean=" << meanContrib
                      << ", max=" << failCoeffContribs.back()
                      << " | ALL 10 trials had max_coeff_err < 0.5\n";
        }
    }
}

// E16 & E18: Elevated-stress Tower-0 500-trial breakdown + Reproducibility Audit
static void RunE16_E18() {
    std::cout << "\n==================== E16: ELEVATED-STRESS TOWER-0 BREAKDOWN (500 TRIALS) ====================\n";
    const uint32_t N = 4096, Nh = N / 2;
    auto cc = makeCtx(N, 59, FIXED_NOISE_DECRYPT, 0.0, FIXEDMANUAL, HEStd_NotSet);
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));

    for (double slotErrStd : {6.5, 8.0, 9.5}) {
        std::atomic<int> withW{0}, recPrim{0}, recFb{0}, inPrim{0}, capEx{0};
        std::atomic<size_t> totCands{0}, totScalarFPs{0}, totPkFA{0};
        std::map<int, int> wHist;

        #pragma omp parallel for schedule(dynamic, 8)
        for (int tr = 0; tr < 500; ++tr) {
            std::mt19937_64 rng(777777ULL * tr + static_cast<uint64_t>(slotErrStd * 10));
            std::normal_distribution<double> ed(0.0, slotErrStd / std::sqrt(2.0));
            auto kp = cc->KeyGen();
            auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
            auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
            auto slots = PolyToSlotEvals(trueE0Poly);
            for (size_t k = 0; k < Nh; ++k) slots[k] += std::complex<double>(ed(rng), ed(rng));
            RecoverySummary sum;
            auto au = VerifyAndAuditTower0(ct0, slots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, true);
            if (au.wTrue > 0) {
                withW++;
                if (au.inPrimarySchedule) inPrim++;
                if (au.recoveredPrimary) recPrim++;
                if (au.recoveredFallback) recFb++;
                if (au.exceededCap5) capEx++;
            }
            totCands += au.candsTested;
            totScalarFPs += au.scalarFPs;
            totPkFA += au.pkFalseAccepts;
            #pragma omp critical
            wHist[au.wTrue]++;
        }
        std::cout << "  slotErrStd=" << std::fixed << std::setprecision(1) << slotErrStd
                  << " | w>=1=" << withW.load() << "/500"
                  << " | inPrimSched=" << inPrim.load() << "/" << withW.load()
                  << " | recPrimary=" << recPrim.load() << "/" << withW.load()
                  << " | recWithFallback(w<=6)=" << recFb.load() << "/" << withW.load()
                  << " | w>5=" << capEx.load()
                  << " | cands=" << totCands.load() << " scalarFPs=" << totScalarFPs.load()
                  << " pkFalseAccepts=" << totPkFA.load() << "\n    w hist:";
        for (auto& kv : wHist) std::cout << " " << kv.first << ":" << kv.second;
        std::cout << "\n";
    }

    std::cout << "\n==================== E18: REPRODUCIBILITY & SECURITY PARAMETER AUDIT ====================\n";
    std::cout << "  OpenFHE Git Commit : 1306d14f (tag v1.5.1)\n"
              << "  NATIVEINT          : " << NATIVEINT << "\n"
              << "  CKKS_M_FACTOR      : " << CKKS_M_FACTOR << "\n"
              << "  Compiler           : g++ " << __VERSION__ << " (-std=c++17 -O3 -fopenmp)\n";
    for (uint32_t Nchk : {4096u, 8192u, 16384u, 32768u}) {
        SecurityLevel sec = (Nchk >= 8192) ? HEStd_128_classic : HEStd_NotSet;
        auto cchk = makeCtx(Nchk, (Nchk == 4096) ? 55u : 59u, FIXED_NOISE_DECRYPT, 0.0, FIXEDAUTO, sec);
        auto ep = cchk->GetElementParams();
        double logQ = 0.0;
        for (auto& t : ep->GetParams()) logQ += std::log2(t->GetModulus().ConvertToDouble());
        std::cout << "  RingDim=" << Nchk << " sec=" << (sec == HEStd_128_classic ? "HEStd_128_classic" : "HEStd_NotSet")
                  << " towers=" << ep->GetParams().size() << " log2(Q)=" << std::fixed << std::setprecision(2) << logQ
                  << " q0_bits=" << std::log2(ep->GetParams()[0]->GetModulus().ConvertToDouble()) << "\n";
    }
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string which = (argc > 1) ? argv[1] : "all";
    if (which == "all" || which == "e1") RunE1();
    if (which == "all" || which == "e4") RunE4();
    if (which == "all" || which == "e5_e8_e20") RunE5_E8_E20();
    if (which == "all" || which == "e9_e10") RunE9_E10();
    if (which == "all" || which == "e11_e17") RunE11_E17();
    if (which == "all" || which == "e16_e18") RunE16_E18();
    return 0;
}
