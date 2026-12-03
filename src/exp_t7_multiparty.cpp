#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <numeric>
#include <random>

using namespace lbcrypto;
using namespace ckks_audit;

static void RunThreshCell(uint32_t numParties, const std::string& pathMode,
                          double perPartyBits, int refineSteps, int votes,
                          int nTrials, const std::string& label) {
    const uint32_t N = 4096, Nh = N / 2, p = 59;
    CCParams<CryptoContextCKKSRNS> params;
    params.SetRingDim(N);
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(p);
    params.SetFirstModSize(60);
    params.SetSecretKeyDist(UNIFORM_TERNARY);
    params.SetSecurityLevel(HEStd_NotSet);
    params.SetCKKSDataType(REAL);
    ScalingTechnique scTech = (pathMode == "NATIVE_FLOOD") ? FIXEDAUTO : FIXEDMANUAL;
    params.SetScalingTechnique(scTech);
    double partyStd = std::pow(2.0, perPartyBits);
    if (pathMode == "NATIVE_FLOOD") {
        params.SetDecryptionNoiseMode(NOISE_FLOODING_DECRYPT);
        params.SetExecutionMode(EXEC_EVALUATION);
        params.SetNoiseEstimate(perPartyBits - (15.0 + std::log2(std::sqrt(12.0))));
    } else {
        params.SetDecryptionNoiseMode(FIXED_NOISE_DECRYPT);
        if (pathMode == "NATIVE_MPSD") {
            partyStd = static_cast<double>(NoiseFlooding::MP_SD);
        } else {
            partyStd = std::sqrt(partyStd * partyStd + std::pow(2.0, 40.0));
        }
    }

    auto cc = GenCryptoContext(params);
    cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE); cc->Enable(MULTIPARTY);

    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double effThresh = std::sqrt(std::max(1.0, rawThresh * rawThresh - 0.5 * numParties * partyStd * partyStd));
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

    int skOk = 0, pkOk = 0;
    size_t totCands = 0, totSFP = 0, totPkFA = 0;
    double sumQ = 0.0, sumT = 0.0, sumW = 0.0;

    std::cout << "\n==================== [" << label << "] P=" << numParties << " mode=" << pathMode
              << " sigma_party=2^" << static_cast<int>(perPartyBits) << " trials=" << nTrials << " ====================\n" << std::flush;

    for (int tr = 0; tr < nTrials; ++tr) {
        std::vector<KeyPair<DCRTPoly>> parties(numParties);
        parties[0] = cc->KeyGen();
        auto jointPk = parties[0].publicKey;
        DCRTPoly jointSkEl = parties[0].secretKey->GetPrivateElement().Clone();
        for (uint32_t r = 1; r < numParties; ++r) {
            parties[r] = cc->MultipartyKeyGen(jointPk);
            jointPk = parties[r].publicKey;
            jointSkEl += parties[r].secretKey->GetPrivateElement();
        }
        auto kpTmp = cc->KeyGen();
        auto jointSk = kpTmp.secretKey;
        jointSk->SetPrivateElement(std::move(jointSkEl));

        auto evalMultKey = cc->KeySwitchGen(parties[0].secretKey, parties[0].secretKey);
        for (uint32_t r = 1; r < numParties; ++r) {
            auto rk = cc->MultiKeySwitchGen(parties[r].secretKey, parties[r].secretKey, evalMultKey);
            evalMultKey = cc->MultiAddEvalKeys(evalMultKey, rk, parties[r].publicKey->GetKeyTag());
        }
        auto sq = cc->MultiMultEvalKey(parties[0].secretKey, evalMultKey, jointPk->GetKeyTag());
        for (uint32_t r = 1; r < numParties; ++r) {
            auto sqr = cc->MultiMultEvalKey(parties[r].secretKey, evalMultKey, jointPk->GetKeyTag());
            sq = cc->MultiAddEvalMultKeys(sq, sqr, sq->GetKeyTag());
        }
        cc->InsertEvalMultKey({sq});

        auto ct0 = cc->Encrypt(jointPk, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, scTech, true);
        auto trueE0Poly = ComputeTrueError(ct0, jointSk);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> fusionCalls{0};
        std::vector<std::complex<double>> estSlots(Nh);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            thread_local std::mt19937_64 rng(900001ULL + k * 131 + tr * 104729);
            std::normal_distribution<double> injDist(0.0, std::pow(2.0, perPartyBits));
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

            auto thAbort = [&](std::complex<double> mult, int nV) -> bool {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);

                int abC = 0;
                for (int v = 0; v < nV; ++v) {
                    std::vector<Ciphertext<DCRTPoly>> ctVec{ct}, shares;
                    shares.reserve(numParties);
                    shares.push_back(cc->MultipartyDecryptLead(ctVec, parties[0].secretKey)[0]);
                    for (uint32_t r = 1; r < numParties; ++r)
                        shares.push_back(cc->MultipartyDecryptMain(ctVec, parties[r].secretKey)[0]);
                    if (pathMode == "INJECTED_FLOOD") {
                        std::vector<int64_t> nvSum(N, 0);
                        for (uint32_t r = 0; r < numParties; ++r) {
                            for (size_t j = 0; j < N; ++j) nvSum[j] += static_cast<int64_t>(std::llround(injDist(rng)));
                        }
                        auto params1 = shares[0]->GetElements()[0].GetParams();
                        DCRTPoly np = Int64VecToDCRTPoly(nvSum, params1);
                        np.SetFormat(Format::EVALUATION);
                        auto elems = shares[0]->GetElements();
                        elems[0] += np;
                        shares[0]->SetElements(std::move(elems));
                    }
                    Plaintext pt; fusionCalls++;
                    try { cc->MultipartyDecryptFusion(shares, &pt); } catch (...) { abC++; }
                }
                return (abC > nV / 2);
            };

            double aP = std::max(16.0, Kslot / (512.0 * typicalE0));
            bool h0 = false, h1 = false; double aHit = aP;
            for (int step = 0; step < 30; ++step) {
                h0 = thAbort(std::polar(aP, 0.0), 1);
                if (h0) { aHit = aP; h1 = thAbort(std::polar(aP, -M_PI / 2.0), 1); break; }
                h1 = thAbort(std::polar(aP, -M_PI / 2.0), 1);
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
                    bool x0 = thAbort(std::polar(aTb, 0.0), 1);
                    bool x1 = thAbort(std::polar(aTb, -M_PI / 2.0), 1);
                    if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                    if (x1 && !x0) { phiDom = M_PI / 2.0; aHit = aTb; break; }
                    if (!x0 && !x1) { aHit = aTb / 0.72; break; }
                    aTb *= 0.72;
                }
            }
            auto measP = [&](double phi, double loI, double hiI) -> double {
                double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
                for (int e = 0; e < 8; ++e) { if (!thAbort(std::polar(lo, -phi), 1)) break; lo *= 0.65; }
                for (int e = 0; e < 8; ++e) { if (thAbort(std::polar(hi, -phi), 1) || hi * 1.35 > maxAlpha) break; hi *= 1.35; }
                for (int s = 0; s < refineSteps; ++s) {
                    double mid = std::sqrt(lo * hi);
                    int nV = (s >= 7) ? votes : 1;
                    if (thAbort(std::polar(mid, -phi), nV)) hi = mid; else lo = mid;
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

            std::vector<Ciphertext<DCRTPoly>> ctVec{ctS}, shares;
            shares.push_back(cc->MultipartyDecryptLead(ctVec, parties[0].secretKey)[0]);
            for (uint32_t r = 1; r < numParties; ++r)
                shares.push_back(cc->MultipartyDecryptMain(ctVec, parties[r].secretKey)[0]);
            if (pathMode == "INJECTED_FLOOD") {
                std::vector<int64_t> nvSum(N, 0);
                for (uint32_t r = 0; r < numParties; ++r) {
                    for (size_t j = 0; j < N; ++j) nvSum[j] += static_cast<int64_t>(std::llround(injDist(rng)));
                }
                auto params1 = shares[0]->GetElements()[0].GetParams();
                DCRTPoly np = Int64VecToDCRTPoly(nvSum, params1);
                np.SetFormat(Format::EVALUATION);
                auto elems = shares[0]->GetElements();
                elems[0] += np;
                shares[0]->SetElements(std::move(elems));
            }
            Plaintext pt; fusionCalls++;
            bool signPos = false;
            try { cc->MultipartyDecryptFusion(shares, &pt); signPos = false; } catch (...) { signPos = true; }
            double sg = signPos ? 1.0 : -1.0;
            estSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig)
                                         : std::complex<double>(sg * subSig, sg * domMag);
        }

        RecoverySummary sum;
        auto au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, jointSk, jointPk, sum, numParties, false);
        auto t1 = std::chrono::high_resolution_clock::now();
        double dt = std::chrono::duration<double>(t1 - t0).count();
        if (sum.skMatchCoeffs == N) skOk++;
        if (sum.pkCheckPassed) pkOk++;
        totCands += au.candsTested; totSFP += au.scalarFPs; totPkFA += au.pkFalseAccepts;
        sumQ += fusionCalls.load(); sumT += dt; sumW += sum.borderlineFlipsUsed;

        if ((tr + 1) % 10 == 0 || tr + 1 == nTrials) {
            std::cout << "  [" << (tr + 1) << "/" << nTrials << "] ok=" << (sum.skMatchCoeffs == N)
                      << " q=" << fusionCalls.load() << " t=" << std::fixed << std::setprecision(2) << dt << "s\n" << std::flush;
        }
    }
    std::cout << "[SUMMARY: " << label << "] Success=" << skOk << "/" << nTrials
              << " (" << std::fixed << std::setprecision(1) << (100.0 * skOk / nTrials) << "%)"
              << " | Q/N=" << std::setprecision(2) << (sumQ / (nTrials * N))
              << " | mean_t=" << (sumT / nTrials) << "s | w=" << (sumW / nTrials)
              << " | cands=" << totCands << " scalarFPs=" << totSFP << " pkFA=" << totPkFA << "\n" << std::flush;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    std::string mode = (argc > 1) ? argv[1] : "e14";
    int nOv = (argc > 2) ? std::stoi(argv[2]) : -1;
    if (mode == "e14") {
        int nt = (nOv > 0) ? nOv : 20;
        // E14: Externally threaded per-party DP at P in {3, 4, 5}, sigma_party = 2^25
        for (uint32_t P : {3u, 4u, 5u}) {
            RunThreshCell(P, "INJECTED_FLOOD", 25.0, 13, 1, nt, "E14_Injected_25b_P" + std::to_string(P));
        }
    } else if (mode == "e13_mpsd") {
        int nt = (nOv > 0) ? nOv : 50;
        for (uint32_t P : {2u, 3u, 4u, 5u}) {
            RunThreshCell(P, "NATIVE_MPSD", 20.0, 13, 1, nt, "E13_NativeMPSD_P" + std::to_string(P));
        }
    } else if (mode == "e13_dp") {
        int nt = (nOv > 0) ? nOv : 50;
        for (double ls : {25.0, 35.0, 45.0}) {
            RunThreshCell(2, "NATIVE_FLOOD", ls, 13, 1, nt, "E13_NativeDP_P2_" + std::to_string((int)ls) + "b");
        }
    } else if (mode == "all_tab7") {
        int nt = (nOv > 0) ? nOv : 25;
        for (uint32_t P : {2u, 3u, 4u, 5u}) RunThreshCell(P, "NATIVE_MPSD", 20.0, 13, 1, nt, "T7_MPSD_P" + std::to_string(P));
        for (double ls : {25.0, 35.0, 45.0}) RunThreshCell(2, "INJECTED_FLOOD", ls, 13, 1, nt, "T7_DP_P2_" + std::to_string((int)ls) + "b");
        for (uint32_t P : {3u, 4u, 5u}) RunThreshCell(P, "INJECTED_FLOOD", 25.0, 13, 1, nt, "T7_DP_25b_P" + std::to_string(P));
    } else if (mode == "e13_inj") {
        int nt = (nOv > 0) ? nOv : 50;
        for (double ls : {25.0, 35.0, 45.0}) {
            RunThreshCell(2, "INJECTED_FLOOD", ls, 13, 1, nt, "E13_InjectedDP_P2_" + std::to_string((int)ls) + "b");
        }
    }
    return 0;
}
