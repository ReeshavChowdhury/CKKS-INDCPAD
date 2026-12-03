#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <numeric>

using namespace lbcrypto;
using namespace ckks_audit;

struct Alg2TrialLog {
    bool skExact = false;
    bool pkPass = false;
    double pkLogInf = 0.0;
    size_t skMatch = 0;
    size_t queries = 0;
    size_t qAxis = 0, qBr = 0, qBin = 0, qSign = 0;
    size_t axisStrictErr = 0, axisLem4Vio = 0, signErr = 0;
    size_t wrongRefDecisions = 0;
    int wTrue = 0, wUsed = 0, flipsMaxW = 0;
    bool exceededCap5 = false;
    size_t cands = 0, scalarFPs = 0, pkFA = 0;
    double timeSec = 0.0;
    std::vector<size_t> stepWrong, stepTotal;
};

static void RunAlg2Sweep(double fBits, int R, int votes, int rVoteZeroIdx, int signVotes,
                         int nTrials, bool printAllRows, const std::string& label) {
    const uint32_t N = 8192, Nh = N / 2, p = 59;
    CCParams<CryptoContextCKKSRNS> params;
    params.SetRingDim(N);
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(p);
    params.SetFirstModSize(60);
    params.SetSecretKeyDist(UNIFORM_TERNARY);
    params.SetSecurityLevel(HEStd_128_classic);
    params.SetCKKSDataType(REAL);
    params.SetScalingTechnique(FIXEDAUTO);
    params.SetDecryptionNoiseMode(NOISE_FLOODING_DECRYPT);
    params.SetExecutionMode(EXEC_EVALUATION);
    params.SetNoiseEstimate(fBits - (15.0 + std::log2(std::sqrt(12.0))));

    auto cc = GenCryptoContext(params);
    cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);

    const auto cp = std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const uint32_t actualP = cp->GetEncodingParams()->GetPlaintextModulus();
    const double dpFloodStd = std::pow(2.0, fBits);
    const double rawThresh = std::pow(2.0, static_cast<double>(actualP) - 5.0);
    const double effThresh = std::sqrt(rawThresh * rawThresh - 0.5 * dpFloodStd * dpFloodStd);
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

    std::cout << "\n==================== [" << label << "] N=" << N << " flood=2^" << static_cast<int>(fBits)
              << " R=" << R << " votes=" << votes << " rVote0Idx=" << rVoteZeroIdx
              << " signVotes=" << signVotes << " trials=" << nTrials << " ====================\n" << std::flush;

    std::vector<Alg2TrialLog> logs(nTrials);
    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, FIXEDAUTO, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> qAxis{0}, qBr{0}, qBin{0}, qSign{0};
        std::atomic<size_t> axStrictErr{0}, axLem4Vio{0}, sgErr{0}, wrongRef{0};
        std::vector<std::atomic<size_t>> stWrong(R), stTot(R);
        for (int r = 0; r < R; ++r) { stWrong[r] = 0; stTot[r] = 0; }

        std::vector<std::complex<double>> estSlots(Nh);

        #pragma omp parallel for schedule(dynamic, 16)
        for (size_t k = 0; k < Nh; ++k) {
            auto ctR = cc->EvalMult(ct0, ptUnits[k]);
            auto ctI = cc->EvalMult(ct0_i, ptUnits[k]);
            double Kslot = (effThresh / sc.curValuesScale) * slotFactors[k] * sc.rescaleToRaw;

            auto qAbort = [&](std::complex<double> mult, int nV, std::atomic<size_t>& ctr) -> bool {
                int64_t a = std::llround(mult.real()), b = std::llround(mult.imag());
                if (a == 0 && b == 0) a = 1;
                Ciphertext<DCRTPoly> ct = (a && b) ? cc->EvalAdd(ScaleCiphertextInt64(ctR, a), ScaleCiphertextInt64(ctI, b))
                                                   : (a ? ScaleCiphertextInt64(ctR, a) : ScaleCiphertextInt64(ctI, b));
                cc->GetScheme()->ModReduceInternalInPlace(ct, 1);
                int abC = 0;
                for (int v = 0; v < nV; ++v) {
                    Plaintext pt;
                    ctr++;
                    try { cc->Decrypt(kp.secretKey, ct, &pt); }
                    catch (...) { abC++; }
                }
                return (abC > nV / 2);
            };

            // Stage 1: Axis selection
            double aP = std::max(16.0, Kslot / (512.0 * typicalE0));
            bool h0 = false, h1 = false;
            double aHit = aP;
            for (int step = 0; step < 30; ++step) {
                h0 = qAbort(std::polar(aP, 0.0), 1, qAxis);
                if (h0) { aHit = aP; h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1, qAxis); break; }
                h1 = qAbort(std::polar(aP, -M_PI / 2.0), 1, qAxis);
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
                    bool x0 = qAbort(std::polar(aTb, 0.0), 1, qAxis);
                    bool x1 = qAbort(std::polar(aTb, -M_PI / 2.0), 1, qAxis);
                    if (x0 && !x1) { phiDom = 0.0; aHit = aTb; break; }
                    if (x1 && !x0) { phiDom = M_PI / 2.0; aHit = aTb; break; }
                    if (!x0 && !x1) { aHit = aTb / 0.72; break; }
                    aTb *= 0.72;
                }
            }
            double absX = std::abs(trueSlots[k].real()), absY = std::abs(trueSlots[k].imag());
            bool trueDomIsZero = (absY >= absX);
            if ((phiDom < 0.1) != trueDomIsZero) axStrictErr++;
            double trueCdomAbs = (phiDom < 0.1) ? absY : absX;
            double trueCsubAbs = (phiDom < 0.1) ? absX : absY;
            if (trueCsubAbs > 1.4 * trueCdomAbs) axLem4Vio++;

            // Stage 2: Bracketing + Triangulation binary search
            auto measP = [&](double phi, double loI, double hiI) -> double {
                double lo = std::max(1.0, loI), hi = std::min(maxAlpha, hiI);
                for (int e = 0; e < 8; ++e) {
                    if (!qAbort(std::polar(lo, -phi), 1, qBr)) break;
                    lo *= 0.65;
                }
                for (int e = 0; e < 8; ++e) {
                    if (qAbort(std::polar(hi, -phi), 1, qBr) || hi * 1.35 > maxAlpha) break;
                    hi *= 1.35;
                }
                // True projection magnitude along phi: |Im(e^{-i phi} * trueSlots[k])|
                double projTrue = std::abs((std::polar(1.0, -phi) * trueSlots[k]).imag());
                double alphaTrue = Kslot / std::max(1e-6, projTrue);
                for (int s = 0; s < R; ++s) {
                    double mid = std::sqrt(lo * hi);
                    int nV = (s >= rVoteZeroIdx) ? votes : 1;
                    bool dec = qAbort(std::polar(mid, -phi), nV, qBin);
                    bool expDec = (mid >= alphaTrue);
                    stTot[s]++;
                    if (dec != expDec) {
                        stWrong[s]++;
                        wrongRef++;
                    }
                    if (dec) hi = mid; else lo = mid;
                }
                return Kslot / std::sqrt(lo * hi);
            };
            double mP = measP(phiDom + M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
            double mM = measP(phiDom - M_PI / 6.0, 0.55 * aHit, 3.20 * aHit);
            double domMag = (mP + mM) / std::sqrt(3.0);
            double subSig = (phiDom < 0.1) ? (mM - mP) : (mP - mM);

            // Stage 3: Sign resolution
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
                Plaintext pt; qSign++;
                try { cc->Decrypt(kp.secretKey, ctS, &pt); } catch (...) { sAb++; }
            }
            bool signPos = (sAb > signVotes / 2);
            double trueCdomVal = (phiDom > 0.1) ? trueSlots[k].real() : trueSlots[k].imag();
            if (signPos != (trueCdomVal >= 0.0)) sgErr++;

            double sg = signPos ? 1.0 : -1.0;
            estSlots[k] = (phiDom > 0.1) ? std::complex<double>(sg * domMag, sg * subSig)
                                         : std::complex<double>(sg * subSig, sg * domMag);
        }

        RecoverySummary sum;
        Tower0Audit au = VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        auto t1 = std::chrono::high_resolution_clock::now();

        Alg2TrialLog L;
        L.skExact = (sum.skMatchCoeffs == N);
        L.pkPass = sum.pkCheckPassed;
        L.pkLogInf = sum.pkLogInf;
        L.skMatch = sum.skMatchCoeffs;
        L.qAxis = qAxis.load(); L.qBr = qBr.load(); L.qBin = qBin.load(); L.qSign = qSign.load();
        L.queries = L.qAxis + L.qBr + L.qBin + L.qSign;
        L.axisStrictErr = axStrictErr.load();
        L.axisLem4Vio = axLem4Vio.load();
        L.signErr = sgErr.load();
        L.wrongRefDecisions = wrongRef.load();
        L.wTrue = au.wTrue;
        L.wUsed = static_cast<int>(sum.borderlineFlipsUsed);
        L.flipsMaxW = au.flipsAttemptedMaxW;
        L.exceededCap5 = au.exceededCap5;
        L.cands = au.candsTested;
        L.scalarFPs = au.scalarFPs;
        L.pkFA = au.pkFalseAccepts;
        L.timeSec = std::chrono::duration<double>(t1 - t0).count();
        L.stepWrong.resize(R); L.stepTotal.resize(R);
        for (int r = 0; r < R; ++r) { L.stepWrong[r] = stWrong[r].load(); L.stepTotal[r] = stTot[r].load(); }
        logs[tr] = L;

        if (printAllRows) {
            std::cout << "  tr=" << std::setw(2) << (tr + 1)
                      << " | wrongRef=" << std::setw(5) << L.wrongRefDecisions
                      << " | wTrue=" << std::setw(2) << L.wTrue
                      << " | wUsed=" << std::setw(2) << L.wUsed
                      << " | maxW_att=" << L.flipsMaxW
                      << " | cap5Ex=" << L.exceededCap5
                      << " | pkLogInf=" << std::fixed << std::setprecision(2) << L.pkLogInf
                      << " | pkPass=" << L.pkPass
                      << " | SK=" << L.skMatch << "/" << N
                      << " | t=" << L.timeSec << "s\n" << std::flush;
        } else if ((tr + 1) % 10 == 0 || tr + 1 == nTrials) {
            std::cout << "  [" << (tr + 1) << "/" << nTrials << "] last_ok=" << L.skExact
                      << " wTrue=" << L.wTrue << " q=" << L.queries
                      << " p_axis(lem4)=" << std::scientific << std::setprecision(2)
                      << (static_cast<double>(L.axisLem4Vio) / Nh)
                      << " p_sign=" << (static_cast<double>(L.signErr) / Nh)
                      << " t=" << std::fixed << std::setprecision(2) << L.timeSec << "s\n" << std::flush;
        }
    }

    int skOk = 0, cap5Cnt = 0;
    size_t totAxSt = 0, totAxL4 = 0, totSg = 0, totCands = 0, totSFP = 0, totPkFA = 0;
    double sumQ = 0, sumQa = 0, sumQb = 0, sumQbin = 0, sumQs = 0, sumT = 0, sumW = 0, sumWt = 0;
    std::vector<size_t> aggStepW(R, 0), aggStepT(R, 0);
    for (const auto& L : logs) {
        if (L.skExact) skOk++;
        if (L.exceededCap5) cap5Cnt++;
        totAxSt += L.axisStrictErr; totAxL4 += L.axisLem4Vio; totSg += L.signErr;
        totCands += L.cands; totSFP += L.scalarFPs; totPkFA += L.pkFA;
        sumQ += L.queries; sumQa += L.qAxis; sumQb += L.qBr; sumQbin += L.qBin; sumQs += L.qSign;
        sumT += L.timeSec; sumW += L.wUsed; sumWt += L.wTrue;
        for (int r = 0; r < R; ++r) { aggStepW[r] += L.stepWrong[r]; aggStepT[r] += L.stepTotal[r]; }
    }
    double denomSlots = static_cast<double>(nTrials) * Nh;
    std::cout << "\n[SUMMARY: " << label << "]\n"
              << "  Success = " << skOk << "/" << nTrials << " (" << std::fixed << std::setprecision(1) << (100.0 * skOk / nTrials) << "%)"
              << " | exceeded_cap5 = " << cap5Cnt << "/" << nTrials << "\n"
              << "  Queries total/N = " << std::setprecision(2) << (sumQ / (nTrials * N))
              << " | per-slot breakdown: c_axis=" << (sumQa / denomSlots)
              << " + c_br=" << (sumQb / denomSlots)
              << " + B=" << (sumQbin / denomSlots)
              << " + c_sign=" << (sumQs / denomSlots)
              << " = " << (sumQ / denomSlots) << "/slot\n"
              << "  Mean wall = " << (sumT / nTrials) << " s | wUsed=" << (sumW / nTrials) << " wTrue=" << (sumWt / nTrials) << "\n"
              << "  [E2] p_axis(strict)=" << std::scientific << std::setprecision(4) << (totAxSt / denomSlots)
              << " | p_axis(Lem4 >1.4)=" << (totAxL4 / denomSlots)
              << " | p_sign=" << (totSg / denomSlots) << "\n"
              << "  [E19] Tower-0 cands=" << totCands << ", scalarFPs=" << totSFP << ", pkFalseAccepts=" << totPkFA << "\n"
              << "  [E6 Conditional In-Alg p_r]:";
    for (int r = 0; r < R; ++r) {
        std::cout << " r" << (r + 1) << "=" << std::fixed << std::setprecision(5)
                  << (static_cast<double>(aggStepW[r]) / std::max<size_t>(1, aggStepT[r]));
    }
    std::cout << "\n" << std::flush;
}

int main(int argc, char** argv) {
    std::string mode = (argc > 1) ? argv[1] : "all";
    int nTrials = (argc > 2) ? std::stoi(argv[2]) : 50;
    if (mode == "44") RunAlg2Sweep(44.0, 13, 1, 7, 1, nTrials, false, "FLOOD_44b_R13_v1");
    else if (mode == "46") RunAlg2Sweep(46.0, 13, 1, 7, 1, nTrials, false, "FLOOD_46b_R13_v1");
    else if (mode == "48") RunAlg2Sweep(48.0, 13, 1, 7, 1, nTrials, false, "FLOOD_48b_R13_v1");
    else if (mode == "48_r10") RunAlg2Sweep(48.0, 10, 1, 7, 1, nTrials, false, "FLOOD_48b_R10_v1");
    else if (mode == "50") RunAlg2Sweep(50.0, 13, 5, 7, 5, nTrials, true, "FLOOD_50b_R13_v5_sv5");
    else if (mode == "50_r12_sv1") RunAlg2Sweep(50.0, 12, 5, 6, 1, nTrials, true, "FLOOD_50b_R12_v5_sv1");
    else if (mode == "all") {
        RunAlg2Sweep(44.0, 13, 1, 7, 1, nTrials, false, "FLOOD_44b_R13_v1");
        RunAlg2Sweep(46.0, 13, 1, 7, 1, nTrials, false, "FLOOD_46b_R13_v1");
        RunAlg2Sweep(48.0, 13, 1, 7, 1, nTrials, false, "FLOOD_48b_R13_v1");
        RunAlg2Sweep(50.0, 13, 5, 7, 5, nTrials, true, "FLOOD_50b_R13_v5_sv5");
    }
    return 0;
}
