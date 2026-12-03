#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <numeric>

using namespace lbcrypto;
using namespace ckks_audit;

static void RunE7_Dynamic(uint32_t N, uint32_t p, int R, ScalingTechnique st, SecurityLevel sec, int nTrials) {
    const uint32_t Nh = N / 2;
    CCParams<CryptoContextCKKSRNS> params;
    params.SetRingDim(N);
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(p);
    params.SetFirstModSize(60);
    params.SetSecretKeyDist(UNIFORM_TERNARY);
    params.SetSecurityLevel(sec);
    params.SetCKKSDataType(REAL);
    params.SetScalingTechnique(st);
    params.SetDecryptionNoiseMode(FIXED_NOISE_DECRYPT);
    auto cc = GenCryptoContext(params);
    cc->Enable(PKE); cc->Enable(KEYSWITCH); cc->Enable(LEVELEDSHE);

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

    std::vector<double> maxResiduals(nTrials), empStds(nTrials), slotRms(nTrials), slotMax(nTrials), times(nTrials);
    std::vector<size_t> queries(nTrials);
    int skOk = 0;

    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, st, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

        auto t0 = std::chrono::high_resolution_clock::now();
        std::atomic<size_t> qCnt{0};
        std::vector<std::complex<double>> estSlots(Nh);
        double maxSE = 0.0, sumSqSE = 0.0;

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
                double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                for (int e = 0; e < 12; ++e) { qU(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                for (int e = 0; e < 12; ++e) { qU(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                for (int s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qU(std::polar(mid, -phi), ab, dR);
                    if (ab) hi = mid; else lo = mid;
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
            double e = std::abs(estSlots[k] - trueSlots[k]);
            #pragma omp critical
            {
                if (e > maxSE) maxSE = e;
                sumSqSE += e * e;
            }
        }
        RecoverySummary sum;
        VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        auto t1 = std::chrono::high_resolution_clock::now();

        maxResiduals[tr] = sum.maxRawCoeffResidual;
        empStds[tr] = sum.empCoeffStd;
        slotRms[tr] = std::sqrt(sumSqSE / Nh);
        slotMax[tr] = maxSE;
        times[tr] = std::chrono::duration<double>(t1 - t0).count();
        queries[tr] = qCnt.load();
        if (sum.skMatchCoeffs == N) skOk++;
    }

    std::vector<double> sortedMax = maxResiduals;
    std::sort(sortedMax.begin(), sortedMax.end());
    double meanMax = std::accumulate(maxResiduals.begin(), maxResiduals.end(), 0.0) / nTrials;
    double meanStd = std::accumulate(empStds.begin(), empStds.end(), 0.0) / nTrials;
    double meanSlotRms = std::accumulate(slotRms.begin(), slotRms.end(), 0.0) / nTrials;
    double meanSlotMax = std::accumulate(slotMax.begin(), slotMax.end(), 0.0) / nTrials;
    double meanQ = std::accumulate(queries.begin(), queries.end(), 0.0) / nTrials;
    double meanT = std::accumulate(times.begin(), times.end(), 0.0) / nTrials;

    // Lemma 3 sub-Gaussian max tail: E[max_j |X_j|] ~ empCoeffStd * sqrt(2 * ln(2N))
    double predMax = meanStd * std::sqrt(2.0 * std::log(2.0 * N));

    // 10-bin histogram on [0, 0.50] for Figure 4
    int bins[10] = {0};
    int above05 = 0;
    for (double m : maxResiduals) {
        if (m >= 0.5) above05++;
        int b = std::min(9, std::max(0, static_cast<int>(m / 0.05)));
        bins[b]++;
    }

    std::cout << "\n[E7: (N=" << N << ", p=" << actualP << ", R=" << R << ", trials=" << nTrials << ")]\n"
              << "  SK_exact=" << skOk << "/" << nTrials
              << " | queries=" << std::fixed << std::setprecision(1) << meanQ << " (" << std::setprecision(2) << (meanQ / N) << "*N)"
              << " | time=" << meanT << " s\n"
              << "  SlotErr (RMS/Max mean)=" << std::setprecision(3) << meanSlotRms << " / " << meanSlotMax << "\n"
              << "  CoeffResidual emp_std=" << std::setprecision(5) << meanStd
              << " | max_j residual: mean=" << meanMax << ", min=" << sortedMax.front()
              << ", p95=" << sortedMax[static_cast<size_t>(0.95 * (nTrials - 1))] << ", max=" << sortedMax.back()
              << " (>=0.5: " << above05 << "/" << nTrials << ")\n"
              << "  Lemma 3 sub-Gaussian max prediction (emp_std * sqrt(2 ln 2N)) = " << predMax << "\n"
              << "  Histogram [0.00-0.50 step 0.05]:";
    for (int b = 0; b < 10; ++b) std::cout << " [" << (b * 0.05) << "):" << bins[b];
    std::cout << "\n";
}

int main(int argc, char** argv) {
    int nt = (argc > 1) ? std::stoi(argv[1]) : 50;
    std::cout << "==================== E7: DYNAMIC ALGORITHM 1 COEFF MAX-ERROR HISTOGRAM (" << nt << " TRIALS EACH) ====================\n";
    RunE7_Dynamic(4096, 55, 12, FIXEDMANUAL, HEStd_NotSet, nt);
    RunE7_Dynamic(8192, 59, 10, FLEXIBLEAUTO, HEStd_128_classic, nt);
    return 0;
}
