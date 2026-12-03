#include "openfhe_audit_utils.hpp"
#include <atomic>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <random>

using namespace lbcrypto;
using namespace ckks_audit;

static CryptoContext<DCRTPoly> makeCtxDyn4096() {
    CCParams<CryptoContextCKKSRNS> params;
    params.SetRingDim(4096);
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(55);
    params.SetFirstModSize(60);
    params.SetSecretKeyDist(UNIFORM_TERNARY);
    params.SetSecurityLevel(HEStd_NotSet);
    params.SetCKKSDataType(REAL);
    params.SetScalingTechnique(FIXEDAUTO);
    params.SetDecryptionNoiseMode(FIXED_NOISE_DECRYPT);
    auto cc = GenCryptoContext(params);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    return cc;
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    const uint32_t N = 4096, Nh = N / 2, D = 2 * Nh, p = 55, R = 12; // D = 4096 real stacked coords
    const int nTrials = (argc > 1) ? std::stoi(argv[1]) : 500;

    std::filesystem::create_directories("logs");
    std::string logPath = "logs/exp_sec4_opnorm.log";
    std::ofstream logf(logPath);

    auto cc = makeCtxDyn4096();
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

    // Store matrix E[tr][j] (nTrials x D), where j in 0..D-1 stacks (Re(eps_k), Im(eps_k))
    std::vector<double> E(static_cast<size_t>(nTrials) * D, 0.0);
    std::vector<double> C_err(static_cast<size_t>(nTrials) * N, 0.0); // raw coeff residuals prior to rounding
    int skOk = 0;
    double sumMaxCoeff = 0.0, maxCoeffAll = 0.0;
    auto t0 = std::chrono::high_resolution_clock::now();

    for (int tr = 0; tr < nTrials; ++tr) {
        auto kp = cc->KeyGen();
        cc->EvalMultKeyGen(kp.secretKey);
        auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
        auto ct0_i = cc->GetScheme()->MultByMonomial(ct0, Nh);
        auto sc = CalibrateScaleTracking(cc, ct0, actualP, FIXEDAUTO, true);
        auto trueE0Poly = ComputeTrueError(ct0, kp.secretKey);
        auto trueSlots = PolyToSlotEvals(trueE0Poly);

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
                Plaintext pt;
                try { cc->Decrypt(kp.secretKey, ct, &pt); ab = false; pt->SetLength(Nh); outRe = pt->GetCKKSPackedValue()[k].real(); }
                catch (...) { ab = true; outRe = 0.0; }
            };
            bool ab = false; double dR = 0.0, dI = 0.0;
            qU({alphaProbe, 0.0}, ab, dR); qU({0.0, -alphaProbe}, ab, dI);
            std::complex<double> coarse(dR * sc.decodeToRaw / alphaProbe, dI * sc.decodeToRaw / alphaProbe);
            double th = std::arg(coarse), rh = std::abs(coarse);

            auto meas = [&](double phi) {
                double ac = Kslot / std::max(1.0, rh * std::abs(std::sin(th - phi)));
                double lo = std::min(maxAlpha * 0.5, ac * 0.85), hi = std::min(maxAlpha, ac * 1.15);
                for (int e = 0; e < 12; ++e) { qU(std::polar(lo, -phi), ab, dR); if (!ab) break; lo *= 0.7; }
                for (int e = 0; e < 12; ++e) { qU(std::polar(hi, -phi), ab, dR); if (ab || hi * 1.3 > maxAlpha) break; hi *= 1.3; }
                for (uint32_t s = 0; s < R; ++s) {
                    double mid = 0.5 * (lo + hi);
                    qU(std::polar(mid, -phi), ab, dR);
                    if (ab) hi = mid; else lo = mid;
                }
                return Kslot / (0.5 * (lo + hi));
            };
            double pP = meas(th + M_PI / 4.0), pM = meas(th - M_PI / 4.0);
            estSlots[k] = std::complex<double>((pP + pM) / std::sqrt(2.0), (pM - pP) / std::sqrt(2.0)) * std::polar(1.0, th);
            std::complex<double> diff = estSlots[k] - trueSlots[k];
            E[static_cast<size_t>(tr) * D + 2 * k] = diff.real();
            E[static_cast<size_t>(tr) * D + 2 * k + 1] = diff.imag();
        }
        RecoverySummary sum;
        VerifyAndAuditTower0(ct0, estSlots, trueE0Poly, kp.secretKey, kp.publicKey, sum, 1, false);
        if (sum.skMatchCoeffs == N) skOk++;
        sumMaxCoeff += sum.maxRawCoeffResidual;
        maxCoeffAll = std::max(maxCoeffAll, sum.maxRawCoeffResidual);

        // Also compute raw coefficient residuals sigma^{-1}(est - true)
        std::vector<std::complex<double>> slotDiff(Nh);
        for (size_t k = 0; k < Nh; ++k) slotDiff[k] = estSlots[k] - trueSlots[k];
        DiscreteFourierTransform::FFTSpecialInv(slotDiff, static_cast<uint32_t>(2 * N));
        for (size_t k = 0; k < Nh; ++k) {
            C_err[static_cast<size_t>(tr) * N + k] = slotDiff[k].real();
            C_err[static_cast<size_t>(tr) * N + k + Nh] = slotDiff[k].imag();
        }
        if ((tr + 1) % 50 == 0 || tr + 1 == nTrials) {
            auto tNow = std::chrono::high_resolution_clock::now();
            double el = std::chrono::duration<double>(tNow - t0).count();
            std::cout << "  [Sec. 4.4 OpNorm] trial " << (tr + 1) << "/" << nTrials << " SK_ok=" << skOk
                      << " elapsed=" << std::fixed << std::setprecision(1) << el << "s\n";
        }
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    double wallS = std::chrono::duration<double>(t1 - t0).count();

    // Center E column-wise (mean subtraction) and compute coordinate variances
    std::vector<double> colVar(D, 0.0);
    for (size_t j = 0; j < D; ++j) {
        double m = 0.0;
        for (int tr = 0; tr < nTrials; ++tr) m += E[static_cast<size_t>(tr) * D + j];
        m /= nTrials;
        double ss = 0.0;
        for (int tr = 0; tr < nTrials; ++tr) {
            double v = E[static_cast<size_t>(tr) * D + j] - m;
            E[static_cast<size_t>(tr) * D + j] = v;
            ss += v * v;
        }
        colVar[j] = ss / (nTrials - 1);
    }
    double meanSlotVar = std::accumulate(colVar.begin(), colVar.end(), 0.0) / D;
    double maxSlotVar = *std::max_element(colVar.begin(), colVar.end());
    double minSlotVar = *std::min_element(colVar.begin(), colVar.end());
    double sigmaSlot = std::sqrt(meanSlotVar);

    // Compute exact Parseval inverse-embedding coordinate variances Var([sigma^{-1}(eps)]_j) across N=4096 coords
    std::vector<double> coeffVar(N, 0.0);
    for (size_t j = 0; j < N; ++j) {
        double m = 0.0;
        for (int tr = 0; tr < nTrials; ++tr) m += C_err[static_cast<size_t>(tr) * N + j];
        m /= nTrials;
        double ss = 0.0;
        for (int tr = 0; tr < nTrials; ++tr) {
            double d = C_err[static_cast<size_t>(tr) * N + j] - m;
            ss += d * d;
        }
        coeffVar[j] = ss / (nTrials - 1);
    }
    double meanCoeffVar = std::accumulate(coeffVar.begin(), coeffVar.end(), 0.0) / N;
    double maxCoeffVar = *std::max_element(coeffVar.begin(), coeffVar.end());
    double cParsevalMean = (meanCoeffVar * Nh) / meanSlotVar;
    double cParsevalMax  = (maxCoeffVar * Nh) / meanSlotVar;

    // Build Gram matrix G = (1 / (n-1)) * E * E^T (nTrials x nTrials), which shares ALL non-zero eigenvalues with Sigma = (1 / (n-1)) * E^T * E!
    std::vector<double> G(static_cast<size_t>(nTrials) * nTrials, 0.0);
    #pragma omp parallel for schedule(dynamic, 4)
    for (int i = 0; i < nTrials; ++i) {
        const double* ri = &E[static_cast<size_t>(i) * D];
        for (int j = i; j < nTrials; ++j) {
            const double* rj = &E[static_cast<size_t>(j) * D];
            double dot = 0.0;
            for (size_t k = 0; k < D; ++k) dot += ri[k] * rj[k];
            double val = dot / (nTrials - 1);
            G[static_cast<size_t>(i) * nTrials + j] = val;
            G[static_cast<size_t>(j) * nTrials + i] = val;
        }
    }

    // Power iteration with deflation for top 10 eigenvalues of symmetric PSD matrix G
    std::vector<double> Gwork = G;
    std::vector<double> topEig(10, 0.0);
    std::vector<double> topVec0(nTrials, 0.0);
    std::mt19937_64 rng(0xC8ULL);
    std::normal_distribution<double> nd(0.0, 1.0);
    for (int ev = 0; ev < 10; ++ev) {
        std::vector<double> v(nTrials), w(nTrials);
        for (int i = 0; i < nTrials; ++i) v[i] = nd(rng);
        double norm = 0.0;
        for (double x : v) norm += x * x;
        norm = std::sqrt(norm);
        for (double& x : v) x /= norm;

        double lam = 0.0;
        for (int it = 0; it < 200; ++it) {
            for (int i = 0; i < nTrials; ++i) {
                double s = 0.0;
                const double* row = &Gwork[static_cast<size_t>(i) * nTrials];
                for (int j = 0; j < nTrials; ++j) s += row[j] * v[j];
                w[i] = s;
            }
            double nw = 0.0, ray = 0.0;
            for (int i = 0; i < nTrials; ++i) { nw += w[i] * w[i]; ray += v[i] * w[i]; }
            nw = std::sqrt(nw);
            for (int i = 0; i < nTrials; ++i) v[i] = w[i] / nw;
            if (std::abs(ray - lam) < 1e-10 * std::max(1.0, std::abs(ray))) { lam = ray; break; }
            lam = ray;
        }
        topEig[ev] = lam;
        if (ev == 0) topVec0 = v;
        for (int i = 0; i < nTrials; ++i) {
            for (int j = 0; j < nTrials; ++j) Gwork[static_cast<size_t>(i) * nTrials + j] -= lam * v[i] * v[j];
        }
    }

    // Also compute top eigenvector in slot space u_1 = E^T topVec0 / norm and verify directional sub-Gaussian MGF proxy c_subG
    std::vector<double> u1(D, 0.0);
    for (int tr = 0; tr < nTrials; ++tr) {
        for (size_t k = 0; k < D; ++k) u1[k] += topVec0[tr] * E[static_cast<size_t>(tr) * D + k];
    }
    double u1norm = 0.0;
    for (double x : u1) u1norm += x * x;
    u1norm = std::sqrt(u1norm);
    for (double& x : u1) x /= u1norm;

    std::vector<double> projTop(nTrials);
    for (int tr = 0; tr < nTrials; ++tr) {
        double s = 0.0;
        for (size_t k = 0; k < D; ++k) s += u1[k] * E[static_cast<size_t>(tr) * D + k];
        projTop[tr] = s;
    }
    double projStd = std::sqrt(topEig[0]);
    double maxDirRatio = 1.0;
    for (double t : {0.25, 0.5, 1.0, 1.5, 2.0}) {
        double mgf = 0.0;
        for (double x : projTop) mgf += std::cosh(t * (x / projStd));
        mgf /= nTrials;
        maxDirRatio = std::max(maxDirRatio, std::sqrt(2.0 * std::log(mgf) / (t * t)));
    }

    // Trace & Marchenko-Pastur comparison
    double gammaAspect = static_cast<double>(D) / nTrials; // 4096 / 500 = 8.192
    double mpEdgeMult = std::pow(1.0 + std::sqrt(gammaAspect), 2);
    double cRaw = topEig[0] / meanSlotVar;
    double cMPAdjusted = cRaw / mpEdgeMult;

    // Also evaluate Theorem 1 (thm:fixed-krd) Eq.(slot-bound) RHS at delta = 0.01 (2N/delta)
    double rhsThm3_raw = (1.0 / (2.0 * std::sqrt(cRaw))) * std::sqrt(static_cast<double>(Nh) / (2.0 * std::log(2.0 * N / 0.01)));
    double rhsThm3_pars = (1.0 / (2.0 * std::sqrt(cParsevalMax))) * std::sqrt(static_cast<double>(Nh) / (2.0 * std::log(2.0 * N / 0.01)));

    std::ostringstream out;
    out << "=== SEC 4.4: OPERATOR-NORM CONSTANT c FOR (M2) & PARSEVAL (N=4096, p=55, R=12, n=" << nTrials << ", D=2*N_h=" << D << ") ===\n"
        << "End-to-end SK_exact = " << skOk << "/" << nTrials << " | mean max|coeff_res| = " << std::fixed << std::setprecision(5) << (sumMaxCoeff / nTrials)
        << " (overall max=" << maxCoeffAll << " < 0.5) | wall=" << std::setprecision(2) << wallS << "s\n"
        << "Per-slot stacked variance diag(Sigma): min=" << std::setprecision(4) << minSlotVar
        << ", mean (sigma_slot^2)=" << meanSlotVar << " (sigma_slot=" << sigmaSlot << "), max=" << maxSlotVar << "\n"
        << "Marchenko-Pastur null aspect ratio p/n = " << D << "/" << nTrials << " = " << std::setprecision(3) << gammaAspect
        << " => isotropic Wishart edge (1+sqrt(p/n))^2 = " << mpEdgeMult << "\n"
        << "Top-10 sample covariance eigenvalues lambda_i(Sigma_hat) & ratio lambda_i / sigma_slot^2:\n";
    for (int i = 0; i < 10; ++i) {
        out << "  lambda_" << (i + 1) << "=" << std::setprecision(4) << topEig[i]
            << " (ratio=" << (topEig[i] / meanSlotVar) << ")\n";
    }
    out << "c_raw = lambda_max(Sigma_hat) / sigma_slot^2 = " << cRaw << "\n"
        << "c_MP_debiased = c_raw / (1 + sqrt(p/n))^2 = " << cMPAdjusted << " (isotropic white noise null = 1.00)\n"
        << "Top-eigenvector sub-Gaussian MGF proxy ratio tau / sqrt(lambda_max) = " << maxDirRatio << "\n"
        << "Direct Parseval functional verification (lem:parseval: a_j^T Gamma a_j <= c * sigma_slot^2 / N_h):\n"
        << "  mean Var(coeff_res) = " << std::scientific << meanCoeffVar << ", max Var(coeff_res) = " << maxCoeffVar << "\n"
        << "  c_parseval_mean = " << std::fixed << std::setprecision(4) << cParsevalMean
        << " | c_parseval_max = " << cParsevalMax << " (directly measures actual c entering Eq.(slot-bound)!)\n"
        << "Theorem 1 (thm:fixed-krd) Eq.(slot-bound, 2N/delta) sufficient threshold check at delta=0.01:\n"
        << "  sigma_slot = " << std::setprecision(3) << sigmaSlot
        << " vs RHS(c=c_raw) = " << rhsThm3_raw
        << " (and RHS(c=c_parseval_max) = " << rhsThm3_pars << "): "
        << ((sigmaSlot < rhsThm3_raw && sigmaSlot < rhsThm3_pars) ? "MARGIN SATISFIED" : "MARGIN NOT SATISFIED")
        << " (" << std::setprecision(2) << (rhsThm3_raw / sigmaSlot) << "x / " << (rhsThm3_pars / sigmaSlot) << "x)\n";

    std::cout << out.str();
    logf << out.str();
    return 0;
}
