#pragma once

#include "openfhe.h"
#include "math/dftransform.h"
#include "scheme/ckksrns/ckksrns-cryptoparameters.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace ckks_audit {

using namespace lbcrypto;

inline double normalCDF(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

inline std::pair<double, double> wilsonCI(size_t k, size_t n, double z = 1.95996398454) {
    if (n == 0) return {0.0, 1.0};
    double p = static_cast<double>(k) / static_cast<double>(n);
    double nd = static_cast<double>(n);
    double denom = 1.0 + (z * z) / nd;
    double center = (p + (z * z) / (2.0 * nd)) / denom;
    double half = (z / denom) * std::sqrt((p * (1.0 - p)) / nd + (z * z) / (4.0 * nd * nd));
    return {std::max(0.0, center - half), std::min(1.0, center + half)};
}

inline double chi2PValueApprox(double chi2, int dof) {
    if (dof <= 0) return 1.0;
    double k = static_cast<double>(dof);
    double z = (std::pow(chi2 / k, 1.0 / 3.0) - (1.0 - 2.0 / (9.0 * k))) /
               std::sqrt(2.0 / (9.0 * k));
    return std::max(0.0, std::min(1.0, 1.0 - normalCDF(z)));
}

inline std::vector<std::complex<double>> PolyToSlotEvals(const DCRTPoly& polyIn) {
    DCRTPoly p = polyIn.Clone();
    p.SetFormat(Format::COEFFICIENT);
    auto bigPoly = p.CRTInterpolate();
    const auto Q = bigPoly.GetModulus();
    const auto Qhalf = Q >> 1;
    const size_t N = bigPoly.GetLength();
    const size_t Nh = N / 2;

    std::vector<std::complex<double>> vals(Nh);
    for (size_t i = 0; i < Nh; ++i) {
        auto vRe = bigPoly[i];
        auto vIm = bigPoly[i + Nh];
        double re = (vRe > Qhalf) ? -static_cast<double>((Q - vRe).ConvertToDouble())
                                  : static_cast<double>(vRe.ConvertToDouble());
        double im = (vIm > Qhalf) ? -static_cast<double>((Q - vIm).ConvertToDouble())
                                  : static_cast<double>(vIm.ConvertToDouble());
        vals[i] = std::complex<double>(re, im);
    }
    DiscreteFourierTransform::FFTSpecial(vals, static_cast<uint32_t>(2 * N));
    return vals;
}

inline std::vector<int64_t> SlotEvalsToRoundedCoeffs(const std::vector<std::complex<double>>& slotEvals, size_t N) {
    const size_t Nh = N / 2;
    std::vector<std::complex<double>> tmp = slotEvals;
    DiscreteFourierTransform::FFTSpecialInv(tmp, static_cast<uint32_t>(2 * N));
    std::vector<int64_t> coeffs(N, 0);
    for (size_t i = 0; i < Nh; ++i) {
        coeffs[i] = static_cast<int64_t>(std::llround(tmp[i].real()));
        coeffs[i + Nh] = static_cast<int64_t>(std::llround(tmp[i].imag()));
    }
    return coeffs;
}

inline DCRTPoly Int64VecToDCRTPoly(const std::vector<int64_t>& coeffs,
                                    const std::shared_ptr<DCRTPoly::Params>& params) {
    DCRTPoly out(params, Format::COEFFICIENT, true);
    const size_t N = params->GetRingDimension();
    const size_t numTowers = params->GetParams().size();
    for (size_t t = 0; t < numTowers; ++t) {
        NativeInteger qi = params->GetParams()[t]->GetModulus();
        NativeVector vec(static_cast<uint32_t>(N), qi);
        for (size_t j = 0; j < N; ++j) {
            int64_t x = coeffs[j];
            if (x >= 0) {
                vec[j] = NativeInteger(static_cast<uint64_t>(x)).Mod(qi);
            } else {
                vec[j] = qi.ModSub(NativeInteger(static_cast<uint64_t>(-x)).Mod(qi), qi);
            }
        }
        NativePoly np(params->GetParams()[t]);
        np.SetValues(std::move(vec), Format::COEFFICIENT);
        out.SetElementAtIndex(t, std::move(np));
    }
    return out;
}

inline DCRTPoly ComputeTrueError(ConstCiphertext<DCRTPoly> ct, const PrivateKey<DCRTPoly>& sk) {
    const auto& cv = ct->GetElements();
    DCRTPoly s = sk->GetPrivateElement().Clone();
    const size_t sizeQl = cv[0].GetParams()->GetParams().size();
    const size_t sizeQs = s.GetParams()->GetParams().size();
    if (sizeQs > sizeQl) {
        s.DropLastElements(sizeQs - sizeQl);
    }
    s.SetFormat(Format::EVALUATION);
    DCRTPoly sPow = s.Clone();
    DCRTPoly acc = cv[0].Clone();
    acc.SetFormat(Format::EVALUATION);
    for (size_t i = 1; i < cv.size(); ++i) {
        DCRTPoly ci = cv[i].Clone();
        ci.SetFormat(Format::EVALUATION);
        acc += ci * sPow;
        if (i + 1 < cv.size()) {
            sPow *= s;
        }
    }
    acc.SetFormat(Format::COEFFICIENT);
    return acc;
}

// Exact replica of OpenFHE's CKKSPackedEncoding StdDev(vec, conjugate)
inline double ComputeOpenFHEStdDev(const std::vector<std::complex<double>>& vec) {
    uint32_t slots = vec.size();
    if (slots == 1) return vec[0].imag();
    uint32_t dslots = slots * 2;
    std::vector<std::complex<double>> conjugate(slots);
    for (uint32_t i = 1; i < slots; ++i) {
        conjugate[i] = {-vec[slots - i].imag(), -vec[slots - i].real()};
    }
    conjugate[0] = {vec[0].real(), -vec[0].imag()};

    std::vector<std::complex<double>> complexValues(slots / 2 + 1);
    for (size_t i = 0; i < slots / 2 + 1; ++i) {
        complexValues[i] = vec[i] - conjugate[i];
    }

    double mean = 0.0;
    for (size_t i = 1; i < slots / 2; ++i) {
        mean += 2.0 * (complexValues[i].real() + complexValues[i].imag());
    }
    mean += complexValues[0].imag() + 2.0 * complexValues[slots / 2].real();
    mean /= static_cast<double>(dslots) - 1.0;

    double variance = 0.0;
    for (size_t i = 1; i < slots / 2; ++i) {
        double dr = complexValues[i].real() - mean;
        double di = complexValues[i].imag() - mean;
        variance += 2.0 * (dr * dr + di * di);
    }
    double d0 = complexValues[0].imag() - mean;
    double dn = complexValues[slots / 2].real() - mean;
    variance += d0 * d0 + 2.0 * dn * dn;
    variance /= static_cast<double>(dslots) - 2.0;
    return 0.5 * std::sqrt(variance);
}

inline double ComputeSlotThreshFactor(size_t k, size_t N) {
    const size_t Nh = N / 2;
    std::vector<std::complex<double>> unit(Nh, {0.0, 0.0});
    unit[k] = {0.0, 1.0};
    DiscreteFourierTransform::FFTSpecialInv(unit, static_cast<uint32_t>(2 * N));
    return 1.0 / ComputeOpenFHEStdDev(unit);
}

inline Ciphertext<DCRTPoly> ScaleCiphertextInt64(ConstCiphertext<DCRTPoly>& ct, int64_t scalar) {
    auto res = ct->CloneEmpty();
    const auto& cv = ct->GetElements();
    std::vector<DCRTPoly> out(cv.size());
    for (size_t i = 0; i < cv.size(); ++i) {
        out[i] = cv[i].Times(scalar);
    }
    res->SetElements(std::move(out));
    res->SetNoiseScaleDeg(ct->GetNoiseScaleDeg());
    res->SetScalingFactor(ct->GetScalingFactor());
    res->SetLevel(ct->GetLevel());
    return res;
}

struct ScaleTracking {
    double rescaleToRaw = 1.0;
    double decodeToRaw = 1.0;
    double curValuesScale = 1.0;
};

inline ScaleTracking CalibrateScaleTracking(const CryptoContext<DCRTPoly>& cc,
                                            ConstCiphertext<DCRTPoly>& ct0,
                                            uint32_t scalingModSize,
                                            ScalingTechnique scalTech,
                                            bool doModReduce) {
    const auto cryptoParams =
        std::dynamic_pointer_cast<CryptoParametersCKKSRNS>(cc->GetCryptoParameters());
    const auto elemParams = cryptoParams->GetElementParams();
    const size_t numTowers = elemParams->GetParams().size();
    const uint32_t Nh = elemParams->GetRingDimension() / 2;
    const double qTop = elemParams->GetParams()[numTowers - 1]->GetModulus().ConvertToDouble();
    const double sf0 = ct0->GetScalingFactor();

    auto ptProbe = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 1.0));
    auto ctProbe = cc->EvalMult(ct0, ptProbe);
    double rescaleToRaw = 1.0;
    if (doModReduce) {
        cc->GetScheme()->ModReduceInternalInPlace(ctProbe, 1);
        rescaleToRaw = qTop / sf0;
    } else {
        rescaleToRaw = 1.0 / sf0;
    }

    double powP_decode = 0.0;
    if (scalTech == FLEXIBLEAUTO || scalTech == FLEXIBLEAUTOEXT) {
        powP_decode = 1.0 / ctProbe->GetScalingFactor();
    } else {
        if (ctProbe->GetElements()[0].GetNumOfElements() == 1) {
            powP_decode = std::pow(2.0, -static_cast<double>(scalingModSize));
        } else {
            powP_decode = std::pow(2.0, -static_cast<double>(scalingModSize) * ctProbe->GetNoiseScaleDeg());
        }
    }
    double decodeToRaw = rescaleToRaw / powP_decode;
    double curValuesScale = 1.0;
    if (scalTech != FIXEDMANUAL && !doModReduce) {
        curValuesScale = std::pow(2.0, static_cast<double>(scalingModSize)) * (rescaleToRaw / decodeToRaw);
    } else if (scalTech != FIXEDMANUAL && doModReduce) {
        curValuesScale = 1.0;
    }
    return {rescaleToRaw, decodeToRaw, curValuesScale};
}

struct RecoverySummary {
    size_t exactE0Coeffs = 0;
    int64_t maxE0Diff = 0;
    size_t borderlineFlipsUsed = 0;
    bool pkCheckPassed = false;
    double pkLogInf = 0.0;
    size_t skMatchCoeffs = 0;
    double maxRawCoeffResidual = 0.0;
    double empCoeffStd = 0.0;
    std::vector<int64_t> recoveredE0Coeffs;
};

struct Tower0Audit {
    bool rawExact = true;
    int wTrue = 0;
    int maxDiff = 0;
    bool allSignMatch = true;
    int maxRankInCands = 0;
    bool inPrimarySchedule = true;
    bool recoveredPrimary = false;
    bool recoveredFallback = false;
    bool exceededCap5 = false;
    int flipsAttemptedMaxW = 0;
    size_t candsTested = 0;
    size_t scalarFPs = 0;
    size_t pkFalseAccepts = 0;
};

inline Tower0Audit VerifyAndAuditTower0(
    ConstCiphertext<DCRTPoly>& ct0,
    const std::vector<std::complex<double>>& estE0Slots,
    const DCRTPoly& trueE0Poly,
    const PrivateKey<DCRTPoly>& trueSk,
    const PublicKey<DCRTPoly>& pk,
    RecoverySummary& outSummary,
    uint64_t smallBound = 1,
    bool enableW6Fallback = true) {

    Tower0Audit audit;
    const size_t N = trueSk->GetPrivateElement().GetRingDimension();
    const size_t Nh = N / 2;

    std::vector<std::complex<double>> tmp = estE0Slots;
    DiscreteFourierTransform::FFTSpecialInv(tmp, static_cast<uint32_t>(2 * N));

    std::vector<double> rawReal(N);
    std::vector<int64_t> estE0Coeffs(N);
    for (size_t i = 0; i < Nh; ++i) {
        rawReal[i] = tmp[i].real();
        rawReal[i + Nh] = tmp[i].imag();
        estE0Coeffs[i] = static_cast<int64_t>(std::llround(tmp[i].real()));
        estE0Coeffs[i + Nh] = static_cast<int64_t>(std::llround(tmp[i].imag()));
    }

    DCRTPoly trueE0 = trueE0Poly.Clone();
    trueE0.SetFormat(Format::COEFFICIENT);
    auto trueE0Big = trueE0.CRTInterpolate();
    auto qMod = trueE0Big.GetModulus();
    auto qModHalf = qMod >> 1;

    std::vector<int64_t> trueCoeffs(N);
    std::vector<size_t> errIndices;
    double sqSum = 0.0;
    for (size_t j = 0; j < N; ++j) {
        auto tv = trueE0Big[j];
        int64_t tSigned = (tv > qModHalf) ? -static_cast<int64_t>((qMod - tv).ConvertToDouble())
                                          : static_cast<int64_t>(tv.ConvertToDouble());
        trueCoeffs[j] = tSigned;
        double cr = std::abs(rawReal[j] - static_cast<double>(tSigned));
        outSummary.maxRawCoeffResidual = std::max(outSummary.maxRawCoeffResidual, cr);
        sqSum += cr * cr;

        int64_t diff = tSigned - estE0Coeffs[j];
        if (diff != 0) {
            errIndices.push_back(j);
            audit.wTrue++;
            if (std::abs(diff) > audit.maxDiff) audit.maxDiff = static_cast<int>(std::abs(diff));
        } else {
            outSummary.exactE0Coeffs++;
        }
    }
    outSummary.empCoeffStd = std::sqrt(sqSum / N);
    outSummary.maxE0Diff = audit.maxDiff;
    audit.rawExact = (audit.wTrue == 0);
    audit.exceededCap5 = (audit.wTrue > 5);

    struct AmbigCand { size_t idx; int64_t dir; double closeness; };
    std::vector<AmbigCand> cands;
    cands.reserve(N);
    std::vector<int64_t> fracDir(N);
    for (size_t j = 0; j < N; ++j) {
        double frac = rawReal[j] - static_cast<double>(estE0Coeffs[j]);
        int64_t d = (frac >= 0.0) ? 1 : -1;
        fracDir[j] = d;
        cands.push_back({j, d, std::abs(frac)});
    }
    std::sort(cands.begin(), cands.end(), [](const AmbigCand& a, const AmbigCand& b) {
        return a.closeness > b.closeness;
    });

    std::vector<int> rankOf(N);
    for (size_t r = 0; r < N; ++r) rankOf[cands[r].idx] = static_cast<int>(r);
    for (size_t j : errIndices) {
        if (rankOf[j] > audit.maxRankInCands) audit.maxRankInCands = rankOf[j];
        if (trueCoeffs[j] - estE0Coeffs[j] != fracDir[j]) audit.allSignMatch = false;
    }
    if (!audit.rawExact) {
        size_t reqT = (audit.wTrue <= 3) ? 80 : (audit.wTrue == 4) ? 50 : 32;
        audit.inPrimarySchedule = (audit.maxDiff == 1 && audit.allSignMatch && audit.wTrue <= 5 &&
                                   static_cast<size_t>(audit.maxRankInCands) < reqT);
    }

    const auto& cv = ct0->GetElements();
    DCRTPoly c0 = cv[0].Clone(), c1 = cv[1].Clone();
    c0.SetFormat(Format::EVALUATION);
    c1.SetFormat(Format::EVALUATION);
    if (!c1.InverseExists()) {
        throw std::runtime_error("c1 not invertible in R_Q");
    }
    DCRTPoly c1Inv = c1.MultiplicativeInverse();

    std::vector<int64_t> correctedE0 = estE0Coeffs;
    {
        auto paramsT0 = std::make_shared<ILDCRTParams<BigInteger>>(
            2 * N,
            std::vector<NativeInteger>{cv[0].GetParams()->GetParams()[0]->GetModulus()},
            std::vector<NativeInteger>{cv[0].GetParams()->GetParams()[0]->GetRootOfUnity()});
        NativeInteger q0 = paramsT0->GetParams()[0]->GetModulus();
        uint64_t q0u = q0.ConvertToInt<uint64_t>();
        auto toCoeffU64 = [&](DCRTPoly& poly) {
            poly.SetFormat(Format::COEFFICIENT);
            const auto& vals = poly.GetElementAtIndex(0).GetValues();
            std::vector<uint64_t> out(N);
            for (size_t j = 0; j < N; ++j) out[j] = vals[j].ConvertToInt<uint64_t>();
            return out;
        };

        DCRTPoly e0BaseT0(paramsT0, Format::COEFFICIENT, true);
        {
            NativeVector nv(static_cast<uint32_t>(N), q0);
            for (size_t j = 0; j < N; ++j) {
                int64_t x = estE0Coeffs[j];
                nv[j] = (x >= 0) ? NativeInteger(static_cast<uint64_t>(x)).Mod(q0)
                                 : q0.ModSub(NativeInteger(static_cast<uint64_t>(-x)).Mod(q0), q0);
            }
            NativePoly np(paramsT0->GetParams()[0]);
            np.SetValues(std::move(nv), Format::COEFFICIENT);
            e0BaseT0.SetElementAtIndex(0, std::move(np));
        }
        e0BaseT0.SetFormat(Format::EVALUATION);
        DCRTPoly c0T0(paramsT0, Format::EVALUATION, true), c1InvT0(paramsT0, Format::EVALUATION, true);
        c0T0.SetElementAtIndex(0, c0.GetElementAtIndex(0));
        c1InvT0.SetElementAtIndex(0, c1Inv.GetElementAtIndex(0));
        DCRTPoly sBaseT0 = (e0BaseT0 - c0T0) * c1InvT0;
        std::vector<uint64_t> sBaseVec = toCoeffU64(sBaseT0);

        auto isSmallPoly = [&](const std::vector<uint64_t>& sVec, uint64_t bound) {
            for (size_t j = 0; j < N; ++j) {
                if (sVec[j] > bound && sVec[j] < q0u - bound) return false;
            }
            return true;
        };

        if (isSmallPoly(sBaseVec, smallBound)) {
            audit.recoveredPrimary = true;
            audit.recoveredFallback = true;
        } else {
            const size_t maxKeep = 80;
            std::vector<std::vector<uint64_t>> deltaVecs(maxKeep);
            for (size_t m = 0; m < maxKeep; ++m) {
                DCRTPoly unitT0(paramsT0, Format::COEFFICIENT, true);
                NativeVector nv(static_cast<uint32_t>(N), q0);
                nv[cands[m].idx] = (cands[m].dir > 0) ? NativeInteger(1) : (q0 - NativeInteger(1));
                NativePoly np(paramsT0->GetParams()[0]);
                np.SetValues(std::move(nv), Format::COEFFICIENT);
                unitT0.SetElementAtIndex(0, std::move(np));
                unitT0.SetFormat(Format::EVALUATION);
                DCRTPoly ds = unitT0 * c1InvT0;
                deltaVecs[m] = toCoeffU64(ds);
            }

            std::vector<size_t> chosen;
            bool found = false;
            auto runWeight = [&](size_t w, size_t capT) {
                if (w > static_cast<size_t>(audit.flipsAttemptedMaxW))
                    audit.flipsAttemptedMaxW = static_cast<int>(w);
                auto dfs = [&](auto& self, size_t start, size_t targetW, size_t limitT, uint64_t acc0) -> void {
                    if (found) return;
                    if (chosen.size() == targetW) {
                        audit.candsTested++;
                        if (acc0 <= smallBound || acc0 >= q0u - smallBound) {
                            audit.scalarFPs++;
                            std::vector<uint64_t> sCand = sBaseVec;
                            for (size_t m : chosen) {
                                for (size_t j = 0; j < N; ++j) {
                                    uint64_t s = sCand[j] + deltaVecs[m][j];
                                    sCand[j] = (s >= q0u) ? (s - q0u) : s;
                                }
                            }
                            if (isSmallPoly(sCand, smallBound)) {
                                for (size_t m : chosen) correctedE0[cands[m].idx] += cands[m].dir;
                                outSummary.borderlineFlipsUsed = chosen.size();
                                found = true;
                                if (audit.scalarFPs > 0) audit.scalarFPs--; // true solution is not a FP
                            }
                        }
                        return;
                    }
                    size_t remNeed = targetW - chosen.size();
                    for (size_t m = start; m + remNeed <= limitT; ++m) {
                        uint64_t nextAcc = acc0 + deltaVecs[m][0];
                        if (nextAcc >= q0u) nextAcc -= q0u;
                        chosen.push_back(m);
                        self(self, m + 1, targetW, limitT, nextAcc);
                        chosen.pop_back();
                        if (found) return;
                    }
                };
                dfs(dfs, 0, w, capT, sBaseVec[0]);
            };

            for (size_t w = 1; w <= 5 && !found; ++w) {
                size_t capT = (w <= 3) ? 80 : (w == 4) ? 50 : 32;
                runWeight(w, capT);
            }
            if (found) {
                audit.recoveredPrimary = true;
                audit.recoveredFallback = true;
            } else if (enableW6Fallback) {
                runWeight(6, 26);
                if (found) audit.recoveredFallback = true;
            }
        }
    }

    outSummary.recoveredE0Coeffs = correctedE0;
    DCRTPoly e0EstPoly = Int64VecToDCRTPoly(correctedE0, cv[0].GetParams());
    e0EstPoly.SetFormat(Format::EVALUATION);
    DCRTPoly sRaw = (e0EstPoly - c0) * c1Inv;
    sRaw.SetFormat(Format::COEFFICIENT);
    auto sRawBig = sRaw.CRTInterpolate();
    auto sMod = sRawBig.GetModulus();
    auto sModHalf = sMod >> 1;

    std::vector<int64_t> recSkCoeffs(N);
    for (size_t j = 0; j < N; ++j) {
        auto v = sRawBig[j];
        recSkCoeffs[j] = (v > sModHalf) ? -static_cast<int64_t>((sMod - v).ConvertToDouble())
                                        : static_cast<int64_t>(v.ConvertToDouble());
    }

    DCRTPoly sFull = Int64VecToDCRTPoly(recSkCoeffs, pk->GetPublicElements()[0].GetParams());
    sFull.SetFormat(Format::EVALUATION);
    DCRTPoly pkErr = pk->GetPublicElements()[0] + pk->GetPublicElements()[1] * sFull;
    pkErr.SetFormat(Format::COEFFICIENT);
    auto pkErrBig = pkErr.CRTInterpolate();
    auto pkMod = pkErrBig.GetModulus();
    auto pkModHalf = pkMod >> 1;
    double pkMaxInf = 0.0;
    for (size_t j = 0; j < N; ++j) {
        auto v = pkErrBig[j];
        double dv = (v > pkModHalf) ? (pkMod - v).ConvertToDouble() : v.ConvertToDouble();
        if (dv > pkMaxInf) pkMaxInf = dv;
    }
    outSummary.pkLogInf = std::log2(std::max(1.0, pkMaxInf));
    outSummary.pkCheckPassed = (outSummary.pkLogInf < 20.0);

    DCRTPoly trueS = trueSk->GetPrivateElement().Clone();
    trueS.SetFormat(Format::COEFFICIENT);
    auto trueSBig = trueS.CRTInterpolate();
    auto tsMod = trueSBig.GetModulus();
    auto tsModHalf = tsMod >> 1;
    for (size_t j = 0; j < N; ++j) {
        auto v = trueSBig[j];
        int64_t ts = (v > tsModHalf) ? -static_cast<int64_t>((tsMod - v).ConvertToDouble())
                                     : static_cast<int64_t>(v.ConvertToDouble());
        if (ts == recSkCoeffs[j]) outSummary.skMatchCoeffs++;
    }
    if (outSummary.pkCheckPassed && outSummary.skMatchCoeffs < N) {
        audit.pkFalseAccepts++;
    }
    return audit;
}

}  // namespace ckks_audit
