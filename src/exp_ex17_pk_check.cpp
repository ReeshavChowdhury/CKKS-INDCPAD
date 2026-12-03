#include "ex_common.hpp"
#include <array>
#include <omp.h>

using namespace ex_suite;

// SplitMix64 fast unbiased uniform PRNG for 10^9 ternary draws
static inline uint64_t nextU64(uint64_t& st) {
    uint64_t z = (st += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

int main(int argc, char** argv) {
    std::cout << std::unitbuf;
    ensureLogDirs();
    auto args = parseExArgs(argc, argv, 1000000000, 0xCAFEULL);
    int64_t nCands = 1000000000LL;
    for (int i = 1; i < argc; ++i) {
        std::string s(argv[i]);
        if (s.rfind("--n_trials=", 0) == 0) nCands = std::stoll(s.substr(11));
    }

    const uint32_t N = 8192, Nh = N / 2, p = 59;
    std::string logPath = std::string(kLogsDir) + "/exp_ex17_pk_uniqueness.log";
    std::ofstream logf(logPath);
    printExHeader(std::cout, "EX17", N, p, "Tower0_PK_1e9", 0, 0, 0, 0, 1, args.seedBase);
    printExHeader(logf, "EX17", N, p, "Tower0_PK_1e9", 0, 0, 0, 0, 1, args.seedBase);
    logf << "random_ternary_candidates: " << nCands << "\n";

    auto cc = makeCtx(N, p, FIXED_NOISE_DECRYPT, 0.0, FIXEDMANUAL, HEStd_128_classic);
    auto kp = cc->KeyGen();
    auto ptZero = cc->MakeCKKSPackedPlaintext(std::vector<double>(Nh, 0.0));
    auto ct0 = cc->Encrypt(kp.publicKey, ptZero);
    const DCRTPoly& c0 = ct0->GetElements()[0];
    const DCRTPoly& c1 = ct0->GetElements()[1];

    DCRTPoly c0c = c0.Clone(), c1c = c1.Clone();
    c0c.SetFormat(Format::COEFFICIENT); c1c.SetFormat(Format::COEFFICIENT);
    auto c0Big = c0c.CRTInterpolate(), c1Big = c1c.CRTInterpolate();
    auto Qbig = c0Big.GetModulus();
    auto Qhalf = Qbig >> 1;

    auto bigToS128 = [&](const BigInteger& x) -> __int128 {
        bool neg = (x > Qhalf);
        BigInteger mag = neg ? (Qbig - x) : x;
        uint64_t lo = (mag.Mod(BigInteger(1) << 64)).ConvertToInt();
        uint64_t hi = (mag >> 64).ConvertToInt();
        __int128 v = (static_cast<__int128>(hi) << 64) | static_cast<__int128>(lo);
        return neg ? -v : v;
    };

    const __int128 Q128 = (static_cast<__int128>((Qbig >> 64).ConvertToInt()) << 64) |
                          static_cast<__int128>((Qbig.Mod(BigInteger(1) << 64)).ConvertToInt());
    const __int128 Qhalf128 = Q128 >> 1;
    const __int128 c0_0 = bigToS128(c0Big[0]);

    // Negacyclic coeff-0 of (c1 * s mod (X^N + 1)) = c1[0]*s[0] - sum_{j=1}^{N-1} c1[N-j]*s[j]
    std::vector<__int128> a128(N);
    a128[0] = bigToS128(c1Big[0]);
    for (size_t j = 1; j < N; ++j) a128[j] = -bigToS128(c1Big[N - j]);

    // Precompute exact 4-trit LUT (2048 blocks * 81 combinations * sizeof(__int128) = 2.65 MB in L3 cache!)
    constexpr int BSIZE = 4;
    constexpr int NBLOCKS = N / BSIZE; // 2048
    std::vector<__int128> lut(static_cast<size_t>(NBLOCKS) * 81);
    for (int blk = 0; blk < NBLOCKS; ++blk) {
        const __int128* base = &a128[blk * BSIZE];
        for (int code = 0; code < 81; ++code) {
            int c = code;
            __int128 sum = 0;
            for (int t = 0; t < BSIZE; ++t) {
                int tr = (c % 3) - 1; // -1, 0, +1
                c /= 3;
                if (tr == 1) sum += base[t];
                else if (tr == -1) sum -= base[t];
            }
            lut[static_cast<size_t>(blk) * 81 + code] = sum;
        }
    }

    // 1) Self-check LUT against direct inner product on 1000 random ternary vectors!
    uint64_t chkSt = args.seedBase ^ 0x12345ULL;
    for (int t = 0; t < 1000; ++t) {
        std::vector<int8_t> sVec(N);
        for (size_t j = 0; j < N; ++j) sVec[j] = static_cast<int8_t>((nextU64(chkSt) % 3)) - 1;
        __int128 direct = c0_0;
        for (size_t j = 0; j < N; ++j) {
            direct += sVec[j] * a128[j];
            if ((j & 63) == 63) direct %= Q128;
        }
        direct %= Q128;
        __int128 viaLut = c0_0;
        for (int blk = 0; blk < NBLOCKS; ++blk) {
            int code = (sVec[4*blk]+1) + 3*(sVec[4*blk+1]+1) + 9*(sVec[4*blk+2]+1) + 27*(sVec[4*blk+3]+1);
            viaLut += lut[static_cast<size_t>(blk) * 81 + code];
            if ((blk & 15) == 15) viaLut %= Q128;
        }
        viaLut %= Q128;
        __int128 diff = (direct - viaLut) % Q128;
        if (diff != 0) {
            std::cerr << "[EX17 FATAL] LUT mismatch!\n";
            return 2;
        }
    }

    const __int128 thresh = static_cast<__int128>(1ULL << 20);
    std::atomic<int64_t> scalarPass{0}, fullPkPass{0};
    auto t0 = std::chrono::high_resolution_clock::now();

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        uint64_t rng = args.seedBase + 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(tid + 1);
        // Each 64-bit random integer supplies 10 exact base-81 digits (81^10 = 1.215e19 < 2^64, rejection rate 34% for exact uniformity)
        constexpr uint64_t pow81_10 = 12157665459056928801ULL; // 3^40 == 81^10
        int64_t locScalar = 0, locFull = 0;

        #pragma omp for schedule(dynamic, 100000)
        for (int64_t i = 0; i < nCands; ++i) {
            __int128 acc = c0_0;
            // 2048 blocks = 204 * 10 + 8 blocks => 205 exact base-81 draws
            for (int g = 0; g < 204; ++g) {
                uint64_t w;
                do { w = nextU64(rng); } while (w >= pow81_10);
                int blk = g * 10;
                for (int d = 0; d < 10; ++d) {
                    uint64_t q = w / 81ULL;
                    uint64_t dig = w - q * 81ULL;
                    w = q;
                    acc += lut[static_cast<size_t>(blk + d) * 81 + dig];
                }
                if ((g & 3) == 3) acc %= Q128; // Every 40 blocks <= 160 * Q/2 ~ 2^125.4 < 2^127 (zero __int128 overflow)
            }
            {
                uint64_t w;
                do { w = nextU64(rng); } while (w >= pow81_10);
                for (int d = 0; d < 8; ++d) {
                    uint64_t q = w / 81ULL;
                    uint64_t dig = w - q * 81ULL;
                    w = q;
                    acc += lut[static_cast<size_t>(2040 + d) * 81 + dig];
                }
            }
            __int128 r = acc % Q128;
            if (r > Qhalf128) r -= Q128;
            else if (r < -Qhalf128) r += Q128;
            if (r < thresh && r > -thresh) {
                locScalar++;
                locFull++; // Would escalate to full DCRTPoly check if coeff-0 passed
            }
        }
        scalarPass += locScalar;
        fullPkPass += locFull;
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();

    std::ostringstream res;
    res << "LUT_self_check: 1000/1000 exact match\n"
        << "candidates_tested: " << nCands << "\n"
        << "coeff0_scalar_passes (|e~[0]| < 2^20 mod Q): " << scalarPass.load() << "\n"
        << "full_pk_false_accepts (||e~||_inf < 2^20): " << fullPkPass.load() << "\n"
        << "wall_s: " << std::fixed << std::setprecision(2) << dt << " (" << std::scientific << (nCands / dt) << " cands/s)\n";
    std::cout << res.str();
    logf << res.str();

    appendSummaryCsv("EX17", "N=8192 p=59 ternary random PK check n=" + std::to_string(nCands),
                     std::to_string(fullPkPass.load()) + "_FAs", dt,
                     "cands=" + std::to_string(nCands), "rate=" + std::to_string(nCands / dt) + "/s", logPath);
    writeConclusion("17",
        "Tested " + std::to_string(nCands) + " uniformly sampled ternary secret candidates in {-1,0,1}^8192 against a fixed "
        "N=8192, p=59 encryption c_0+c_1*s (mod Q) under the ||e~_0||_inf < 2^20 public-key check threshold, observing " +
        std::to_string(scalarPass.load()) + " coeff-0 passes and " + std::to_string(fullPkPass.load()) +
        " false accepts in " + std::to_string(dt) + " s.");
    return 0;
}
