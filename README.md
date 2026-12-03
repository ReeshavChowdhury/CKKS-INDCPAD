# New IND-CPA-D Attacks on CKKS and Additive Multiparty CKKS — Reproduction Artifact

This self-contained repository reproduces every experiment, table (**Tables 1–12** in **Appendix B**), and empirical validation (**Sections 4.4, 5.4**, **Appendix D**, **Appendix G**) reported in *"New IND-CPA-D Attacks on CKKS and Additive Multiparty CKKS"* against unmodified **OpenFHE v1.5.1** (`commit 1306d14f`).

Every driver runs live against OpenFHE and supports **configurable trial counts** (`--trials N`, plus `--queries Q` for the DP tail sweep) directly from the command line.

---

## 1. Repository Layout

```text
.
├── CMakeLists.txt           # Builds all 24 experiment binaries into build/
├── README.md                # Paper-aligned build & reproduction guide
├── run_all.sh               # CLI runner matching paper order with --trials N
├── common/
│   ├── openfhe_audit_utils.hpp  # Canonical embedding, OpenFHE StdDev, Tower-0 solver
│   └── ex_common.hpp            # Seeded CLI helpers, Algorithm 2 runner, Wilson/CP CIs
├── src/                     # 24 standalone C++17 / OpenMP drivers
│   ├── exp_t1_dynamic.cpp       # Table 1  (Sec. 4.4 / App. B: Attack 1 dynamic flooding)
│   ├── exp_sec4_m1_geom.cpp     # Sec. 4.4 R_k deterministic (M1) slack & M-scaling check
│   ├── exp_sec4_opnorm.cpp      # Sec. 4.4 (M2) dual-Gram c_MP & Parseval c_parseval (n=500)
│   ├── exp_ex12_phase_dist.cpp  # Sec. 4.4 204,800-slot coarse-phase distribution
│   ├── exp_ex13_centering.cpp   # Sec. 4.4 per-slot zero-mean t-test centering check
│   ├── exp_ex14_indep.cpp       # Sec. 4.4 cross-slot empirical correlation check
│   ├── exp_t2_t8_t9_t10.cpp     # Tables 2 (N=4096), 6 (strata), 8 (hybrid), 9 (large-N Dyn), 10 (Guo)
│   ├── exp_alg2_dp48.cpp        # Table 2 (N=8192 DP 2^48) & Tables 4-5 query/error summary
│   ├── exp_ex01_dp50.cpp        # Table 2 (N=8192 DP 2^50 stressed) & Table 6 breakdown
│   ├── exp_ex02_pr_curve.cpp    # Tables 3 & 12 (App. B.2: DP exception-oracle tail curve r=1..14)
│   ├── exp_ex03_axis_sign.cpp   # Table 4 (axis-selection & sign-resolution rates across 2^{44..50})
│   ├── exp_ex04_breakdown.cpp   # Table 6 (per-trial stratum formatter)
│   ├── exp_ex06_queries.cpp     # Table 5 (per-stage query breakdown)
│   ├── exp_t7_multiparty.cpp    # Table 7 (Sec. 6 / App. D: Attack 3 multiparty CKKS, 10 cells)
│   ├── exp_ex07_repl.cpp        # Sec. 5.4 independent seed replication (0xDEAD, 10 trials)
│   ├── exp_ex08_sign_decile.cpp # Sec. 5.2 / 5.4 bottom-decile 3:1 sign-probe ratio
│   ├── exp_ex11_dgauss.cpp      # Sec. 5.4 Karney discrete-Gaussian chi^2 check (10k draws)
│   ├── exp_ex17_pk_check.cpp    # Sec. 5.4 ternary public-key uniqueness check (10^9 vectors)
│   ├── exp_ex15_hybrid.cpp      # App. G paired baseline vs. hybrid runtime comparison (N=8192)
│   ├── exp_ex09_large_n.cpp     # Table 9 (App. G: N=16384 & N=32768 DP 2^48)
│   ├── exp_ex16_guo_50b.cpp     # Table 10 (App. G: matched-budget comparison at 2^50)
│   ├── exp_ex05_m256.cpp        # Table 11 (App. B.1: M=256 dynamic flooding)
│   ├── exp_ex18_m128_512.cpp    # Table 11 (App. B.1: M=128 and M=512 dynamic flooding)
│   └── exp_fast_audits.cpp      # Table 11 (M in {1,4,16,64,1024,4096}) & Sec. 5.2/5.4 checks
├── figures/
│   ├── fig1_dp_tail_curve.{pdf,svg,png}    # Figure 1: DP tail p_r vs. Theorem 2
│   └── fig2_attack_overview.{pdf,svg,png}  # Figure 2: Query breakdown & multiparty scaling
└── scripts/
    └── generate_figures.py  # Generates Figures 1 & 2 from live stdout or captured output
```

---

## 2. Prerequisites & Build

### 2.1 Build OpenFHE v1.5.1
```bash
git clone https://github.com/openfheorg/openfhe-development.git
cd openfhe-development
git checkout 1306d14f
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j"$(nproc)"
```
- **Requirements:** `g++ >= 13` (C++17 + OpenMP), `cmake >= 3.16`, `python3 >= 3.8` (for figure generation).
- **Memory:** Large-ring DP runs (`N = 32768` in `exp_ex09_large_n`) peak at ~12–16 GiB RAM with multi-threaded OpenMP.

### 2.2 Build Artifact Binaries
```bash
export OPENFHE_SRC=/path/to/openfhe-development
cmake -S . -B build -DOPENFHE_SRC="${OPENFHE_SRC}"
cmake --build build -j"$(nproc)"
```

---

## 3. Running Experiments (with Custom Trial Counts)

### 3.1 Command-Line Runner (`run_all.sh`)
```bash
# Quick smoke verification (~2 min)
./run_all.sh smoke

# Smoke with custom trial count and DP tail query count
./run_all.sh smoke --trials 5 --queries 500

# Run any individual paper section or table (default paper trials, or --trials N)
./run_all.sh table1 --trials 10
./run_all.sh sec4   --trials 20
./run_all.sh table2 --trials 5
./run_all.sh table3 --trials 2 --queries 1000
./run_all.sh table7 --trials 5

# Run the full paper suite in exact Appendix B / Sections 4-6 order
./run_all.sh all                   # exact paper trial counts (several hours)
./run_all.sh all --trials 2        # fast full-coverage run across every table
```
Run `./run_all.sh --help` for all targets (`table1`–`table12`, `sec4`, `sec5`, `smoke`, `all`).

---

## 4. Generating Paper Figures (`figures/`)

Two vector figures (`PDF`, `SVG`, and 300 DPI `PNG`) can be generated live from C++ outputs using `scripts/generate_figures.py` (uses `pycairo` when available, with a zero-dependency pure-Python SVG fallback):

1. **Figure 1 (`fig1_dp_tail_curve`):** Empirical DP exception-oracle misclassification rate $p_r \pm 95\%$ Wilson CI across $r = 1\dots 14$ and $\sigma_{\text{flood}} \in \{2^{44}, 2^{46}, 2^{48}, 2^{50}\}$ against Theorem 2 ($\Phi$).
2. **Figure 2 (`fig2_attack_overview`):** Normalized single-party query complexity & stage breakdown (`Queries / N`, Panel A) paired with Attack 3 multiparty scaling across parties $P \in \{2..5\}$ and per-party DP noise $\sigma_{\text{party}} \in \{2^{25}, 2^{35}, 2^{45}\}$ (Panel B).

```bash
python3 scripts/generate_figures.py --run --trials 2 --queries 5000
# or from previously captured stdout / logs:
python3 scripts/generate_figures.py --from-file path/to/live_output.txt
```

---

## 5. Paper Experiments Order & Reference (Tables 1–12 & Empirical Validations)

Listed in the exact order presented in **Appendix B** (`Tables 1–12`) and **Sections 4.4 / 5.4 / Appendix D / Appendix G** of the paper:

### 5.1 Appendix B — Main Experimental Tables (`Tables 1–12`)

| Paper Table | Section / Ref | Description | Binary / Command | Paper Trials |
| :--- | :--- | :--- | :--- | :--- |
| **Table 1** | Sec. 4.4, App. B | First attack under dynamic flooding (`N=4096 R=12`, `N=8192 R=10`) | `./build/exp_t1_dynamic <N>` | `50` trials/row |
| **Table 2** | Sec. 5.4, App. B | Second attack (`N=4096` Dyn/DP `2^50`; `N=8192` DP `2^48`, `2^50`) | `exp_t2_t8_t9_t10 tab3_4096`, `exp_alg2_dp48 48`, `exp_ex01_dp50` | `50` trials/row |
| **Table 3** | Sec. 5.4, App. B | Exception-oracle tail `p_r` at `r=10..14` (`2^48`, `2^50`) + Wilson CI + Fit | `./build/exp_ex02_pr_curve --n_trials=<N> --fixed_q=<Q>` | `20,000` queries/cell |
| **Table 4** | Sec. 5.4, App. B | Axis-selection & sign-resolution empirical error rates (`2^{44..50}`) | `./build/exp_ex03_axis_sign --n_trials=<N>` | `5, 5, 5, 10` (`25` total) |
| **Table 5** | Sec. 5.4, App. B | Query-complexity breakdown (`c_axis, c_br, B, Q/slot`) | `./build/exp_alg2_dp48 all <N>` / `./build/exp_ex06_queries` | `10` (`2^{44..48}`), `50` (`2^50`) |
| **Table 6** | Sec. 5.4, App. B | Stratified outcomes at stressed cell (`N=8192`, `2^50`, cap vs. SK) | `./build/exp_ex01_dp50 --n_trials=<N>` + `exp_ex04_breakdown` | `50` trials |
| **Table 7** | Sec. 6, App. B, App. D | Third attack: additive multiparty CKKS (`10` cells, `P=2..5`) | `./build/exp_t7_multiparty all_tab7 <N>` | `25` trials/cell |
| **Table 8** | Sec. 6, App. B, App. G | Compressed hybrid attack (`N=4096 R=6`, `N=8192 R=7`) | `./build/exp_t2_t8_t9_t10 tab9_hybrid <N>` | `50` trials/row |
| **Table 9** | Sec. 6, App. B, App. G | Large-ring scalability (`16384` Dyn/DP `2^48`, `32768` Dyn) | `exp_t2_t8_t9_t10 tab10_largen_dyn <N>`, `exp_ex09_large_n` | `1` trial/row |
| **Table 10** | Sec. 6, App. B, App. G | Head-to-head comparison vs. Guo et al. (`N=4096, p=59`, `2^{40..50}`) | `./build/exp_t2_t8_t9_t10 tab11_guo 1` (`exp_ex16_guo_50b`) | `1` paired trial/level |
| **Table 11** | Sec. 4.4, App. B.1 | Dynamic flooding parameter `M` sweep (`M in {1..4096}`, `N=8192`) | `exp_fast_audits e11_e17`, `exp_ex05_m256`, `exp_ex18_m128_512` | `1`–`20` trials |
| **Table 12** | App. B.2 | Full 56-cell DP-tail sweep (`r=1..14`, `sigma=2^{44..50}`) | `./build/exp_ex02_pr_curve --n_trials=<N> --fixed_q=<Q>` | `20,000` queries/cell |

### 5.2 In-Text Empirical Validations (`Section 4.4`, `Section 5.4`, `Appendix G`)

| Paper Location | Validated Claim | Command | Scope / Target Output |
| :--- | :--- | :--- | :--- |
| **Sec. 4.4** | `204,800`-slot coarse-phase distribution, zero-mean `t`-tests (`4.79%`/`4.49%`), cross-slot independence | `exp_ex12_phase_dist --n_trials=50`, `exp_ex13_centering`, `exp_ex14_indep` | `max <= 0.0674 rad << pi/8`; reject rates `~5%` |
| **Sec. 4.4** | Normalized residual `R_k` slack below `sin(pi/8)` & `M`-scaling | `./build/exp_sec4_m1_geom 50` | `max_k R_k << 0.3827` (`~5.4x–5.6x` slack at `M=1`) |
| **Sec. 4.4** | Operator-norm constant `c_MP` & `c_parseval` + sufficient bound margin (`N=4096, p=55, R=12`) | `./build/exp_sec4_opnorm 500` | `500/500 SK`, `c_MP ~ 1.00`, `c_parseval_mean = 1.0000`, `c_parseval_max ~ 1.28` |
| **Sec. 5.3 / App. F** | Tower-0 scalar screening uniformity (`K=50,000` KS/chi2) & RMS stress (`5.66e9` candidates) | `./build/exp_fast_audits e9_e10` & `exp_fast_audits e4` | `D = 0.00427` (`p=0.32`), `chi2 = 110.3` (`p=0.21`), `0` false accepts |
| **Sec. 5.4** | Karney discrete-Gaussian `chi^2` (`2^48, 2^50`) & `2*CT` cross-term variance sweep (`log2 S0^2 in 10..100`) | `exp_ex11_dgauss`, `exp_fast_audits e5_e8_e20` | `chi2 p = 0.291, 0.564`; `Var[2CT]` ratios in `[0.89, 1.10]` |
| **Sec. 5.2 / 5.4** | Paired sign-probe `3:1` ratio (`2.98 +/- 0.17`, `2.99 +/- 0.09`) & bottom-decile `2^48` (`500` probes) | `exp_fast_audits e1`, `exp_ex08_sign_decile --n_trials=50` | `alpha_-/alpha_+ = 3.0019 +/- 0.0016`, `0` sign mismatches |
| **Sec. 5.4 / App. F** | Independent `0xDEAD` seed replication (`8/10`) & fixed-encryption `10^9` ternary PK check | `exp_ex07_repl --n_trials=10 --seed_base=0xDEAD`, `exp_ex17_pk_check` | `8/10` SK (`[0.444, 0.975]`); `0` PK false accepts |
| **App. G** | Paired `50`-trial runtime baseline (`18.68s`) vs. hybrid (`14.38s`) at `N=8192` | `./build/exp_ex15_hybrid --n_trials=50` | Both `50/50` SK exact |

---

## 6. Preparing a Clean Git Commit

The included `.gitignore` excludes `build/`, `logs/`, `*.csv`, `*.log`, and `__pycache__/`:
```bash
git init
git add .
git status   # verify only source files, CMakeLists.txt, scripts/, figures/, and README.md are staged
git commit -m "Artifact for New IND-CPA-D Attacks on CKKS and Additive Multiparty CKKS"
```
