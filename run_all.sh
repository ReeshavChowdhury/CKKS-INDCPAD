#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

resolve_openfhe_src() {
    if [[ -n "${OPENFHE_SRC:-}" && -d "${OPENFHE_SRC}/build/lib" ]]; then
        echo "${OPENFHE_SRC}"
        return 0
    fi
    for cand in \
        "${ROOT_DIR}/../openfhe-development" \
        "${ROOT_DIR}/../Desktop/openfhe-development" \
        "${HOME}/openfhe-development"
    do
        if [[ -d "${cand}/build/lib" ]]; then
            echo "${cand}"
            return 0
        fi
    done
    echo "ERROR: OpenFHE build/lib not found. Set OPENFHE_SRC=/path/to/openfhe-development." >&2
    return 1
}

OPENFHE_SRC="$(resolve_openfhe_src)"
export OPENFHE_SRC
export LD_LIBRARY_PATH="${OPENFHE_SRC}/build/lib:${LD_LIBRARY_PATH:-}"

TARGET="smoke"
CUSTOM_TRIALS=""
CUSTOM_QUERIES=""

usage() {
    cat <<'EOF'
Usage: ./run_all.sh [TARGET] [--trials N] [--queries Q]

Targets (ordered per Appendix B & Sections 4-6 of the paper):
  smoke     Fast verification across core attacks & checks (~2 min, default)
  all       Full reproduction suite (Tables 1-12 + Sec. 4.4 & Sec. 5.4 validations)
  table1    Table 1  (Attack 1: Dynamic flooding, N=4096 & N=8192)
  sec4      Section 4.4 checks (coarse-phase, R_k slack, t-test, OpNorm c_MP/Parseval)
  table2    Table 2  (Attack 2: Dynamic & DP flooding, N=4096 & N=8192)
  table3    Table 3  (DP tail r=10..14 at 2^48, 2^50; also populates Table 12)
  table4    Table 4  (Axis-selection & sign-resolution empirical error rates)
  table5    Table 5  (Algorithm 2 per-stage query-complexity breakdown)
  table6    Table 6  (Stratified outcomes at stressed cell sigma=2^50)
  sec5      Section 5.4 checks (Karney chi2, 2*CT sweep, 3:1 sign stress, 0xDEAD repl., PK)
  table7    Table 7  (Attack 3: Additive multiparty CKKS, 10 cells)
  table8    Table 8  (Compressed hybrid attack, N=4096 R=6 & N=8192 R=7)
  table9    Table 9  (Large-ring scalability: N=16384 & N=32768)
  table10   Table 10 (Head-to-head comparison vs. Guo et al.)
  table11   Table 11 (Appendix B.1: Dynamic flooding parameter M-sweep, N=8192)
  table12   Table 12 (Appendix B.2: Full 56-cell DP tail sweep r=1..14)

Options:
  --trials N    Override number of trials per experiment cell (positive integer)
  --queries Q   Override fixed queries per cell for table3 / table12 (default: 20000)
  -h, --help    Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --trials)
            CUSTOM_TRIALS="${2:?Missing value for --trials}"
            shift 2
            ;;
        --trials=*)
            CUSTOM_TRIALS="${1#*=}"
            shift
            ;;
        --queries)
            CUSTOM_QUERIES="${2:?Missing value for --queries}"
            shift 2
            ;;
        --queries=*)
            CUSTOM_QUERIES="${1#*=}"
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        smoke|all|table1|table2|table3|table4|table5|table6|table7|table8|table9|table10|table11|table12|sec4|sec5|audits)
            TARGET="$1"
            shift
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

mkdir -p "${ROOT_DIR}/logs/tex"
cmake -S "${ROOT_DIR}" -B "${ROOT_DIR}/build" -DOPENFHE_SRC="${OPENFHE_SRC}"
cmake --build "${ROOT_DIR}/build" -j"$(nproc)"
cd "${ROOT_DIR}"

val_or() {
    local custom="$1"
    local dflt="$2"
    if [[ -n "${custom}" ]]; then echo "${custom}"; else echo "${dflt}"; fi
}

run_table1() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    ./build/exp_t1_dynamic "${n}" | tee logs/exp_t1_dynamic.log
}

run_sec4() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    local n_op="${2:-$(val_or "${CUSTOM_TRIALS}" 500)}"
    ./build/exp_ex12_phase_dist --n_trials="${n}" --seed_base=0xCAFE
    ./build/exp_ex13_centering  --n_trials="${n}" --seed_base=0xCAFE
    ./build/exp_ex14_indep      --n_trials="${n}" --seed_base=0xCAFE
    ./build/exp_sec4_m1_geom    "${n}" | tee logs/exp_sec4_m1_geom.log
    ./build/exp_sec4_opnorm     "${n_op}" | tee logs/exp_sec4_opnorm.log
}

run_table2() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    ./build/exp_t2_t8_t9_t10 tab3_4096 "${n}" | tee logs/exp_tab2_4096.log
    ./build/exp_alg2_dp48 48 "${n}" | tee logs/exp_alg2_48.log
    ./build/exp_ex01_dp50 --n_trials="${n}" --seed_base=0xCAFE
}

run_table3_12() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 10)}"
    local q="${2:-$(val_or "${CUSTOM_QUERIES}" 20000)}"
    ./build/exp_ex02_pr_curve --n_trials="${n}" --fixed_q="${q}" --seed_base=0xCAFE
}

run_table4() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 10)}"
    ./build/exp_ex03_axis_sign --n_trials="${n}" --seed_base=0xCAFE
}

run_table5() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 10)}"
    ./build/exp_alg2_dp48 all "${n}" | tee logs/exp_alg2_all.log
    ./build/exp_ex06_queries
}

run_table6() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    ./build/exp_ex01_dp50 --n_trials="${n}" --seed_base=0xCAFE
    ./build/exp_ex04_breakdown
    ./build/exp_t2_t8_t9_t10 tab7_stratum | tee logs/exp_tab6_stratum.log
}

run_sec5() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    ./build/exp_fast_audits e1         | tee logs/exp_e1.log
    ./build/exp_fast_audits e4         | tee logs/exp_e4.log
    ./build/exp_fast_audits e5_e8_e20  | tee logs/exp_e5_e8_e20.log
    ./build/exp_fast_audits e9_e10     | tee logs/exp_e9_e10.log
    ./build/exp_fast_audits e16_e18    | tee logs/exp_e16_e18.log
    ./build/exp_ex11_dgauss
    ./build/exp_ex08_sign_decile --n_trials="${n}" --seed_base=0xCAFE
    ./build/exp_ex07_repl --n_trials="$(val_or "${CUSTOM_TRIALS}" 10)" --seed_base=0xDEAD
    ./build/exp_ex17_pk_check --n_trials=1000000000 --seed_base=0xCAFE
}

run_table7() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 25)}"
    ./build/exp_t7_multiparty all_tab7 "${n}" | tee logs/exp_tab7_multiparty.log
}

run_table8() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 50)}"
    ./build/exp_t2_t8_t9_t10 tab9_hybrid "${n}" | tee logs/exp_tab8_hybrid.log
    ./build/exp_ex15_hybrid --n_trials="${n}" --seed_base=0xCAFE
}

run_table9() {
    local n="${1:-$(val_or "${CUSTOM_TRIALS}" 1)}"
    ./build/exp_t2_t8_t9_t10 tab10_largen_dyn "${n}" | tee logs/exp_tab9_largen_dyn.log
    ./build/exp_ex09_large_n --n_trials="${n}" --seed_base=0xCAFE
}

run_table10() {
    ./build/exp_t2_t8_t9_t10 tab11_guo 1 | tee logs/exp_tab10_guo.log
    ./build/exp_ex16_guo_50b --n_trials=1 --seed_base=0xCAFE
}

run_table11() {
    local n256="${1:-$(val_or "${CUSTOM_TRIALS}" 20)}"
    local n128="${2:-$(val_or "${CUSTOM_TRIALS}" 10)}"
    ./build/exp_fast_audits e11_e17 | tee logs/exp_e11_e17.log
    ./build/exp_ex05_m256 --n_trials="${n256}" --seed_base=0xCAFE
    ./build/exp_ex18_m128_512 --n_trials="${n128}" --seed_base=0xCAFE
}

case "${TARGET}" in
    smoke)
        n="$(val_or "${CUSTOM_TRIALS}" 2)"
        q="$(val_or "${CUSTOM_QUERIES}" 200)"
        echo "=== Smoke Suite (trials=${n}, fixed_q=${q}) ==="
        ./build/exp_t1_dynamic "${n}"
        ./build/exp_sec4_m1_geom "${n}"
        ./build/exp_sec4_opnorm "${n}"
        ./build/exp_ex11_dgauss
        ./build/exp_ex08_sign_decile --n_trials="${n}" --seed_base=0xCAFE
        ./build/exp_t2_t8_t9_t10 tab11_guo 1
        ./build/exp_ex02_pr_curve --n_trials=0 --fixed_q="${q}" --seed_base=0xCAFE
        ;;
    all)
        echo "=== Full Paper Reproduction Suite (Tables 1-12 + Sec. 4.4 & 5.4 Validations) ==="
        run_table1
        run_sec4
        run_table2
        run_table3_12
        run_table4
        run_table5
        ./build/exp_ex04_breakdown
        ./build/exp_t2_t8_t9_t10 tab7_stratum | tee logs/exp_tab6_stratum.log
        run_sec5
        run_table7
        run_table8
        run_table9
        run_table10
        run_table11
        ;;
    table1) run_table1 ;;
    sec4) run_sec4 ;;
    table2) run_table2 ;;
    table3|table12) run_table3_12 ;;
    table4) run_table4 ;;
    table5) run_table5 ;;
    table6) run_table6 ;;
    sec5|audits) run_sec5 ;;
    table7) run_table7 ;;
    table8) run_table8 ;;
    table9) run_table9 ;;
    table10) run_table10 ;;
    table11) run_table11 ;;
esac
