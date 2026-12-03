cmake_minimum_required(VERSION 3.16)
project(OPENFHE_CKKS_CPAD_ARTIFACT LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -fopenmp")

set(_DEFAULT_OPENFHE_SRC "")
if(DEFINED ENV{OPENFHE_SRC} AND NOT "$ENV{OPENFHE_SRC}" STREQUAL "")
    set(_DEFAULT_OPENFHE_SRC "$ENV{OPENFHE_SRC}")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../openfhe-development/build/lib")
    set(_DEFAULT_OPENFHE_SRC "${CMAKE_CURRENT_SOURCE_DIR}/../openfhe-development")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../Desktop/openfhe-development/build/lib")
    set(_DEFAULT_OPENFHE_SRC "${CMAKE_CURRENT_SOURCE_DIR}/../Desktop/openfhe-development")
endif()

set(OPENFHE_SRC "${_DEFAULT_OPENFHE_SRC}" CACHE PATH "Path to OpenFHE v1.5.1 source tree (built under build/)")
set(OPENFHE_BUILD "${OPENFHE_SRC}/build" CACHE PATH "Path to OpenFHE build directory")

if("${OPENFHE_SRC}" STREQUAL "" OR NOT EXISTS "${OPENFHE_BUILD}/lib")
    message(FATAL_ERROR
        "OpenFHE build/lib not found. Clone OpenFHE v1.5.1 (commit 1306d14f), build it, and run:\n"
        "  cmake -S . -B build -DOPENFHE_SRC=/path/to/openfhe-development\n"
        "or export OPENFHE_SRC=/path/to/openfhe-development.")
endif()

include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}/common
    ${OPENFHE_SRC}/src/pke/include
    ${OPENFHE_SRC}/src/core/include
    ${OPENFHE_SRC}/src/binfhe/include
    ${OPENFHE_SRC}/third-party/cereal/include
    ${OPENFHE_BUILD}/src/core
)

link_directories(${OPENFHE_BUILD}/lib)
add_link_options(-Wl,-rpath,${OPENFHE_BUILD}/lib)

set(ARTIFACT_TARGETS
    exp_t1_dynamic
    exp_t2_t8_t9_t10
    exp_alg2_dp48
    exp_ex01_dp50
    exp_ex02_pr_curve
    exp_ex03_axis_sign
    exp_ex04_breakdown
    exp_ex05_m256
    exp_ex06_queries
    exp_t7_multiparty
    exp_ex07_repl
    exp_ex08_sign_decile
    exp_ex09_large_n
    exp_ex11_dgauss
    exp_ex12_phase_dist
    exp_ex13_centering
    exp_ex14_indep
    exp_ex15_hybrid
    exp_ex16_guo_50b
    exp_ex17_pk_check
    exp_ex18_m128_512
    exp_fast_audits
    exp_sec4_m1_geom
    exp_sec4_opnorm
)

foreach(tgt ${ARTIFACT_TARGETS})
    add_executable(${tgt} src/${tgt}.cpp)
    target_link_libraries(${tgt} OPENFHEpke OPENFHEcore OPENFHEbinfhe)
endforeach()
