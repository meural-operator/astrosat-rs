#!/usr/bin/env bash
set -euo pipefail

# Independent end-to-end verification suite for astrosat-rs.

SKIP_BENCHMARKS=0
SKIP_CARGO_TESTS=0
for arg in "$@"; do
    case "$arg" in
        --skip-benchmarks) SKIP_BENCHMARKS=1 ;;
        --skip-cargo-tests) SKIP_CARGO_TESTS=1 ;;
        -h|--help)
            echo "Usage: $(basename "$0") [--skip-benchmarks] [--skip-cargo-tests]"
            exit 0
            ;;
        *) echo "Unknown option: $arg" >&2; exit 2 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
if [[ -f "${ROOT_DIR}/scripts/env.sh" ]]; then
    # shellcheck disable=SC1091
    source "${ROOT_DIR}/scripts/env.sh"
fi

DATA_DIR="${ASTROSAT_TEST_DATA:-}"
if [[ -z "${DATA_DIR}" && -d "${ROOT_DIR}/data" ]]; then
    DATA_DIR="${ROOT_DIR}/data"
fi
PY="${PYTHON:-$(command -v python3 || command -v python || true)}"
FITSVERIFY="${FITSVERIFY_BIN:-$(command -v fitsverify || true)}"
if [[ -z "${FITSVERIFY}" && -x "${ROOT_DIR}/.toolchain/bin/fitsverify" ]]; then
    FITSVERIFY="${ROOT_DIR}/.toolchain/bin/fitsverify"
fi
VERIFY_TMP="${VERIFY_TMP:-${TMPDIR:-/tmp}/astrosat_verify_run}"
FRESH_PREFIX="${FRESH_PREFIX:-${TMPDIR:-/tmp}/astrosat_fresh_install}"
REPORT_DIR="${ROOT_DIR}/verification/reports"
JPLEPH405="${DATA_DIR:+${DATA_DIR}/ephem/JPLEPH.405}"

rm -rf "${VERIFY_TMP}" "${FRESH_PREFIX}"
mkdir -p "${VERIFY_TMP}/czti" "${VERIFY_TMP}/laxpc" "${VERIFY_TMP}/laxpc_parity" "${REPORT_DIR}"

echo "=== [1/6] Toolchain & Environment Check ==="
rustc --version
cargo --version
echo "ROOT_DIR=${ROOT_DIR}"
echo "DATA_DIR=${DATA_DIR:-<unset>}"
echo "FITSVERIFY=${FITSVERIFY:-<unset>}"
echo "CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"

echo "=== [2/6] Workspace Tests, Clippy & Release Build ==="
cd "${ROOT_DIR}"
if [[ "${SKIP_CARGO_TESTS}" -eq 0 ]]; then
    cargo test --locked --workspace
else
    echo "SKIPPED cargo test --locked --workspace (--skip-cargo-tests)"
fi
cargo clippy --locked --workspace --all-targets -- -D warnings
cargo build --locked --release -p astrosat-cli -p astrosat-bench

TARGET_DIR="${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"
ASTROSAT_BIN="${TARGET_DIR}/release/astrosat"
if [[ ! -x "${ASTROSAT_BIN}" && -x "${TARGET_DIR}/release/astrosat.exe" ]]; then
    ASTROSAT_BIN="${TARGET_DIR}/release/astrosat.exe"
fi
if [[ ! -x "${ASTROSAT_BIN}" ]]; then
    echo "FAIL: Missing standalone binary at ${ASTROSAT_BIN}" >&2
    exit 1
fi

echo "=== [3/6] Standalone Binary Dependency Audit & Zero-Patch Install Smoke Test ==="
FORBIDDEN_LIBS='cfitsio|heasoft|glog|pil|lapack|gfortran|openssl|libssl|libcrypto'
if command -v ldd >/dev/null 2>&1; then
    LDD_OUT="$(ldd "${ASTROSAT_BIN}" 2>&1 || true)"
    echo "${LDD_OUT}"
    if echo "${LDD_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
        echo "FAIL: astrosat binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
        exit 1
    fi
elif command -v otool >/dev/null 2>&1; then
    OTOOL_OUT="$(otool -L "${ASTROSAT_BIN}" 2>&1 || true)"
    echo "${OTOOL_OUT}"
    if echo "${OTOOL_OUT}" | grep -qiE "${FORBIDDEN_LIBS}"; then
        echo "FAIL: astrosat binary links forbidden external C/Fortran/OpenSSL libraries!" >&2
        exit 1
    fi
else
    echo "Skipping POSIX shared-library audit (neither ldd nor otool found)."
fi

if [[ -f "${ROOT_DIR}/scripts/install.sh" ]]; then
    PREFIX="${FRESH_PREFIX}" bash "${ROOT_DIR}/scripts/install.sh" --prefix "${FRESH_PREFIX}"
    INSTALLED_BIN="${FRESH_PREFIX}/bin/astrosat"
    if [[ ! -x "${INSTALLED_BIN}" && -x "${FRESH_PREFIX}/bin/astrosat.exe" ]]; then
        INSTALLED_BIN="${FRESH_PREFIX}/bin/astrosat.exe"
    fi
else
    echo "FAIL: scripts/install.sh not found" >&2
    exit 1
fi

if [[ ! -x "${INSTALLED_BIN}" ]]; then
    echo "FAIL: Installed binary missing at ${INSTALLED_BIN}" >&2
    exit 1
fi

"${INSTALLED_BIN}" --help >/dev/null
"${INSTALLED_BIN}" ui --help >/dev/null
for sub in czti laxpc bary inspect validate timing; do
    "${INSTALLED_BIN}" "${sub}" --help >/dev/null
done
for csub in run decode bunchclean pha2energy gtigen gaas datasel clean evtencor evtclean dpigen image bindata addspec flagbadpix; do
    "${INSTALLED_BIN}" czti "${csub}" --help >/dev/null
done
for lsub in run decode gtigen lightcurve spectrum backshift orbit; do
    "${INSTALLED_BIN}" laxpc "${lsub}" --help >/dev/null
done
echo "PASS: Zero-patch install & all 30 CLI --help checks (root + 29 subcommands) succeeded."

echo "=== [4/6] End-to-End CZTI 9000000406 Pipeline + addspec + bary + fitsverify + Parity ==="
CZTI_L1_DIR="${DATA_DIR}/sample/czti/czti_sample_data/20160331_T01_112T01_9000000406_level1"
CZTI_CALDB="${DATA_DIR}/caldb/czti/data/as1/czti"
if [[ -n "${DATA_DIR}" && -d "${CZTI_L1_DIR}" && -d "${CZTI_CALDB}" ]]; then
    CZTI_ORB="${CZTI_L1_DIR}/aux/aux1/AS1T01_112T01_9000000406czt_level1.orb"
    if [[ ! -f "${CZTI_ORB}" ]]; then
        CZTI_ORB="${DATA_DIR}/sample/czti_orb/AS1T01_112T01_9000000406czt_level1.orb"
    fi

    "${INSTALLED_BIN}" czti run \
        --input "${CZTI_L1_DIR}" \
        --caldb "${CZTI_CALDB}" \
        --gen-evt \
        --output "${VERIFY_TMP}/czti"

    CZTI_CLEAN_EVT="$(find "${VERIFY_TMP}/czti" -name '*quad_clean.evt' | head -n 1)"
    if [[ -z "${CZTI_CLEAN_EVT}" ]]; then
        echo "FAIL: Missing generated CZTI *quad_clean.evt" >&2
        exit 1
    fi

    "${INSTALLED_BIN}" czti addspec \
        --pha "${VERIFY_TMP}/czti/"*_Q0.pha "${VERIFY_TMP}/czti/"*_Q1.pha "${VERIFY_TMP}/czti/"*_Q2.pha "${VERIFY_TMP}/czti/"*_Q3.pha \
        --rsp "${VERIFY_TMP}/czti/"*_Q0.rsp "${VERIFY_TMP}/czti/"*_Q1.rsp "${VERIFY_TMP}/czti/"*_Q2.rsp "${VERIFY_TMP}/czti/"*_Q3.rsp \
        --out-pha "${VERIFY_TMP}/czti/combined_Q0123.pha" \
        --out-rsp "${VERIFY_TMP}/czti/combined_Q0123.rsp"

    "${INSTALLED_BIN}" bary \
        --input "${CZTI_CLEAN_EVT}" \
        --orbit "${CZTI_ORB}" \
        --output "${VERIFY_TMP}/czti/czti_bary.evt"

    CZTI_DE405_ARG=()
    if [[ -n "${JPLEPH405}" && -f "${JPLEPH405}" ]]; then
        "${INSTALLED_BIN}" bary \
            --input "${CZTI_CLEAN_EVT}" \
            --orbit "${CZTI_ORB}" \
            --ephem "${JPLEPH405}" \
            --output "${VERIFY_TMP}/czti/czti_bary_de405.evt"
        "${INSTALLED_BIN}" validate --strict "${VERIFY_TMP}/czti/czti_bary_de405.evt" >/dev/null
        CZTI_DE405_ARG=(--bary-de405-evt "${VERIFY_TMP}/czti/czti_bary_de405.evt")
    fi

    "${INSTALLED_BIN}" validate --strict "${VERIFY_TMP}/czti/czti_bary.evt" "${VERIFY_TMP}/czti/combined_Q0123.pha" "${VERIFY_TMP}/czti/combined_Q0123.rsp" >/dev/null
    if [[ -n "${PY}" && -n "${FITSVERIFY}" && -x "${FITSVERIFY}" ]]; then
        FITSVERIFY_BIN="${FITSVERIFY}" "${PY}" "${ROOT_DIR}/verification/check_fitsverify.py" --strict-warnings "${VERIFY_TMP}/czti" --json-out "${REPORT_DIR}/czti_fitsverify.json"
    else
        echo "SKIPPED check_fitsverify.py (python or fitsverify not available)"
    fi
    if [[ -n "${PY}" ]] && "${PY}" -c "import numpy" >/dev/null 2>&1; then
        ASTROSAT_TEST_DATA="${DATA_DIR}" "${PY}" "${ROOT_DIR}/verification/check_czti_parity.py" "${VERIFY_TMP}/czti" --bary-evt "${VERIFY_TMP}/czti/czti_bary.evt" "${CZTI_DE405_ARG[@]}" --json-out "${REPORT_DIR}/czti_parity.json"
    else
        echo "SKIPPED check_czti_parity.py (python or numpy not available)"
    fi
else
    echo "SKIPPED: CZTI real dataset/CALDB not found (set ASTROSAT_TEST_DATA to enable)."
fi

echo "=== [5/6] End-to-End LAXPC Crab 9000000252 Pipeline + fitsverify + Parity + Crab Timing ==="
LAXPC_L1_DIR="${DATA_DIR}/sample/laxpc_l1/20160107_G02_010T01_9000000252_level1/laxpc/01509"
LAXPC_L2_REF="${DATA_DIR}/sample/laxpc_l2/20160107_G02_010T01_9000000252_level2/laxpc/01509"
LAXPC_CALDB="${DATA_DIR}/caldb/laxpc"
if [[ -n "${DATA_DIR}" && -d "${LAXPC_L1_DIR}" && -d "${LAXPC_L2_REF}" && -d "${LAXPC_CALDB}" ]]; then
    "${INSTALLED_BIN}" laxpc run \
        --input "${LAXPC_L1_DIR}" \
        --caldb "${LAXPC_CALDB}" \
        --format-a \
        --output "${VERIFY_TMP}/laxpc"

    for unit in lxp1 lxp2 lxp3; do
        "${INSTALLED_BIN}" laxpc run \
            --input "${LAXPC_L1_DIR}" \
            --caldb "${LAXPC_CALDB}" \
            --units "${unit}" \
            --channels 1024 \
            --user-gti "${LAXPC_L2_REF}/${unit}/modeEA/AS1G02_010T01_9000000252${unit}EA_level2.gti" \
            --user-gti-only \
            --no-orbit \
            --no-format-b \
            --output "${VERIFY_TMP}/laxpc_parity"
    done

    LAXPC_EVN="$(find "${VERIFY_TMP}/laxpc" -name '*lxp1*.evn' | head -n 1)"
    LAXPC_FMT_A="$(find "${VERIFY_TMP}/laxpc" -name 'level2.event.fits' | head -n 1)"
    LAXPC_ORB="$(find "${VERIFY_TMP}/laxpc" -name 'AstroSat.orb' | head -n 1)"
    if [[ -z "${LAXPC_EVN}" || -z "${LAXPC_FMT_A}" || -z "${LAXPC_ORB}" ]]; then
        echo "FAIL: Missing LAXPC outputs (evn=${LAXPC_EVN}, fmt_a=${LAXPC_FMT_A}, orb=${LAXPC_ORB})" >&2
        exit 1
    fi

    "${INSTALLED_BIN}" bary \
        --input "${LAXPC_EVN}" \
        --orbit "${LAXPC_ORB}" \
        --output "${VERIFY_TMP}/laxpc/laxpc_bary.evn"
    "${INSTALLED_BIN}" bary \
        --input "${LAXPC_FMT_A}" \
        --orbit "${LAXPC_ORB}" \
        --output "${VERIFY_TMP}/laxpc/level2.event.bary.fits"

    LAXPC_DE405_ARG=()
    CRAB_TIMING_FILE="${VERIFY_TMP}/laxpc/laxpc_bary.evn"
    if [[ -n "${JPLEPH405}" && -f "${JPLEPH405}" ]]; then
        "${INSTALLED_BIN}" bary \
            --input "${LAXPC_EVN}" \
            --orbit "${LAXPC_ORB}" \
            --ephem "${JPLEPH405}" \
            --output "${VERIFY_TMP}/laxpc/laxpc_bary_de405.evn"
        "${INSTALLED_BIN}" validate --strict "${VERIFY_TMP}/laxpc/laxpc_bary_de405.evn" >/dev/null
        LAXPC_DE405_ARG=(--bary-de405-evn "${VERIFY_TMP}/laxpc/laxpc_bary_de405.evn")
        CRAB_TIMING_FILE="${VERIFY_TMP}/laxpc/laxpc_bary_de405.evn"
    fi

    "${INSTALLED_BIN}" inspect --full "${VERIFY_TMP}/laxpc/laxpc_bary.evn" >/dev/null
    "${INSTALLED_BIN}" validate --strict "${VERIFY_TMP}/laxpc/laxpc_bary.evn" "${VERIFY_TMP}/laxpc/level2.event.bary.fits" >/dev/null
    if [[ -n "${PY}" && -n "${FITSVERIFY}" && -x "${FITSVERIFY}" ]]; then
        FITSVERIFY_BIN="${FITSVERIFY}" "${PY}" "${ROOT_DIR}/verification/check_fitsverify.py" --strict-warnings "${VERIFY_TMP}/laxpc" --json-out "${REPORT_DIR}/laxpc_fitsverify.json"
    else
        echo "SKIPPED check_fitsverify.py (python or fitsverify not available)"
    fi
    if [[ -n "${PY}" ]] && "${PY}" -c "import numpy" >/dev/null 2>&1; then
        ASTROSAT_TEST_DATA="${DATA_DIR}" "${PY}" "${ROOT_DIR}/verification/check_laxpc_parity.py" "${VERIFY_TMP}/laxpc" \
            --bary-evn "${VERIFY_TMP}/laxpc/laxpc_bary.evn" \
            --bary-fmt-a "${VERIFY_TMP}/laxpc/level2.event.bary.fits" \
            "${LAXPC_DE405_ARG[@]}" \
            --parity-dir "${VERIFY_TMP}/laxpc_parity" \
            --json-out "${REPORT_DIR}/laxpc_parity.json"
        "${PY}" "${ROOT_DIR}/verification/check_crab_timing.py" "${CRAB_TIMING_FILE}" --json-out "${REPORT_DIR}/crab_timing.json"
    else
        echo "SKIPPED check_laxpc_parity.py & check_crab_timing.py (python or numpy not available)"
    fi
    "${INSTALLED_BIN}" timing "${CRAB_TIMING_FILE}" --freq-min 29.65 --freq-max 29.665 --fdot=-3.693e-10
else
    echo "SKIPPED: LAXPC real dataset/CALDB not found (set ASTROSAT_TEST_DATA to enable)."
fi

echo "=== [6/6] Benchmark Suite Verification ==="
if [[ "${SKIP_BENCHMARKS}" -eq 1 ]]; then
    echo "SKIPPED (--skip-benchmarks)"
elif [[ -z "${PY}" ]]; then
    echo "SKIPPED (python3 not found)"
else
    "${PY}" "${ROOT_DIR}/verification/check_benchmarks.py" --bench-script "${ROOT_DIR}/scripts/run_benchmarks.sh" --readme "${ROOT_DIR}/README.md"
fi

echo "ALL VERIFICATION CHECKS PASSED!"
