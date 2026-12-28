#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_DIR"

TMPD="$(mktemp -d)"
trap 'rm -rf "$TMPD"' EXIT

PYTHON="${PYTHON:-python3}"
CXX="${CXX:-g++}"

echo "=== [1] Compile deterministic C++17 D4/normal-ordering builder ==="
"$CXX" -O3 -std=c++17 -fopenmp -o "$TMPD/h20_build_raweom" h20_build_raweom.cpp

echo "=== [2] Build algebra tables deterministically (mode=1 RAW, mode=2 D4) ==="
OMP_NUM_THREADS=1 "$TMPD/h20_build_raweom" orbits/lean_A_15.txt orbits/lean_N1_15.txt "$TMPD/lean_N1_15_t1.bin" 1 > /dev/null
OMP_NUM_THREADS=2 "$TMPD/h20_build_raweom" orbits/lean_A_15.txt orbits/lean_N1_15.txt "$TMPD/lean_N1_15_raweom.bin" 1 > /dev/null
cmp -s "$TMPD/lean_N1_15_t1.bin" "$TMPD/lean_N1_15_raweom.bin"
echo "OMP_DETERMINISM lean_N1_15_raweom.bin: OK (1 thread == 2 threads)"

"$TMPD/h20_build_raweom" orbits/lean_A_15.txt orbits/lean_N0_15.txt "$TMPD/lean_N0_15_raweom.bin" 1 > /dev/null
"$TMPD/h20_build_raweom" orbits/lean_A.txt orbits/lean_N0.txt "$TMPD/lean_N0_eom.bin" 2 > /dev/null

"$PYTHON" - "$TMPD" <<'PY'
import hashlib, os, sys
tmpd = sys.argv[1]
for fn in ('lean_N0_15_raweom.bin', 'lean_N1_15_raweom.bin', 'lean_N0_eom.bin'):
    p = os.path.join(tmpd, fn)
    h = hashlib.sha256(open(p, 'rb').read()).hexdigest()
    print(f"BIN_SHA256 {fn}: {h} ({os.path.getsize(p)} bytes)")
PY

echo "=== [3] Exact torus-embedding and non-aliasing checks (L_min = 8) ==="
LMIN_15_N0="$("$PYTHON" verify_lmin.py orbits/lean_A_15.txt orbits/lean_N0_15.txt --L-min 8)"
LMIN_15_N1="$("$PYTHON" verify_lmin.py orbits/lean_A_15.txt orbits/lean_N1_15.txt --L-min 8)"
LMIN_14_N0="$("$PYTHON" verify_lmin.py orbits/lean_A.txt orbits/lean_N0.txt --L-min 8)"
echo "$LMIN_15_N0"
echo "$LMIN_15_N1"
echo "$LMIN_14_N0"

echo "=== [4] Independent pure-Python normal-ordering audit vs C++ tables ==="
AUD_N1_15="$("$PYTHON" audit_bin_vs_python.py orbits/lean_A_15.txt orbits/lean_N1_15.txt "$TMPD/lean_N1_15_raweom.bin" --samples 6)"
AUD_N0_15="$("$PYTHON" audit_bin_vs_python.py orbits/lean_A_15.txt orbits/lean_N0_15.txt "$TMPD/lean_N0_15_raweom.bin" --samples 2)"
AUD_N0_14="$("$PYTHON" audit_bin_vs_python.py orbits/lean_A.txt orbits/lean_N0.txt "$TMPD/lean_N0_eom.bin" --samples 2)"
echo "$AUD_N1_15"
echo "$AUD_N0_15"
echo "$AUD_N0_14"

echo "=== [5] Exact-rational certificate verification + tamper tests: U0 = 6293/1000, L_min = 8 ==="
VFY_6293="$("$PYTHON" verify_h20_bin.py "$TMPD/lean_N0_15_raweom.bin" certs/l15_lean_U6293_from.json.gz --tamper)"
echo "$VFY_6293"

echo "=== [6] Exact-rational certificate verification + tamper tests: U0 = 10, L_min = 8 (separately solved, Lean-derived basis) ==="
VFY_10="$("$PYTHON" verify_h20_bin.py "$TMPD/lean_N0_eom.bin" certs/leanN0_U10_from.json.gz --tamper)"
echo "$VFY_10"

echo "=== [7] Canonical SUMMARY_JSON ==="
"$PYTHON" - "$LMIN_15_N0" "$AUD_N1_15" "$AUD_N0_15" "$AUD_N0_14" "$VFY_6293" "$VFY_10" <<'PY'
import json, re, sys
lmin, a1, a2, a3, v6, v10 = sys.argv[1:7]
def rx(pat, txt):
    m = re.search(pat, txt)
    assert m, f"Pattern not found: {pat}"
    return m.group(1)
def rx_int(pat, txt): return int(rx(pat, txt))
def parse_aud(txt):
    return rx_int(r'checks=(\d+)', txt), rx_int(r'mismatches=(\d+)', txt)
c1, m1 = parse_aud(a1)
c2, m2 = parse_aud(a2)
c3, m3 = parse_aud(a3)
summary = {
    "audit_checks_total": c1 + c2 + c3,
    "audit_mismatches_total": m1 + m2 + m3,
    "cert_u10_eom_entries": rx_int(r'eom=(\d+)', v10),
    "cert_u10_sha256": rx(r'Cert SHA-256: ([0-9a-f]+)', v10),
    "cert_u10_tamper_rejected": rx(r'TAMPER_TESTS_REJECTED=(\d+/\d+)', v10),
    "cert_u10_verdict": rx(r'VERDICT: (\S+)', v10),
    "cert_u10_wub_I": rx(r'wub_I=([+-]?\d+\.\d+e[+-]\d+)', v10),
    "cert_u10_wub_II": rx(r'wub_II=([+-]?\d+\.\d+e[+-]\d+)', v10),
    "cert_u6293_eom_entries": rx_int(r'eom=(\d+)', v6),
    "cert_u6293_sha256": rx(r'Cert SHA-256: ([0-9a-f]+)', v6),
    "cert_u6293_tamper_rejected": rx(r'TAMPER_TESTS_REJECTED=(\d+/\d+)', v6),
    "cert_u6293_verdict": rx(r'VERDICT: (\S+)', v6),
    "cert_u6293_wub_I": rx(r'wub_I=([+-]?\d+\.\d+e[+-]\d+)', v6),
    "cert_u6293_wub_II": rx(r'wub_II=([+-]?\d+\.\d+e[+-]\d+)', v6),
    "claim_type": "partial_result",
    "d4_15_clA": rx_int(r"'clA': (\d+)", lmin),
    "d4_15_clN0": rx_int(r"'clN': (\d+)", lmin),
    "d4_15_d_max": rx_int(r"'d_max': (\d+)", lmin),
    "l_min": rx_int(r"'L_min': (\d+)", lmin),
    "l_min_check": rx(r'LMIN_CHECK: (True|False)', lmin),
    "problem": "PC-004354",
    "subproblem": "H20",
    "u0_separately_solved": "10",
    "u0_strong": "6293/1000",
    "v_min": rx_int(r"'L_min': (\d+)", lmin) ** 2,
}
print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))
PY
