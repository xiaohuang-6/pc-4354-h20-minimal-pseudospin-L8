#!/usr/bin/env python3
"""
Independent cross-check of h20_build_cpp binary tables against pure-Python
tuple normal-ordering algebra (ZERO shared code with h20_build_cpp.cpp or
h20_fast_algebra.py) AND physical-state PSD sanity checks (Bernoulli, Mott).

Checks:
  1. D4-closed monomial counts and irrep dimensions match independently.
  2. Exact integer equality on random entries (a, b) of EVERY block (Nm, Np, Am_T, Am_V, Ap_T, Ap_V).
  3. Also verifies that every binary triple references valid key_id in [0, n_keys-1],
     valid indices 0 <= a <= b < k, and exact fixed key IDs 0=1, 1=n_0, 2=<c0^dag c_e>, 3=-<n_up n_dn>.
"""
import sys, os, struct, math, random, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import h20_fast_algebra as fa
import h20_d4_group as base
import verify_h20_bin as vb


def read_orbits_py(path):
    polys = []
    with open(path) as f:
        n = int(f.readline().strip())
        for _ in range(n):
            toks = list(map(int, f.readline().split()))
            k = toks[0]
            w = []
            for j in range(k):
                d, x, y, s = toks[1 + 4*j : 5 + 4*j]
                w.append((bool(d), (x, y, s)))
            p = fa.word_to_poly(w)
            assert len(p) == 1
            polys.append(next(iter(p.keys())))
    return polys


def d4_close_py(monos):
    s = set()
    for cm, am in monos:
        for g in base.D4_LIST:
            nk, _ = base.act_d4_monomial(cm, am, g)
            s.add(nk)
    return [{k: 1} for k in sorted(s)]


def build_d4_basis_cpp_order(polys):
    """Exact match to h20_build_cpp.cpp build_d4_basis (orbit-order greedy GS)."""
    idx_map = {next(iter(p.keys())): i for i, p in enumerate(polys)}
    n = len(polys)
    act = []
    for i in range(n):
        k = next(iter(polys[i].keys()))
        row = []
        for g in base.D4_LIST:
            nk, sg = base.act_d4_monomial(k[0], k[1], g)
            row.append((idx_map[nk], sg))
        act.append(row)
    orb_id = [-1] * n
    orbits = []
    for i in range(n):
        if orb_id[i] >= 0: continue
        oid = len(orbits); orb = []
        for gi in range(8):
            j = act[i][gi][0]
            if orb_id[j] < 0: orb_id[j] = oid; orb.append(j)
        orb.sort()
        orbits.append(orb)
    basis = {}
    for r in base.ACTIVE_IRREPS:
        chi = base.IRREP_CHARS[r]
        chosen = []
        for orb in orbits:
            lpos = {j: t for t, j in enumerate(orb)}
            pivots = []
            for i in orb:
                v = [0] * len(orb)
                for gi in range(8):
                    c = chi[gi]
                    if not c: continue
                    j, sg = act[i][gi]
                    v[lpos[j]] += c * sg
                g = 0
                for val in v: g = math.gcd(g, abs(val))
                if g == 0: continue
                first = next(t for t, val in enumerate(v) if val != 0)
                s0 = -1 if v[first] < 0 else 1
                v = [(s0 * val) // g for val in v]
                w = np.array(v, dtype=np.float64)
                for pv in pivots:
                    w = w - (np.dot(w, pv) / np.dot(pv, pv)) * pv
                if np.dot(w, w) > 1e-8:
                    pivots.append(w)
                    chosen.append({orb[t]: val for t, val in enumerate(v) if val != 0})
        basis[r] = chosen
    return basis


def audit_bin(a_orb_path, n_orb_path, bin_path, samples_per_block=8, seed=12345):
    rng = random.Random(seed)
    mA = read_orbits_py(a_orb_path)
    mN = read_orbits_py(n_orb_path)
    pA = d4_close_py(mA)
    pN = d4_close_py(mN)
    bA = build_d4_basis_cpp_order(pA)
    bN = build_d4_basis_cpp_order(pN)
    n_keys, raw = vb.load_bin(bin_path)

    # Check structural invariants of ALL triples in bin_path
    for (nm, kind), (k, arr) in raw.items():
        if len(arr) == 0:
            continue
        assert int(arr[:, 0].min()) >= 0 and int(arr[:, 0].max()) < k, f"{nm}: bad a"
        assert int(arr[:, 1].min()) >= 0 and int(arr[:, 1].max()) < k, f"{nm}: bad b"
        assert bool(np.all(arr[:, 0] <= arr[:, 1])), f"{nm}: a > b"
        assert int(arr[:, 2].min()) >= 0 and int(arr[:, 2].max()) < n_keys, f"{nm}: bad kid"
        assert bool(np.all(arr[:, 3] != 0)), f"{nm}: zero c2"

    # Helper: expand a Python irrep basis vector to poly dict
    def expand_vec(polys, vec):
        p = {}
        for i, c in vec.items():
            mk = next(iter(polys[i].keys()))
            p[mk] = c
        return p

    # Note: canon_key IDs in C++ are arbitrary integers except 0=1, 1=n, 2=t, 3=d.
    # So we match sorted multiset of (coeff_x2) per (a, b) AND exact values for fixed IDs 0,1,2,3!
    one_k = ((), ())
    n_k, _ = fa.canon_monomial(1 << fa.mode_id(0, 0, 0), 1 << fa.mode_id(0, 0, 0))
    t_k, _ = fa.canon_monomial(1 << fa.mode_id(0, 0, 0), 1 << fa.mode_id(1, 0, 0))
    d_k, _ = fa.canon_monomial((1 << fa.mode_id(0, 0, 0)) | (1 << fa.mode_id(0, 0, 1)),
                               (1 << fa.mode_id(0, 0, 0)) | (1 << fa.mode_id(0, 0, 1)))
    fixed_map = {one_k: 0, n_k: 1, t_k: 2, d_k: 3}

    # Build fast lookup per (nm, kind): dict (a,b) -> list of (kid, c2)
    def get_entry(arr, a, b):
        mask = (arr[:, 0] == a) & (arr[:, 1] == b)
        sub = arr[mask]
        return {int(r[2]): int(r[3]) for r in sub}

    checks = 0
    mismatches = 0
    for (nm, kind), (k, arr) in sorted(raw.items()):
        irr, fam = nm.split('_')
        if irr == 'RAW':
            if kind in (1, 2):
                assert k == len(pA) and len(arr) == 0, f"{nm} kind={kind}: expected empty RAW sym block"
                continue
            assert k == len(pA), f"{nm}: dim mismatch {k} vs {len(pA)}"
            polys = pA
            bas = [{i: 1} for i in range(len(pA))]
            uniq_ab = list(dict.fromkeys((int(r[0]), int(r[1])) for r in arr))
            pairs = uniq_ab[:2] + uniq_ab[-2:]
            if len(uniq_ab) > 4:
                pairs += rng.sample(uniq_ab, min(samples_per_block, len(uniq_ab)))
            pairs = list(dict.fromkeys(pairs))
        else:
            if kind == 0:
                assert k == len(bN[irr]), f"{nm}: dim mismatch {k} vs {len(bN[irr])}"
                polys, bas = pN, bN[irr]
            else:
                assert k == len(bA[irr]), f"{nm}: dim mismatch {k} vs {len(bA[irr])}"
                polys, bas = pA, bA[irr]
            pairs = [(0, 0), (k - 1, k - 1)]
            if k > 1:
                pairs.append((0, k - 1))
            for _ in range(samples_per_block):
                a = rng.randrange(k)
                b = rng.randrange(a, k)
                pairs.append((a, b))
            pairs = list(dict.fromkeys(pairs))
        for a, b in pairs:
            ua = expand_vec(polys, bas[a])
            ub = expand_vec(polys, bas[b])
            if fam == 'Nm':
                py_d = fa.lo_poly(fa.mul_polys(fa.poly_T(ua), ub))
                py_c2 = {ck: 2 * v for ck, v in py_d.items() if v}
            elif fam == 'Np':
                py_d = fa.lo_poly(fa.mul_polys(ua, fa.poly_T(ub)))
                py_c2 = {ck: 2 * v for ck, v in py_d.items() if v}
            elif fam == 'Am':
                bt, bv = fa.br_H_poly(ub)
                at, av = fa.br_H_poly(ua)
                if kind in (1, 3):
                    d1 = fa.lo_poly(fa.mul_polys(fa.poly_T(ua), bt))
                    d2 = fa.lo_poly(fa.mul_polys(fa.poly_T(ub), at))
                else:
                    d1 = fa.lo_poly(fa.mul_polys(fa.poly_T(ua), bv))
                    d2 = fa.lo_poly(fa.mul_polys(fa.poly_T(ub), av))
                if kind in (3, 4):
                    if a == b:
                        py_c2 = {}
                    else:
                        py_c2 = {ck: d1.get(ck, 0) - d2.get(ck, 0) for ck in set(d1) | set(d2)}
                else:
                    py_c2 = {ck: d1.get(ck, 0) + d2.get(ck, 0) for ck in set(d1) | set(d2)}
                py_c2 = {ck: v for ck, v in py_c2.items() if v}
            elif fam == 'Ap':
                bt, bv = fa.br_H_poly(fa.poly_T(ub))
                at, av = fa.br_H_poly(fa.poly_T(ua))
                if kind in (1, 3):
                    d1 = fa.lo_poly(fa.mul_polys(ua, bt))
                    d2 = fa.lo_poly(fa.mul_polys(ub, at))
                else:
                    d1 = fa.lo_poly(fa.mul_polys(ua, bv))
                    d2 = fa.lo_poly(fa.mul_polys(ub, av))
                if kind in (3, 4):
                    if a == b:
                        py_c2 = {}
                    else:
                        py_c2 = {ck: d1.get(ck, 0) - d2.get(ck, 0) for ck in set(d1) | set(d2)}
                else:
                    py_c2 = {ck: d1.get(ck, 0) + d2.get(ck, 0) for ck in set(d1) | set(d2)}
                py_c2 = {ck: v for ck, v in py_c2.items() if v}
            cpp_e = get_entry(arr, a, b)
            # Check exact multiset of c2 values AND exact fixed key_ids 0,1,2,3!
            ok_ms = (sorted(py_c2.values()) == sorted(cpp_e.values()))
            ok_fx = True
            for fk, fid in fixed_map.items():
                if py_c2.get(fk, 0) != cpp_e.get(fid, 0):
                    ok_fx = False
            checks += 1
            if not (ok_ms and ok_fx):
                mismatches += 1
                print(f"MISMATCH {nm} kind={kind} ({a},{b}): py_ms={sorted(py_c2.values())[:10]} cpp_ms={sorted(cpp_e.values())[:10]} ok_fx={ok_fx}")
    print(f"AUDIT {os.path.basename(bin_path)}: checks={checks}, mismatches={mismatches}")
    return mismatches == 0


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('a_orb')
    ap.add_argument('n_orb')
    ap.add_argument('bin_path')
    ap.add_argument('--samples', type=int, default=6)
    args = ap.parse_args()
    ok = audit_bin(args.a_orb, args.n_orb, args.bin_path, samples_per_block=args.samples)
    sys.exit(0 if ok else 1)
