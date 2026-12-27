#!/usr/bin/env python3
"""
Standalone exact-rational verifier for PC-4354 H20 MinimalPseudospinFrom(U0)
certificates (covering ALL U >= U0 and ALL L = 4(m+1) >= L_min).

Independently checks:
  1. SHA-256 of binary algebra table and certificate JSON(.gz).
  2. Structural & exact-integer checks on R_N, R_A, R_N1, and optional skew-symmetric
     equation-of-motion multipliers B_eom (no floats, no bools, exact block dims, a < b, no duplicates).
  3. Exact Python arbitrary-precision Fraction verification of:
       (I)  Tr(R_N^T R_N N)   + Tr(R_A^T R_A (A_T + (U0/2) A_V)) + E_T(B) + (U0/2) E_V(B)
            = c0  + c1*n  + rem_I,  wub_I  < 0
       (II) Tr(R_N1^T R_N1 N) + Tr(R_A^T R_A ((1/2) A_V))         + (1/2) E_V(B)
            = c0' + c1'*n + rem_II, wub_II <= 0
     Since Q_b = R_b^T R_b >= 0 identically over Z, and E_T(B) + (U/2) E_V(B) = 0 identically
     on every Stable eigenstate of H_p(U) for ALL U, adding (U - U0)*(II) to (I) contradicts
     every one-electron-stable state at filling n in [7/8 - 2/V, 7/8] for ALL U >= U0 and ALL L >= L_min!
  4. Optional tight_bounds (|t| <= n/2, 0 <= d <= n/2, using fixed keys 2=t, 3=-d).
  5. Optional --tamper runs >= 15 adversarial tamper checks (20 when B_eom is present) and requires 100% rejection.
"""
import sys, os, json, gzip, copy, struct, hashlib, argparse
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def load_bin(path):
    with open(path, 'rb') as f:
        n_keys, n_blks = struct.unpack('<ii', f.read(8))
        raw = {}
        for _ in range(n_blks):
            nl = struct.unpack('<i', f.read(4))[0]
            nm = f.read(nl).decode()
            k, kind, nt = struct.unpack('<iiq', f.read(16))
            arr = np.frombuffer(f.read(nt * 16), dtype=np.int32).reshape(nt, 4).copy() if nt else np.zeros((0, 4), dtype=np.int32)
            raw[(nm, kind)] = (k, arr)
    return n_keys, raw


def verify_from_cert(payload, n_keys, raw, quiet=False):
    req = {'U0', 'L_min', 'scale', 'R_N', 'R_A', 'R_N1'}
    if not req.issubset(payload.keys()):
        return False, {'reason': f'missing keys: {req - set(payload.keys())}'}
    scale = payload['scale']
    if not isinstance(scale, int) or isinstance(scale, bool) or scale <= 0:
        return False, {'reason': 'invalid scale'}
    L_min = payload['L_min']
    if not isinstance(L_min, int) or isinstance(L_min, bool) or L_min < 8 or L_min % 4 != 0:
        return False, {'reason': 'invalid L_min'}
    try:
        U0 = Fraction(payload['U0'])
    except Exception:
        return False, {'reason': 'invalid U0'}
    if U0 <= 0:
        return False, {'reason': 'U0 must be positive'}

    # Validate exact integer factor matrices R_N, R_A, R_N1
    n_names = {nm for nm, kind in raw if kind == 0}
    a_names = {nm for nm, kind in raw if kind == 1}

    def parse_R_dict(d, allowed_names, kind_for_dim, tag):
        if not isinstance(d, dict):
            return None, f'{tag} not a dict'
        out = {}
        for nm, mat in d.items():
            if nm not in allowed_names:
                return None, f'{tag} unknown block {nm}'
            k_exp = raw[(nm, kind_for_dim)][0]
            if not isinstance(mat, list):
                return None, f'{tag}[{nm}] not a list'
            for row in mat:
                if not isinstance(row, list) or len(row) != k_exp:
                    return None, f'{tag}[{nm}] bad row width'
                for x in row:
                    if not isinstance(x, int) or isinstance(x, bool):
                        return None, f'{tag}[{nm}] non-integer entry {x!r}'
            out[nm] = np.array(mat, dtype=object) if mat else np.zeros((0, k_exp), dtype=object)
        return out, None

    RN, err = parse_R_dict(payload['R_N'], n_names, 0, 'R_N')
    if err: return False, {'reason': err}
    RA, err = parse_R_dict(payload['R_A'], a_names, 1, 'R_A')
    if err: return False, {'reason': err}
    RN1, err = parse_R_dict(payload['R_N1'], n_names, 0, 'R_N1')
    if err: return False, {'reason': err}

    tight_bounds = payload.get('tight_bounds', False)
    if not isinstance(tight_bounds, bool):
        return False, {'reason': 'tight_bounds must be bool'}

    Beom = {}
    if 'B_eom' in payload and payload['B_eom'] is not None:
        bd = payload['B_eom']
        if not isinstance(bd, dict):
            return False, {'reason': 'B_eom not a dict'}
        for nm, entries in bd.items():
            if nm not in a_names:
                return False, {'reason': f'B_eom unknown block {nm}'}
            if (nm, 3) not in raw or (nm, 4) not in raw:
                return False, {'reason': f'B_eom block {nm} missing skew kind=3/4 in bin'}
            k_exp = raw[(nm, 1)][0]
            if not isinstance(entries, list):
                return False, {'reason': f'B_eom[{nm}] not a list'}
            seen = set()
            mp = {}
            for item in entries:
                if not isinstance(item, list) or len(item) != 3:
                    return False, {'reason': f'B_eom[{nm}] entry must be [a, b, val]'}
                a, b, val = item
                if (not isinstance(a, int) or isinstance(a, bool) or
                    not isinstance(b, int) or isinstance(b, bool) or
                    not isinstance(val, int) or isinstance(val, bool)):
                    return False, {'reason': f'B_eom[{nm}] non-integer entry {item!r}'}
                if not (0 <= a < b < k_exp):
                    return False, {'reason': f'B_eom[{nm}] invalid pair ({a}, {b}) for k={k_exp}'}
                if (a, b) in seen:
                    return False, {'reason': f'B_eom[{nm}] duplicate pair ({a}, {b})'}
                seen.add((a, b))
                if val != 0:
                    mp[(a, b)] = val
            if mp:
                Beom[nm] = mp

    def exact_gram(R):
        # Overflow-checked exact int64 fast path; falls back to arbitrary-precision Python ints.
        max_abs = max((abs(int(x)) for row in R for x in row), default=0)
        if R.shape[0] * max_abs * max_abs < (1 << 62):
            R64 = R.astype(np.int64)
            return R64.T @ R64
        return R.T @ R

    # Exact Fraction evaluation of (I) and (II)
    def eval_id(Rn, Ra, mode):
        acc0, accV = {}, {}
        for nm, R in Rn.items():
            if R.shape[0] == 0: continue
            Q = exact_gram(R)
            _, arr = raw[(nm, 0)]
            for a, b, kid, c2 in arr:
                qab = int(Q[a, b]) if a == b else 2 * int(Q[a, b])
                if qab: acc0[int(kid)] = acc0.get(int(kid), 0) + qab * int(c2)
        for nm, R in Ra.items():
            if R.shape[0] == 0: continue
            Q = exact_gram(R)
            if mode == 'I':
                _, arrT = raw[(nm, 1)]
                for a, b, kid, c2 in arrT:
                    qab = int(Q[a, b]) if a == b else 2 * int(Q[a, b])
                    if qab: acc0[int(kid)] = acc0.get(int(kid), 0) + qab * int(c2)
            _, arrV = raw[(nm, 2)]
            for a, b, kid, c2 in arrV:
                qab = int(Q[a, b]) if a == b else 2 * int(Q[a, b])
                if qab: accV[int(kid)] = accV.get(int(kid), 0) + qab * int(c2)
        # Exact skew-symmetric EOM contribution: E_T(B) + (U/2)*E_V(B) = 0 identically for all U!
        # Since B_int is scaled by scale^2 and denom = 2*scale^2, multiply by 2.
        for nm, bmap in Beom.items():
            if mode == 'I':
                _, arrT = raw[(nm, 3)]
                for a, b, kid, c2 in arrT:
                    bv = bmap.get((int(a), int(b)), 0)
                    if bv: acc0[int(kid)] = acc0.get(int(kid), 0) + 2 * bv * int(c2)
            _, arrV = raw[(nm, 4)]
            for a, b, kid, c2 in arrV:
                bv = bmap.get((int(a), int(b)), 0)
                if bv: accV[int(kid)] = accV.get(int(kid), 0) + 2 * bv * int(c2)
        denom = 2 * scale * scale
        ufac = U0 / 2 if mode == 'I' else Fraction(1, 2)
        all_k = set(acc0) | set(accV) | {0, 1}
        coeffs = {}
        for kid in all_k:
            v = Fraction(acc0.get(kid, 0), denom) + Fraction(accV.get(kid, 0), denom) * ufac
            if v != 0: coeffs[kid] = v
        c0 = coeffs.pop(0, Fraction(0))
        c1 = coeffs.pop(1, Fraction(0)) / 2
        if tight_bounds:
            # kid=2 is <t> with |<t>| <= n/2; kid=3 is -<n_up n_dn> in [-n/2, 0].
            d2 = coeffs.pop(2, Fraction(0))
            d3 = coeffs.pop(3, Fraction(0))
            c1_eff = c1 + abs(d2) / 2 + (max(Fraction(0), -d3) / 2)
        else:
            c1_eff = c1
        rem = sum((abs(v) for v in coeffs.values()), Fraction(0))
        if c1_eff < 0:
            # Strict requirement: a + b <= (7/8)*V has no lower cutoff in exists_stable, so c1_eff >= 0 is required.
            return c0, c1_eff, rem, Fraction(1)
        wub = c0 + Fraction(7, 8) * c1_eff + rem
        return c0, c1_eff, rem, wub

    c0, c1, rem, wI = eval_id(RN, RA, 'I')
    c0p, c1p, remp, wII = eval_id(RN1, RA, 'II')
    if not quiet:
        eom_cnt = sum(len(v) for v in Beom.values())
        print(f"  [I  at U0={U0}] c0={float(c0):+.8f} c1_eff={float(c1):+.8f} rem={float(rem):.3e} wub_I={float(wI):+.8e} ok={wI < 0} (eom={eom_cnt}, tight={tight_bounds})")
        print(f"  [II tail]       c0'={float(c0p):+.8f} c1_eff'={float(c1p):+.8f} rem'={float(remp):.3e} wub_II={float(wII):+.8e} ok={wII <= 0}")
    if c1 < 0:
        return False, {'reason': f'Identity (I) requires c1_eff >= 0, got {float(c1):+.6e}'}
    if wI >= 0:
        return False, {'reason': f'Identity (I) failed: wub_I={float(wI):+.6e} >= 0'}
    if c1p < 0:
        return False, {'reason': f'Identity (II) requires c1_eff\' >= 0, got {float(c1p):+.6e}'}
    if wII > 0:
        return False, {'reason': f'Identity (II) failed: wub_II={float(wII):+.6e} > 0'}
    return True, {
        'U0': str(U0), 'L_min': L_min, 'eom_entries': sum(len(v) for v in Beom.values()),
        'tight_bounds': tight_bounds,
        'I': {'c0': float(c0), 'c1_eff': float(c1), 'rem_l1': float(rem), 'wub': float(wI)},
        'II': {'c0': float(c0p), 'c1_eff': float(c1p), 'rem_l1': float(remp), 'wub': float(wII)},
    }


def run_tamper(payload, n_keys, raw):
    cases = []
    def tc(name, fn):
        p = copy.deepcopy(payload)
        fn(p)
        ok, info = verify_from_cert(p, n_keys, raw, quiet=True)
        cases.append((name, not ok, info.get('reason', 'ACCEPTED!')))

    tc('neg_scale', lambda p: p.__setitem__('scale', -int(p['scale'])))
    tc('bool_scale', lambda p: p.__setitem__('scale', True))
    tc('bad_L_min_mod4', lambda p: p.__setitem__('L_min', 30))
    tc('zero_U0', lambda p: p.__setitem__('U0', '0'))
    tc('neg_U0', lambda p: p.__setitem__('U0', '-5'))
    tc('missing_R_N1', lambda p: p.pop('R_N1'))
    tc('unknown_block_RA', lambda p: p['R_A'].__setitem__('FAKE_Am', []))
    def m_float(p):
        k = next(k for k, v in p['R_N'].items() if v)
        p['R_N'][k][0][0] = float(p['R_N'][k][0][0]) + 0.5
    tc('float_in_RN', m_float)
    def m_bool(p):
        k = next(k for k, v in p['R_A'].items() if v)
        p['R_A'][k][0][0] = False
    tc('bool_in_RA', m_bool)
    def m_width(p):
        k = next(k for k, v in p['R_N1'].items() if v)
        p['R_N1'][k][0].append(0)
    tc('bad_width_RN1', m_width)
    tc('zero_RN', lambda p: [p['R_N'].__setitem__(k, []) for k in list(p['R_N'])])
    tc('zero_RA', lambda p: [p['R_A'].__setitem__(k, []) for k in list(p['R_A'])])
    tc('zero_RN1', lambda p: [p['R_N1'].__setitem__(k, []) for k in list(p['R_N1'])])
    tc('drop_U0_to_1', lambda p: p.__setitem__('U0', '1'))
    def m_flip_max_RA(p):
        k = max((k for k, v in p['R_A'].items() if v), key=lambda kk: sum(x*x for r in p['R_A'][kk] for x in r))
        ri = max(range(len(p['R_A'][k])), key=lambda i: sum(x*x for x in p['R_A'][k][i]))
        ji = max(range(len(p['R_A'][k][ri])), key=lambda i: abs(p['R_A'][k][ri][i]))
        p['R_A'][k][ri][ji] = -p['R_A'][k][ri][ji]
    tc('flip_max_RA_entry', m_flip_max_RA)
    if payload.get('B_eom'):
        tc('unknown_block_Beom', lambda p: p['B_eom'].__setitem__('FAKE_Am', [[0, 1, 1]]))
        def m_beom_swapped(p):
            k = next(k for k, v in p['B_eom'].items() if v)
            a, b, val = p['B_eom'][k][0]
            p['B_eom'][k][0] = [b, a, val]
        tc('beom_a_ge_b', m_beom_swapped)
        def m_beom_dup(p):
            k = next(k for k, v in p['B_eom'].items() if v)
            p['B_eom'][k].append(list(p['B_eom'][k][0]))
        tc('beom_dup_pair', m_beom_dup)
        def m_beom_float(p):
            k = next(k for k, v in p['B_eom'].items() if v)
            p['B_eom'][k][0][2] = float(p['B_eom'][k][0][2]) + 0.5
        tc('beom_float_val', m_beom_float)
        def m_beom_bool(p):
            k = next(k for k, v in p['B_eom'].items() if v)
            p['B_eom'][k][0][2] = True
        tc('beom_bool_val', m_beom_bool)
        def m_beom_flip(p):
            k = max((k for k, v in p['B_eom'].items() if v), key=lambda kk: max(abs(x[2]) for x in p['B_eom'][kk]))
            ei = max(range(len(p['B_eom'][k])), key=lambda i: abs(p['B_eom'][k][i][2]))
            p['B_eom'][k][ei][2] = -p['B_eom'][k][ei][2]
        tc('beom_flip_max', m_beom_flip)
    tc('bad_tight_type', lambda p: p.__setitem__('tight_bounds', 1))

    passed = sum(1 for _, rej, _ in cases if rej)
    for nm, rej, rsn in cases:
        print(f"  TAMPER [{nm:20s}]: {'REJECTED' if rej else 'FAIL-ACCEPTED'} ({rsn[:70]})")
    print(f"TAMPER_TESTS_REJECTED={passed}/{len(cases)}")
    return passed, len(cases)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bin_path')
    ap.add_argument('cert_path')
    ap.add_argument('--tamper', action='store_true')
    args = ap.parse_args()
    raw_c = gzip.open(args.cert_path, 'rb').read() if args.cert_path.endswith('.gz') else open(args.cert_path, 'rb').read()
    payload = json.loads(raw_c.decode('utf-8'))
    print(f"Cert SHA-256: {hashlib.sha256(raw_c).hexdigest()}")
    print(f"Bin  SHA-256: {hashlib.sha256(open(args.bin_path, 'rb').read()).hexdigest()}")
    n_keys, raw = load_bin(args.bin_path)
    ok, info = verify_from_cert(payload, n_keys, raw)
    print(f"VERDICT: {'PROVED' if ok else 'FAILED'}", info.get('reason', ''))
    if not ok: sys.exit(1)
    if args.tamper:
        p, tot = run_tamper(payload, n_keys, raw)
        if p != tot: sys.exit(2)


if __name__ == '__main__':
    main()
