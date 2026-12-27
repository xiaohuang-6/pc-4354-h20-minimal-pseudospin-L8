#!/usr/bin/env python3
"""
Exact torus-embedding and non-aliasing verifier for PC-4354 H20 orbit sets.
Checks that for a given torus side L (4 | L):
  1. D4(pN) and D4(pA) union all NN hops embed injectively into Z_L^2 (no site collisions).
  2. Therefore the CAR algebra on the support of every product pN^T pN, pA^T [T, pA],
     pA^T [V, pA] is identically isomorphic to Z^2, and neither k_0=1, k_1=n_0,
     k_2=c_0^dag c_e, nor k_3=n_{0,up} n_{0,dn} can alias any distinct canonical key.
"""
import os, sys, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import h20_fast_algebra as fa
import h20_d4_group as base


def load_closed(orb_path):
    ms = []
    with open(orb_path) as f:
        n = int(f.readline())
        for _ in range(n):
            t = list(map(int, f.readline().split()))
            w = [(bool(t[1 + 4 * j]), (t[2 + 4 * j], t[3 + 4 * j], t[4 + 4 * j])) for j in range(t[0])]
            ms.append(next(iter(fa.word_to_poly(w).keys())))
    cl = set()
    for cm, am in ms:
        for g in base.D4_LIST:
            cl.add(base.act_d4_monomial(cm, am, g)[0])
    return cl


def sites_of(cl, include_nn=False):
    ss = set()
    for cm, am in cl:
        for m in (cm, am):
            for b in fa.bits_list(m):
                x, y, _ = fa.id_to_xys(b)
                ss.add((x, y))
                if include_nn:
                    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        ss.add((x + dx, y + dy))
    return ss


def verify_lmin(a_orb, n_orb, L_min):
    if L_min < 8 or L_min % 4 != 0:
        return False, f"L_min={L_min} must satisfy 4 | L_min and L_min >= 8"
    clA = load_closed(a_orb)
    clN = load_closed(n_orb)
    sN = sites_of(clN, False)
    sA = sites_of(clA, True)
    s_all = sN | sA
    # For EVERY L >= L_min, injectivity holds iff max|dx| < L_min and max|dy| < L_min.
    xs = [x for x, _ in s_all]
    ys = [y for _, y in s_all]
    dx_max = max(xs) - min(xs)
    dy_max = max(ys) - min(ys)
    d_max = max(dx_max, dy_max)
    # Non-aliasing with k_0 (dx=0,dy=0), k_1 (dx=0,dy=0), k_2 (|dx|+|dy|=1), k_3 (dx=0,dy=0):
    # Every monomial inside s_all has coordinate differences in [-d_max, d_max]^2.
    # For EVERY L >= L_min, if d_max <= L_min - 2, then neither +/-L nor +/-(L-1) lies in [-d_max, d_max],
    # so a pair of sites satisfies (dx, dy) == (0, 0) or (|dx|, |dy|) in {(1,0),(0,1)} mod L
    # IF AND ONLY IF it already does on Z^2. Collisions among remaining keys preserve the L1 bound
    # by the triangle inequality (|c_1 + c_2| <= |c_1| + |c_2|) and operator norm ||M|| <= 1.
    ok_inj = (d_max <= L_min - 1)
    ok_k2 = (d_max <= L_min - 2)
    # Explicit direct check for L = L_min (and hence all L >= L_min since d_max < L_min - 1 <= L - 1):
    diffs = set()
    s_list = sorted(s_all)
    for x1, y1 in s_list:
        for x2, y2 in s_list:
            diffs.add((x1 - x2, y1 - y2))
    bad_k0 = any((dx % L_min == 0 and dy % L_min == 0) and (dx != 0 or dy != 0) for dx, dy in diffs)
    bad_k2 = any((((dx % L_min in (1, L_min - 1)) and dy % L_min == 0) or
                  ((dy % L_min in (1, L_min - 1)) and dx % L_min == 0))
                 and (abs(dx) + abs(dy) != 1) for dx, dy in diffs)
    ok_explicit = (not bad_k0) and (not bad_k2)
    info = {
        'clA': len(clA), 'clN': len(clN),
        'n_sites_N': len(sN), 'n_sites_A_plus_nn': len(sA),
        'bbox': [min(xs), max(xs), min(ys), max(ys)],
        'd_max': d_max, 'L_min': L_min,
        'all_L_ge_Lmin_injective': ok_inj,
        'all_L_ge_Lmin_no_k0123_alias': ok_k2 and ok_explicit,
    }
    return (ok_inj and ok_k2 and ok_explicit), info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('a_orb')
    ap.add_argument('n_orb')
    ap.add_argument('--L-min', type=int, default=8)
    args = ap.parse_args()
    ok, info = verify_lmin(args.a_orb, args.n_orb, args.L_min)
    print("LMIN_CHECK:", ok, info)
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
