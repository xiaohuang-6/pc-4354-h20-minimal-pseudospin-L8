#!/usr/bin/env python3
"""Exact convex SCS solver for A_eom (kind=3,4) + tight bounds (|t|<=n/2, 0<=d<=n/2) on a .bin file.
Uses SCS lower-triangular column-major PSD cone layout (i >= j)."""
import sys, os, struct, math, time, argparse
_extra_pkgs = os.environ.get('H20_SDP_PKGS')
if _extra_pkgs:
    sys.path.insert(0, _extra_pkgs)
import numpy as np
import scipy.sparse as sp
import scs


def load_bin(path):
    with open(path, 'rb') as f:
        nk, nb = struct.unpack('<ii', f.read(8))
        raw = {}
        for _ in range(nb):
            nl, = struct.unpack('<i', f.read(4))
            nm = f.read(nl).decode()
            k, kind, nt = struct.unpack('<iiq', f.read(16))
            arr = np.frombuffer(f.read(nt * 16), dtype=np.int32).reshape(nt, 4).copy() if nt else np.zeros((0, 4), dtype=np.int32)
            raw[(nm, kind)] = (k, arr)
    return nk, raw


def solve_scs_eom(bin_path, U_val, use_eom=False, use_tight=False, max_iters=15000, eps=1e-4,
                  verbose=False, solver='qdldl', save_npz=None, eom_a_lt=None, eom_max_nnz=None,
                  eom_filter_base=False, eom_max_per_blk=None, rho_x=1e-6, scale=0.1):
    t0 = time.time()
    nk, raw = load_bin(bin_path)
    n_names = sorted(nm for nm, kind in raw if kind == 0)
    a_names = sorted(nm for nm, kind in raw if kind == 1)

    nv = nk - 1
    c = np.zeros(nv)
    c[0] = 2.0  # kid=1 -> col 0 (2*x[0] = n)

    base_keys = None
    if eom_filter_base:
        base_keys = {0, 1}
        for nm in n_names:
            if len(raw[(nm, 0)][1]): base_keys.update(raw[(nm, 0)][1][:, 2].tolist())
        for nm in a_names:
            for kd in (1, 2):
                if (nm, kd) in raw and len(raw[(nm, kd)][1]): base_keys.update(raw[(nm, kd)][1][:, 2].tolist())

    rows, cols, vals, b_list = [], [], [], []
    r0 = 0
    cone_z = 0
    eom_pairs = []
    if use_eom:
        for nm in a_names:
            mp = {}
            if (nm, 3) in raw:
                for a, b, kid, c2 in raw[(nm, 3)][1]:
                    if a < b and (eom_a_lt is None or a < eom_a_lt):
                        d = mp.setdefault((int(a), int(b)), {})
                        d[int(kid)] = d.get(int(kid), 0.0) + float(c2)
            if (nm, 4) in raw:
                for a, b, kid, c2 in raw[(nm, 4)][1]:
                    if a < b and (eom_a_lt is None or a < eom_a_lt):
                        d = mp.setdefault((int(a), int(b)), {})
                        d[int(kid)] = d.get(int(kid), 0.0) + 0.5 * U_val * float(c2)
            added = 0
            for (a, b), d in sorted(mp.items()):
                if eom_max_per_blk is not None and added >= eom_max_per_blk: break
                nz = [(k, v) for k, v in d.items() if abs(v) > 1e-13]
                if not nz: continue
                if eom_max_nnz is not None and len(nz) > eom_max_nnz: continue
                if base_keys is not None and not all(k in base_keys for k, _ in nz): continue
                rhs = 0.0
                for k, v in nz:
                    if k == 0: rhs -= v
                    else: rows.append(r0); cols.append(k - 1); vals.append(v)
                b_list.append(rhs); r0 += 1; cone_z += 1; added += 1
                eom_pairs.append((nm, int(a), int(b)))

    cone_l = 0
    if use_tight:
        for cc, vv in [([0, 1], [-1.0, 1.0]), ([0, 1], [-1.0, -1.0]), ([2], [1.0]), ([0, 2], [-1.0, -1.0])]:
            for col, val in zip(cc, vv): rows.append(r0); cols.append(col); vals.append(val)
            b_list.append(0.0); r0 += 1
        cone_l = 4

    sq2 = math.sqrt(2.0)
    cone_s = []
    # SCS lower-triangular column-major: i >= j, off = j * k - j * (j - 1) // 2 + (i - j)
    for nm in n_names:
        k, arr = raw[(nm, 0)]
        dim_s = k * (k + 1) // 2
        b_blk = np.zeros(dim_s)
        for a, b, kid, c2 in arr:
            ii, jj = (int(a), int(b)) if a >= b else (int(b), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            sc = 1.0 if ii == jj else sq2
            v = float(c2) * sc
            if kid == 0: b_blk[off] += v
            else: rows.append(r0 + off); cols.append(int(kid) - 1); vals.append(-v)
        b_list.extend(b_blk.tolist()); cone_s.append(k); r0 += dim_s
    for nm in a_names:
        k, arrT = raw[(nm, 1)]
        _, arrV = raw[(nm, 2)]
        if len(arrT) == 0 and len(arrV) == 0:
            continue
        dim_s = k * (k + 1) // 2
        b_blk = np.zeros(dim_s)
        for a, b, kid, c2 in arrT:
            ii, jj = (int(a), int(b)) if a >= b else (int(b), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            sc = 1.0 if ii == jj else sq2
            v = float(c2) * sc
            if kid == 0: b_blk[off] += v
            else: rows.append(r0 + off); cols.append(int(kid) - 1); vals.append(-v)
        for a, b, kid, c2 in arrV:
            ii, jj = (int(a), int(b)) if a >= b else (int(b), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            sc = 1.0 if ii == jj else sq2
            v = 0.5 * U_val * float(c2) * sc
            if kid == 0: b_blk[off] += v
            else: rows.append(r0 + off); cols.append(int(kid) - 1); vals.append(-v)
        b_list.extend(b_blk.tolist()); cone_s.append(k); r0 += dim_s

    A = sp.csc_matrix((vals, (rows, cols)), shape=(r0, nv))
    b = np.array(b_list, dtype=np.float64)
    cone = {'z': cone_z, 'l': cone_l, 's': cone_s}
    ls = scs.LinearSolver.QDLDL if solver == 'qdldl' else scs.LinearSolver.CPU_INDIRECT
    print(f"[SCS-START] {bin_path} U={U_val:.4f} eom={int(use_eom)} tight={int(use_tight)} solver={solver} "
          f"nv={nv} eqs={cone_z} rows={r0} nnz={len(vals)} s={cone_s}", flush=True)
    sol = scs.solve({'A': A, 'b': b, 'c': c}, cone, linear_solver=ls,
                    max_iters=max_iters, eps_abs=eps, eps_rel=eps, verbose=verbose,
                    acceleration_lookback=20, rho_x=rho_x, scale=scale)
    x = sol['x']; y = sol['y']
    n_min = 2.0 * float(x[0])
    # Dual decomposition (N, T, V)
    c0_N = c0_T = c0_V = 0.0
    pos = cone_z + cone_l
    for nm in n_names:
        k, arr = raw[(nm, 0)]
        ds = k * (k + 1) // 2; yb = y[pos:pos + ds]; pos += ds
        for a, b_, kid, c2 in arr:
            if kid != 0: continue
            ii, jj = (int(a), int(b_)) if a >= b_ else (int(b_), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            c0_N += float(yb[off]) * (1.0 if ii == jj else sq2) * float(c2)
    for nm in a_names:
        k, arrT = raw[(nm, 1)]; _, arrV = raw[(nm, 2)]
        if len(arrT) == 0 and len(arrV) == 0:
            continue
        ds = k * (k + 1) // 2; yb = y[pos:pos + ds]; pos += ds
        for a, b_, kid, c2 in arrT:
            if kid != 0: continue
            ii, jj = (int(a), int(b_)) if a >= b_ else (int(b_), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            c0_T += float(yb[off]) * (1.0 if ii == jj else sq2) * float(c2)
        for a, b_, kid, c2 in arrV:
            if kid != 0: continue
            ii, jj = (int(a), int(b_)) if a >= b_ else (int(b_), int(a))
            off = jj * k - (jj * (jj - 1)) // 2 + (ii - jj)
            c0_V += float(yb[off]) * (1.0 if ii == jj else sq2) * 0.5 * U_val * float(c2)
    info = sol['info']
    dt = time.time() - t0
    print(f"[SCS] {bin_path} U={U_val:.4f} eom={int(use_eom)} tight={int(use_tight)}: "
          f"eqs={cone_z} n_min={n_min:.6f} [{info['status']}] it={info['iter']} ({dt:.1f}s)", flush=True)
    print(f"  DUAL c0: N={c0_N:+.4f} T={c0_T:+.4f} V={c0_V:+.4f} sum={c0_N+c0_T+c0_V:+.4f}", flush=True)
    if save_npz:
        np.savez_compressed(save_npz, x=x, y=y, U=U_val, n_min=n_min, cone_z=cone_z, cone_l=cone_l,
                            cone_s=np.array(cone_s),
                            eom_names=np.array([p[0] for p in eom_pairs]),
                            eom_ab=np.array([[p[1], p[2]] for p in eom_pairs], dtype=np.int32) if eom_pairs else np.zeros((0, 2), dtype=np.int32))
        print(f"  Saved {save_npz}", flush=True)
    return n_min


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bin_path')
    ap.add_argument('--U', default='6.293')
    ap.add_argument('--eom', type=int, default=0)
    ap.add_argument('--tight', type=int, default=0)
    ap.add_argument('--max-iters', type=int, default=10000)
    ap.add_argument('--eps', type=float, default=1e-4)
    ap.add_argument('--verbose', type=int, default=0)
    ap.add_argument('--solver', choices=['qdldl', 'indirect'], default='qdldl')
    ap.add_argument('--save-npz', default=None)
    ap.add_argument('--eom-a-lt', type=int, default=None)
    ap.add_argument('--eom-max-nnz', type=int, default=None)
    ap.add_argument('--eom-max-per-blk', type=int, default=None)
    ap.add_argument('--eom-filter-base', action='store_true')
    ap.add_argument('--rho-x', type=float, default=1e-6)
    ap.add_argument('--scale', type=float, default=0.1)
    args = ap.parse_args()
    for u in args.U.split(','):
        sn = args.save_npz.replace('{U}', u) if (args.save_npz and '{U}' in args.save_npz) else args.save_npz
        solve_scs_eom(args.bin_path, float(u), bool(args.eom), bool(args.tight),
                      args.max_iters, args.eps, bool(args.verbose), args.solver, sn,
                      args.eom_a_lt, args.eom_max_nnz, args.eom_filter_base, args.eom_max_per_blk,
                      args.rho_x, args.scale)


if __name__ == '__main__':
    main()
