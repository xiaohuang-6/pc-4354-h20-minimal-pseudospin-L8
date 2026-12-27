#!/usr/bin/env python3
"""
Convert an SCS dual solution (.npz saved by h20_eom_scs.py) directly into:
  1. Exact float warm-start factors (Q_N, Q_A, B_eom) matching the .bin ordering.
  2. Exact integer JSON certificate (for verify_h20_bin.py) AND/OR binary warm-start
     file for h20_albm_fast / h20_solve_ii_eom.
Also checks the exact dual residual of (Q_N, Q_A, B_eom) right away!
"""
import sys, struct, math, json, argparse
import numpy as np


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


def extract_dual(bin_path, npz_path, U_val, use_eom=True, max_rank_n=None, max_rank_a=None):
    nk, raw = load_bin(bin_path)
    n_names = sorted(nm for nm, kind in raw if kind == 0)
    a_names = sorted(nm for nm, kind in raw if kind == 1)
    d = np.load(npz_path)
    y = d['y']
    cone_z = int(d['cone_z'])
    cone_l = int(d['cone_l'])
    sq2 = math.sqrt(2.0)

    # Reconstruct exact order of EOM pairs from h20_eom_scs.py (note sign: B_eom = -y[:cone_z]!)
    B_eom = {}
    if use_eom and cone_z > 0:
        if 'eom_names' in d and 'eom_ab' in d:
            enms = d['eom_names']; eab = d['eom_ab']
            assert len(enms) == cone_z and len(eab) == cone_z
            for zi in range(cone_z):
                nm = str(enms[zi]); a, b = int(eab[zi, 0]), int(eab[zi, 1])
                B_eom.setdefault(nm, []).append((a, b, -float(y[zi])))
        else:
            zi = 0
            for nm in a_names:
                mp = {}
                if (nm, 3) in raw:
                    for a, b, kid, c2 in raw[(nm, 3)][1]:
                        if a < b:
                            dd = mp.setdefault((int(a), int(b)), {})
                            dd[int(kid)] = dd.get(int(kid), 0.0) + float(c2)
                if (nm, 4) in raw:
                    for a, b, kid, c2 in raw[(nm, 4)][1]:
                        if a < b:
                            dd = mp.setdefault((int(a), int(b)), {})
                            dd[int(kid)] = dd.get(int(kid), 0.0) + 0.5 * U_val * float(c2)
                pairs = []
                for (a, b), dd in sorted(mp.items()):
                    nz = [(k, v) for k, v in dd.items() if abs(v) > 1e-13]
                    if not nz:
                        continue
                    bv = -float(y[zi])  # sign fixed from KKT A^T y + c = 0!
                    zi += 1
                    pairs.append((a, b, bv))
                if pairs:
                    B_eom[nm] = pairs
            assert zi == cone_z, f"cone_z mismatch: {zi} vs {cone_z}"

    def unpack_Q(yb, k):
        Q = np.zeros((k, k))
        idx = 0
        for j in range(k):
            Q[j, j] = yb[idx]; idx += 1
            for i in range(j + 1, k):
                v = yb[idx] / sq2; idx += 1
                Q[i, j] = Q[j, i] = v
        return 0.5 * (Q + Q.T)

    def factor_Q(Q, max_r=None):
        ev, evec = np.linalg.eigh(Q)
        ev = np.maximum(ev, 0.0)
        if max_r is not None and len(ev) > max_r:
            ev = ev[-max_r:]; evec = evec[:, -max_r:]
        keep = ev > 1e-12 * max(1.0, float(np.max(ev)))
        if not np.any(keep):
            return np.zeros((0, Q.shape[0]))
        return (np.sqrt(ev[keep])[:, None] * evec[:, keep].T)  # (r x k)

    pos = cone_z + cone_l
    R_N, R_A = {}, {}
    for nm in n_names:
        k = raw[(nm, 0)][0]
        ds = k * (k + 1) // 2
        Q = unpack_Q(y[pos:pos + ds], k); pos += ds
        R_N[nm] = factor_Q(Q, max_rank_n)
    for nm in a_names:
        k = raw[(nm, 1)][0]
        if len(raw[(nm, 1)][1]) == 0 and len(raw[(nm, 2)][1]) == 0:
            continue
        ds = k * (k + 1) // 2
        Q = unpack_Q(y[pos:pos + ds], k); pos += ds
        R_A[nm] = factor_Q(Q, max_rank_a)
    assert pos == len(y), f"pos mismatch: {pos} vs {len(y)}"

    # Evaluate exact residual delta (in float64) across all keys, matching verify_h20_bin.py & h20_eom_scs.py:
    # h20_eom_scs.py uses raw c2 (NOT 0.5*c2!) for N/A_T and 0.5*U*c2 for A_V, and 2*offdiag!
    delta = np.zeros(nk)
    for nm, R in R_N.items():
        if R.shape[0] == 0: continue
        Q = R.T @ R
        for a, b, kid, c2 in raw[(nm, 0)][1]:
            fac = 1.0 if a == b else 2.0
            delta[int(kid)] += fac * float(c2) * Q[int(a), int(b)]
    for nm, R in R_A.items():
        if R.shape[0] == 0: continue
        Q = R.T @ R
        for a, b, kid, c2 in raw[(nm, 1)][1]:
            fac = 1.0 if a == b else 2.0
            delta[int(kid)] += fac * float(c2) * Q[int(a), int(b)]
        for a, b, kid, c2 in raw[(nm, 2)][1]:
            fac = 1.0 if a == b else 2.0
            delta[int(kid)] += 0.5 * U_val * fac * float(c2) * Q[int(a), int(b)]
    for nm, pairs in B_eom.items():
        bmap = {(a, b): v for a, b, v in pairs}
        for a, b, kid, c2 in raw[(nm, 3)][1]:
            bv = bmap.get((int(a), int(b)), 0.0)
            if bv: delta[int(kid)] += float(c2) * bv
        for a, b, kid, c2 in raw[(nm, 4)][1]:
            bv = bmap.get((int(a), int(b)), 0.0)
            if bv: delta[int(kid)] += 0.5 * U_val * float(c2) * bv

    c0 = float(delta[0])
    c1 = 0.5 * float(delta[1])
    rem = float(np.sum(np.abs(delta[2:])))
    wub = (c0 + 0.875 * c1 + rem) / max(c1, 1e-12)
    print(f"Extracted dual from {npz_path} (U={U_val}):")
    print(f"  c0={c0:+.8f} c1={c1:+.8f} rem={rem:.3e} wub/c1={wub:+.6f} (n_min_cert={0.875-wub:.6f})")
    print(f"  ranks N: { {k: v.shape[0] for k, v in R_N.items()} }")
    print(f"  ranks A: { {k: v.shape[0] for k, v in R_A.items()} }")
    return R_N, R_A, B_eom, c0, c1, rem, wub


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('bin_path')
    ap.add_argument('npz_path')
    ap.add_argument('--U', type=float, required=True)
    ap.add_argument('--eom', type=int, default=1)
    ap.add_argument('--scale', type=int, default=10**8)
    ap.add_argument('--L-min', type=int, default=8)
    ap.add_argument('--out-json', default=None)
    ap.add_argument('--out-warm', default=None)
    ap.add_argument('--save-i-only', action='store_true')
    args = ap.parse_args()
    R_N, R_A, B_eom, c0, c1, rem, wub = extract_dual(args.bin_path, args.npz_path, args.U, bool(args.eom))
    if args.out_warm:
        import struct
        nk, raw = load_bin(args.bin_path)
        entries = []
        for nm, R in sorted(R_N.items()):
            entries.append((nm, 0, (math.sqrt(2.0) * R.T).astype(np.float64)))
        for nm, R in sorted(R_A.items()):
            entries.append((nm, 1, (math.sqrt(2.0) * R.T).astype(np.float64)))
        for nm, pairs in sorted(B_eom.items()):
            entries.append((nm, 2, np.array([v for _, _, v in pairs], dtype=np.float64)))
        d = np.load(args.npz_path)
        xw = np.zeros(nk, dtype=np.float64)
        x = d['x']
        xw[1] = 2.0 * float(x[0])
        if len(x) >= nk - 1:
            xw[2:] = np.clip(x[1:nk - 1], -1.0, 1.0)
        with open(args.out_warm, 'wb') as f:
            f.write(struct.pack('<i', len(entries)))
            for nm, kind, arr in entries:
                nb = nm.encode()
                f.write(struct.pack('<i', len(nb))); f.write(nb)
                if kind == 2:
                    f.write(struct.pack('<iii', kind, len(arr), 1))
                else:
                    f.write(struct.pack('<iii', kind, arr.shape[0], arr.shape[1]))
                if arr.size:
                    f.write(np.ascontiguousarray(arr, dtype=np.float64).tobytes())
            f.write(struct.pack('<i', nk))
            f.write(xw.tobytes())
        print(f"Wrote warm -> {args.out_warm} ({len(entries)} blocks, x_n={xw[1]:.5f})")
    if args.out_json:
        # verify_h20_bin.py divides Q terms by 2*sc^2 and B terms by sc^2 (2*B/(2*sc^2)),
        # while h20_eom_scs.py has Q*c2 + B*c2; so scale B by 0.5 to match 0.5*(Q*c2 + B*c2)!
        sc = args.scale; sc2 = sc * sc
        payload = {
            'U0': str(args.U), 'L_min': args.L_min, 'scale': sc,
            'tight_bounds': False,
            'R_N': {nm: np.rint(R * sc).astype(np.int64).tolist() for nm, R in R_N.items() if R.shape[0] > 0},
            'R_A': {nm: np.rint(R * sc).astype(np.int64).tolist() for nm, R in R_A.items() if R.shape[0] > 0},
            'R_N1': {},
            'B_eom': {nm: [[a, b, int(round(0.5 * bv * sc2))] for a, b, bv in pairs if int(round(0.5 * bv * sc2)) != 0]
                      for nm, pairs in B_eom.items()},
        }
        with open(args.out_json, 'w') as f:
            json.dump(payload, f)
        print(f"Wrote {args.out_json}")


if __name__ == '__main__':
    main()
