#!/usr/bin/env python3
"""
Helper connecting h20_albm_cpp (Identity I) and h20_solve_n1_cpp (Identity II)
to verify_h20_bin.py for MinimalPseudospinFrom(U0) certificates.

Subcommands:
  extract-av <bin_path> <cert_I.json[.gz]> <av_vec.bin>
      Computes exact d(A_V / 2) from R_A in cert_I and writes n_keys float64s.
  merge-from <cert_I.json[.gz]> <rn1.json> <out_from.json.gz> [--U0 STR] [--L-min INT]
      Combines (R_N, R_A) from cert_I with R_N1 from h20_solve_n1_cpp into a
      gzipped MinimalPseudospinFrom(U0) certificate for verify_h20_bin.py.
"""
import sys, os, json, gzip, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_h20_bin as vb


def read_json_any(path):
    if path.endswith('.gz'):
        with gzip.open(path, 'rt', encoding='utf-8') as f:
            return json.load(f)
    with open(path, 'rt', encoding='utf-8') as f:
        return json.load(f)


def cmd_extract_av(args):
    n_keys, raw = vb.load_bin(args.bin_path)
    cI = read_json_any(args.cert_I)
    sc = float(cI['scale'])
    sc2 = sc * sc
    R_A = cI['R_A'] if 'R_A' in cI else {k: v for k, v in cI['R_map'].items() if '_A' in k}
    av = np.zeros(n_keys, dtype=np.float64)
    for (nm, kind), (k, arr) in sorted(raw.items()):
        if kind != 2 or k == 0 or len(arr) == 0:
            continue
        if nm not in R_A or not R_A[nm]:
            continue
        R = np.array(R_A[nm], dtype=np.float64) / sc
        Q = R.T @ R
        # c2 = 2 * coeff(A_V); we need (1/2) * coeff(A_V) = 0.25 * c2, times 2 off-diag!
        a = arr[:, 0]; b = arr[:, 1]; kid = arr[:, 2]; c2 = arr[:, 3].astype(np.float64)
        fac = np.where(a == b, 0.25, 0.5)
        np.add.at(av, kid, fac * c2 * Q[a, b])
    if cI.get('B_eom'):
        for nm, entries in cI['B_eom'].items():
            if (nm, 4) not in raw or not entries:
                continue
            bmap = {(int(a), int(b)): float(v) / sc2 for a, b, v in entries}
            _, arr = raw[(nm, 4)]
            for a, b, kid, c2 in arr:
                bv = bmap.get((int(a), int(b)), 0.0)
                if bv:
                    av[int(kid)] += 0.5 * bv * float(c2)
    av.tofile(args.out_av)
    print(f"Wrote {args.out_av}: n_keys={n_keys}, c0'={av[0]:+.6f}, c1'={0.5*av[1]:+.6f}, rem'={np.sum(np.abs(av[2:])):.4e}")


def cmd_merge_from(args):
    cI = read_json_any(args.cert_I)
    rn1 = read_json_any(args.rn1_json)
    if 'R_N' in cI and 'R_A' in cI:
        R_N, R_A = cI['R_N'], cI['R_A']
    else:
        R_map = cI['R_map']
        R_N = {k: v for k, v in R_map.items() if '_N' in k}
        R_A = {k: v for k, v in R_map.items() if '_A' in k}
    U0_s = args.U0 if args.U0 is not None else str(cI.get('U0', cI.get('U')))
    L_min = args.L_min if args.L_min is not None else int(cI['L_min'])
    payload = {
        'claim': f'MinimalPseudospinFrom({U0_s})',
        'U0': U0_s,
        'L_min': L_min,
        'scale': int(cI['scale']),
        'tight_bounds': bool(cI.get('tight_bounds', False)),
        'bin': cI.get('bin', ''),
        'R_N': R_N,
        'R_A': R_A,
        'R_N1': rn1,
    }
    if cI.get('B_eom'):
        payload['B_eom'] = cI['B_eom']
    with gzip.open(args.out_from, 'wt', encoding='utf-8') as f:
        json.dump(payload, f)
    print(f"Merged -> {args.out_from} ({os.path.getsize(args.out_from)} bytes)")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    p1 = sub.add_parser('extract-av')
    p1.add_argument('bin_path'); p1.add_argument('cert_I'); p1.add_argument('out_av')
    p2 = sub.add_parser('merge-from')
    p2.add_argument('cert_I'); p2.add_argument('rn1_json'); p2.add_argument('out_from')
    p2.add_argument('--U0', default=None); p2.add_argument('--L-min', type=int, default=None)
    args = ap.parse_args()
    if args.cmd == 'extract-av': cmd_extract_av(args)
    else: cmd_merge_from(args)


if __name__ == '__main__':
    main()
