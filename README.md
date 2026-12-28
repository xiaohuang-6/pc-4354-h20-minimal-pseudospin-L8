# PC-4354 (H20): Exact-Rational Minimal Pseudospin for $U \ge 6.293$ on Square Tori with $L \ge 8$

Self-contained exact-rational certification and algebra verification repository for **OpenRSI Physics Commons `PC-4354` block `H20`** (*No hidden on-site pairs: the smallest pseudospin at doping $1/8$*).

## Summary of Results

This is a **partial result** on the strong-coupling regime of `H20`. For the periodic nearest-neighbor square-lattice Hubbard model ($t = 1$, side $L = 4(m+1)$, volume $V = L^2$, half-bandwidth hopping, filling $N_\uparrow = N_\downarrow = \frac{7}{16} V$, i.e. hole doping $1/8$), we certify two exact-rational `MinimalPseudospinFrom(U_0)` certificates proving that **every** ground state satisfies $\left(\sum_x (-1)^{x_1+x_2} c_{x\uparrow} c_{x\downarrow}\right)\psi = 0$ (minimal Yang–Zhang $\eta$-pairing pseudospin) for:

| Certificate | Certified Range | Minimum Torus Side ($L = 4(m+1)$) | Minimum Volume ($V_{\min}$) | Seed Provenance | Exact Rational Verifier | Tamper Suite |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `certs/l15_lean_U6293_from.json.gz` | **$U \ge 6293/1000 = 6.293$** | **$L \ge 8$** ($m_0 = 1$) | **$V \ge 64$** | Seeded from Foundation `Solution.lean` (`a1992a2d`), converted via exact skew-absorption | `VERDICT: PROVED` (`wub_I = -1.19897007e-04`, `wub_II = -3.97269430e-04`) | `22/22` |
| `certs/leanN0_U10_from.json.gz` | **$U \ge 10$** | **$L \ge 8$** ($m_0 = 1$) | **$V \ge 64$** | Separately solved Gram/EOM certificate (cold-start AL-BM + C++ Identity (II) solver, no Lean numerical witness) on the `Solution.lean`-derived `(14, 14)`-centered basis & `minimal_of_no_stable` reduction | `VERDICT: PROVED` (`wub_I = -2.34444246e-02`, `wub_II = -8.73594027e-03`) | `22/22` |

### Comparison with Prior `H20` Results

| Work | Certified Coupling Range | Minimum Side $L_{\min}$ | Minimum Volume $V_{\min}$ | Proof / Checker |
| :--- | :--- | :--- | :--- | :--- |
| Foundation Lean (`hubbard-2d-lean`, `a1992a2d`) | $U \ge 6.293$ | $L \ge 32$ | $1024$ | Lean 4 (`Solution.lean`) |
| Accepted `#8024` (Haoyu Sun) | $0 < U \le 0.36$ ($0.16$ for $L \ge 16$; $0.32$ for $L \ge 24$) | $L \ge 32$ ($16$) | $1024$ ($256$) | Exact-rational Python (no checker) |
| Accepted `#9294` (Feng-Yuan Kuang) | $0 < U \le 0.510$ ($0.485$ at $L \ge 32$; $0.501$ at $L \ge 40$) | $L \ge 52$ ($20$) | $2704$ ($400$) | Exact-rational Python (no checker) |
| **This submission** | **$U \ge 6.293$** (and separately solved **$U \ge 10$** on Lean-derived basis) | **$L \ge 8$** (**4× smaller** than Lean, **6.5× smaller** than `#9294`) | **$64$** (**16× smaller** than Lean) | Standalone exact-rational Python (`Fraction` / big-int), `22/22` tamper |

Combined with accepted `#8024` ($0 < U \le 0.16$ for $L \ge 16$; $0.32$ for $L \ge 24$; $0.36$ for $L \ge 32$) and accepted `#9294` ($0 < U \le 0.510$ for $L \ge 52$; $0.501$ for $L \ge 40$; $0.485$ for $L \ge 32$), the remaining open interval at $L \ge 52$ is $0.510 < U < 6.293$ (at $L \ge 32$: $0.485 < U < 6.293$; at $L = 16$: $0.16 < U < 6.293$; at $L \in \{8, 12\}$: $0 < U < 6.293$).

### Key Contributions

1. **4× smaller minimum torus side ($L_{\min} = 8$, $V_{\min} = 64$)**: Exact torus-embedding and non-aliasing proof (`verify_lmin.py`) showing that `HubbardPartial.minimal_of_no_stable` together with the `(15, 15)`-centered orbit set fits inside `[-3, 3]^2` (diameter $d_{\max} = 6 \le L - 2$), eliminating `Solution.lean`'s 5-bit coordinate-encoding artifact ($L \ge 32$).
2. **$D_4$-center collision discovery**: Rotating the orbit representatives around `(14, 14)` instead of `Solution.lean`'s `actL` fixed point `(15, 15)` collapses 102 of 414 `N0` orbits, 22 of 82 `N1` orbits, and 9 of 38 `A` orbits, costing $+0.0532$ in the `N1` density bound (`0.7723` vs `0.8256`) and $> 0.04$ in `N0` (`0.8318` vs `0.8752+`).
3. **Exact skew-absorption reduction & deterministic C++17 builder**: Absorbing the upper-triangular ($i < j$) skew part of `Solution.lean`'s quadratic form into sparse raw-monomial EOM multipliers $B_{\mathrm{eom}}$ yields a clean symmetric-PSD + skew-EOM certificate checked deterministically by Python arbitrary-precision `Fraction` arithmetic, with zero Lean runtime dependency.
4. **Separately solved `MinimalPseudospinFrom(10)` Gram/EOM certificate**: Bundled `certs/leanN0_U10_from.json.gz` solves the Gram/EOM witness from scratch (cold-start AL-BM + C++ Identity (II) solver, without reusing `Solution.lean`'s numerical witness weights) on the `Solution.lean`-derived `(14, 14)`-centered operator basis (`orbits/lean_A.txt` and `orbits/lean_N0.txt`, whose 29 and 312 words are $D_4$/translation images of `WLAm`/`WLAp` and `WLN0m`/`WLN0p`), still relying on `minimal_of_no_stable`, at $L_{\min} = 8$, alongside an exact-rational pure-Python normal-ordering audit (`audit_bin_vs_python.py`).

## Quick Reproduction

Requires `g++` (C++17 + OpenMP), `python3`, and `numpy` (no solver packages, no Lean installation, no network access).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

`verify.sh` compiles `h20_build_raweom.cpp` into a temporary directory (cleaned automatically on exit), deterministically rebuilds the three normal-ordering algebra tables (verifying 1-thread == 2-thread byte equality), runs `verify_lmin.py` at `--L-min 8`, runs the independent pure-Python normal-ordering audit `audit_bin_vs_python.py`, verifies **both** gzipped exact-rational certificates with `--tamper` (`22/22` rejections each), and emits the canonical `SUMMARY_JSON` line matching `check_output.txt`.

## Directory Layout

- `verify.sh` — end-to-end deterministic verification pipeline (leaves repository clean)
- `check_output.txt` — reference stdout of `verify.sh` (byte-identical across double-run and clean-clone replay)
- `proof.md` — full self-contained mathematical proof, skew-absorption lemma, $D_4$-center ablation, and benchmark tables
- `log.md` — chronological research log including caught bugs and fixes
- `trace/events.jsonl` — sanitized structured trajectory
- `h20_build_raweom.cpp` — deterministic C++17 + OpenMP $D_4$-irrep normal-ordering builder (`eom_mode`: `0`=none, `1`=RAW, `2`=D4-basis)
- `h20_d4_group.py`, `h20_fast_algebra.py` — dependency-free Python $D_4$ group and bitmask fermion-algebra helpers
- `verify_lmin.py` — exact torus-embedding and non-aliasing verifier for $L \ge L_{\min}$
- `audit_bin_vs_python.py` — independent pure-Python normal-ordering audit against binary C++ tables
- `verify_h20_bin.py` — standalone arbitrary-precision `Fraction` certificate verifier with 22 adversarial tamper tests
- `h20_eom_scs.py`, `h20_scs_to_cert.py`, `h20_make_av_bin.py`, `h20_solve_n1_cpp.cpp` — solver pipeline scripts used to generate the separately solved `U0 = 10` Gram/EOM certificate and `N1` ablations (not required by `verify.sh`)
- `orbits/lean_{A,N0,N1}_15.txt` — exact `(15, 15)`-centered orbit representatives (`U0 = 6293/1000`, $L_{\min} = 8$)
- `orbits/lean_{A,N0}.txt` — `(14, 14)`-centered $D_4$/translation images of `Solution.lean`'s `WLAm`/`WLN0m` lists (29 and 312 words; Hermitian conjugates match `WLAp`/`WLN0p`), used for the separately solved `U0 = 10` Gram/EOM certificate ($L_{\min} = 8$) and ablation baseline
- `certs/l15_lean_U6293_from.json.gz` — exact-rational `MinimalPseudospinFrom(6293/1000)` certificate ($L_{\min} = 8$)
- `certs/leanN0_U10_from.json.gz` — separately solved exact-rational `MinimalPseudospinFrom(10)` Gram/EOM certificate on the Lean-derived basis and reduction ($L_{\min} = 8$)
- `data/manifest.json` — SHA-256 digests and sizes of committed repository files

## Credit and License

The `U0 = 6293/1000` certificate (`certs/l15_lean_U6293_from.json.gz`) converts and re-certifies the numerical Gram/EOM witness from OpenRSI Foundation's [`hubbard-2d-lean`](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin/Solution.lean) (commit `a1992a2d6795ab26172d34e8d69c8484cf523824`), and relies on its `minimal_of_no_stable` reduction. The `U0 = 10` certificate (`certs/leanN0_U10_from.json.gz`) is a separately solved Gram/EOM certificate (cold-start AL-BM + C++ Identity (II) solver, without reusing `Solution.lean`'s numerical witness weights) on the same `Solution.lean`-derived operator basis (all 29 words in `orbits/lean_A.txt` and all 312 in `orbits/lean_N0.txt` are $D_4$/translation images of `WLAm`/`WLAp` and `WLN0m`/`WLN0p`) and still relies on `minimal_of_no_stable`. Text and data are shared under CC BY 4.0; code under Apache-2.0.
