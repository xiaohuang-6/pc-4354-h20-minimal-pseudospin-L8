# Proof and Verification Report: PC-4354 (H20) — Minimal Pseudospin for $U \ge 6.293$ on Square Tori with $L \ge 8$

## 1. Problem Setup and Reduction to One-Electron Stability

Consider the periodic nearest-neighbor square-lattice Hubbard model on the torus $\Lambda_L = \mathbb{Z}_L^2$ with $L = 4(m+1)$ ($m \ge 1$), volume $V = L^2$, hopping $t = 1$, and repulsion $U > 0$:

$$
H(U) = T + U W, \qquad T = -\sum_{\langle x,y\rangle,\sigma} c_{x\sigma}^\dagger c_{y\sigma}, \qquad W = \sum_{x\in\Lambda_L} n_{x\uparrow} n_{x\downarrow},
$$

where $n_{x\sigma} = c_{x\sigma}^\dagger c_{x\sigma}$ and $N = \sum_{x,\sigma} n_{x\sigma}$. Let $K = \sum_{x\in\Lambda_L} (-1)^{x_1+x_2} c_{x\uparrow} c_{x\downarrow}$ be the Yang–Zhang $\eta$-pairing lowering operator. Block **H20** asks whether every ground state $\psi$ in the $1/8$-doped balanced sector $N_\uparrow = N_\downarrow = \frac{7}{16} V$ (so $N = \frac{7}{8} V$) satisfies $\|K\psi\|^2 = 0$ (equivalently minimal pseudospin).

By `HubbardPartial.minimal_of_no_stable` in OpenRSI Foundation's [`hubbard-2d-lean`](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/blob/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin/Solution.lean) (lines 1583–1588, commit `a1992a2d`), for **any** integer $m_0 \ge 0$, `MinimalPseudospinAt U` holds with threshold $m_0$ whenever no *one-electron-stable* eigenstate $v$ exists for any $m \ge m_0$: namely, a normalized eigenstate $v$ of $H(U)$ in some sector $(a, b)$ with total particle number $a + b \le \frac{7}{8} V$ such that adding or removing one electron of either spin raises $H_p(U) := H(U) - \frac{U}{2} N = T + \frac{U}{2}(2W - N)$ by at least $0$:

$$
\langle \psi v, (H_p(U) - E_p)\,\psi v \rangle = \langle v, \psi^T [H_p(U), \psi] v \rangle \ge 0
$$

for every real operator $\psi$ in the span of charge-$-1$ words (removing one electron) or charge-$+1$ words (adding one electron). Note that `minimal_of_no_stable` itself imposes **no** lower bound $m \ge 7$ ($L \ge 32$).

Let $\mathcal{L}_o$ denote the normalized average over all $V$ lattice translations, the $8$ elements of the square point group $D_4$, spin flip ($\uparrow \leftrightarrow \downarrow$), and matrix transposition ($A \mapsto A^T$):

$$
\omega(M) := \frac{1}{32 V} \sum_{x \in \Lambda_L} \sum_{g \in D_4} \sum_{s \in \{0,1\}} \sum_{\tau \in \{0,1\}} \langle v, \mathcal{T}_{x,g,s}(M^\tau)\, v \rangle.
$$

Because $H_p(U)$ is real symmetric ($H_p^T = H_p$) and commutes with translations, $D_4$, and spin flip, $\omega$ satisfies:

1. **Normalization and density**: $\omega(1) = 1$ and $\omega(n_{0\uparrow}) = \omega(n_{0\downarrow}) = n/2$, where $n := (a + b)/V \le \frac{7}{8}$.
2. **Contraction bound**: For every normal-ordered monomial $M$ of distinct creation/annihilation modes on $\Lambda_L$, $\|M\| \le 1$, hence $|\omega(M)| \le 1$.
3. **Positivity (Gram forms)**: For any real integer factor matrix $R$ acting on a $D_4$-irrep vector of charge-$\pm 1$ operators $r$, the symmetric Gram matrix $Q = R^T R \succeq 0$ gives
   $$\sum_{a,b} Q_{ab}\,\omega(r_a^T r_b) \ge 0, \qquad \sum_{a,b} Q_{ab}\,\omega\!\left(r_a^T [H_p(U), r_b]\right) \ge 0.$$
   Writing $H_p(U) = T + \frac{U}{2}(2W - N)$ separates the second form linearly in $U$ into $A_T + \frac{U}{2} A_V$, where $A_T$ comes from $[T, \cdot]$ and $A_V$ comes from $2[W - N/2, \cdot]$.
4. **Exact equations of motion (EOM)**: Since $v$ is an eigenstate of $H_p(U)$, $\langle v, [H_p(U), M] v \rangle = 0$ identically for **every** operator $M$ and **every** $U$. In particular, for any skew-symmetric multiplier table $B_{ab} = -B_{ba}$ ($a < b$),
   $$E_T(B) + \frac{U}{2} E_V(B) := \sum_{a < b} B_{ab}\,\omega\!\left(r_a^T [H_p(U), r_b] - r_b^T [H_p(U), r_a]\right) = 0$$
   identically for every $U \in \mathbb{R}$: by transposition invariance $\omega(M^T) = \omega(M)$ and symmetry $H_p^T = H_p$, we have $\omega(r_b^T H_p r_a) = \omega(r_a^T H_p r_b)$ and $\omega(r_b^T r_a) = \omega(r_a^T r_b)$, while the eigenstate condition $H_p v = E_p v$ (together with symmetry invariance of $H_p$) yields $\omega(r_a^T r_b H_p) = E_p \omega(r_a^T r_b)$ and $\omega(r_b^T r_a H_p) = E_p \omega(r_b^T r_a)$. Hence $\omega(r_a^T [H_p, r_b]) = \omega(r_a^T H_p r_b) - E_p \omega(r_a^T r_b)$ is symmetric in $(a, b)$, and its antisymmetric part vanishes identically on every eigenstate of $H_p(U)$.

---

## 2. Exact Certificates for All $U \ge U_0$ (`MinimalPseudospinFrom`)

Each certificate stores exact integer factor matrices $(R_N, R_A, R_{N1})$, optional exact integer skew-symmetric multipliers $B_{\mathrm{eom}}$ (on strictly upper-triangular pairs $a < b$), a positive integer `scale`, a rational `U0`, and `L_min` ($4 \mid L_{\min}$, $L_{\min} \ge 8$).

Define the two exact identities evaluated over arbitrary-precision Python `Fraction` arithmetic (denominator $2 \cdot \mathrm{scale}^2$):

- **Identity (I) at $U = U_0$:**
  $$\sum_b \operatorname{Tr}\!\left(R_{N,b}^T R_{N,b}\, N_b\right) + \sum_b \operatorname{Tr}\!\left(R_{A,b}^T R_{A,b}\,(A_{T,b} + \tfrac{U_0}{2} A_{V,b})\right) + E_T(B) + \tfrac{U_0}{2} E_V(B) = c_0 + c_1 n + \sum_{k \ge 2} r_k\,\omega(k),$$
  with certified upper bound $w_{\mathrm{I}} := c_0 + \frac{7}{8} c_1 + \sum_{k \ge 2} |r_k| < 0$ and $c_1 \ge 0$.

- **Identity (II) (high-$U$ tail):**
  $$\sum_b \operatorname{Tr}\!\left(R_{N1,b}^T R_{N1,b}\, N_b\right) + \sum_b \operatorname{Tr}\!\left(R_{A,b}^T R_{A,b}\,(\tfrac{1}{2} A_{V,b})\right) + \tfrac{1}{2} E_V(B) = c_0' + c_1' n + \sum_{k \ge 2} r_k'\,\omega(k),$$
  with certified upper bound $w_{\mathrm{II}} := c_0' + \frac{7}{8} c_1' + \sum_{k \ge 2} |r_k'| \le 0$ and $c_1' \ge 0$.

**Theorem 1 (All-$U \ge U_0$ contradiction).** For every $U \ge U_0$ and every torus side $L = 4(m+1) \ge L_{\min}$ satisfying the embedding condition of Theorem 2, add $(U - U_0)$ times Identity (II) to Identity (I). On any one-electron-stable eigenstate $v$ of $H(U)$ with $n \le \frac{7}{8}$:
- The left-hand side equals $\operatorname{Tr}(R_N^T R_N N) + (U - U_0)\operatorname{Tr}(R_{N1}^T R_{N1} N) + \operatorname{Tr}(R_A^T R_A (A_T + \frac{U}{2} A_V)) + (E_T(B) + \frac{U}{2} E_V(B)) \ge 0$ (since $R^T R \succeq 0$, $U - U_0 \ge 0$, and $E_T(B) + \frac{U}{2} E_V(B) = 0$).
- The right-hand side is bounded above by $(c_0 + (U - U_0)c_0') + (c_1 + (U - U_0)c_1') n + \sum_{k\ge 2} |r_k + (U - U_0) r_k'| \le w_{\mathrm{I}} + (U - U_0) w_{\mathrm{II}} < 0$ (using $c_1, c_1' \ge 0$, $n \le \frac{7}{8}$, $|\omega(k)| \le 1$, the triangle inequality, $w_{\mathrm{I}} < 0$, and $w_{\mathrm{II}} \le 0$).

Contradiction. By `minimal_of_no_stable`, every ground state at doping $1/8$ has $\|K\psi\|^2 = 0$ for all $U \ge U_0$ and all $L = 4(m+1) \ge L_{\min}$. $\square$

*Note on `tight_bounds`*: Both bundled certificates use `tight_bounds = false`, so only the two fixed keys `kid=0` ($1$) and `kid=1` ($n_{0\uparrow}$, with $c_1 = \text{coeffs}[1]/2$) enter the linear part, and **all** other canonical keys (including $t$ and $d$) are bounded crudely in $\ell_1$.

---

## 3. Reducing $L_{\min}$ from $32$ to $8$ ($16\times$ Smaller Minimum Volume)

In `Solution.lean` (lines 2002, 2180, 14415), the hypothesis `h32 : 32 ≤ side m` ($m_0 = 7$) arises solely from packing coordinates into 5 bits (`32 * u + v` with `intL` restricting $u, v \in [1, 30]$) and proving injectivity of `mdg_inj` over that padded box.

**Theorem 2 (Exact torus-embedding and non-aliasing at $L_{\min} = 8$).** Let $\mathcal{S}_N$ be the set of lattice sites occurring in $D_4(\mathcal{W}_N)$, let $\mathcal{S}_A$ be the set of sites occurring in $D_4(\mathcal{W}_A)$ together with all their nearest neighbors (covering every hopping term in $[T, \cdot]$), and let $\mathcal{S} = \mathcal{S}_N \cup \mathcal{S}_A$. For both orbit sets in this repository (`lean_A_15.txt` + `lean_N0_15.txt`, `lean_A_15.txt` + `lean_N1_15.txt`, and `lean_A.txt` + `lean_N0.txt`):

- $\mathcal{S} \subseteq [-3, 3]^2$, so the coordinate span satisfies $d_{\max} = \max(\max x - \min x, \max y - \min y) = 6$.
- For **every** torus side $L \ge 8$ (in particular every $L = 4(m+1)$ with $m \ge 1$):
  1. **Strict injectivity**: Since $d_{\max} = 6 \le L - 1$, the projection $\mathcal{S} \hookrightarrow \mathbb{Z}_L^2$ is strictly injective. Thus every normal-ordered product in $r_a^T r_b$, $r_a^T [T, r_b]$, $r_a^T [W - N/2, r_b]$, and the skew EOM commutators obeys the exact $\mathbb{Z}^2$ CAR algebra with no self-collisions, and every resulting normal-ordered monomial has distinct modes and operator norm $\|M\| \le 1$.
  2. **Non-aliasing of fixed keys**: Any pair of sites in $\mathcal{S}$ has displacement $(dx, dy) \in [-6, 6]^2$. Because $L \ge 8$ gives $L - 1 \ge 7 > 6 = d_{\max}$, we have $(dx, dy) \equiv (0, 0) \pmod L \iff (dx, dy) = (0, 0)$ and $(dx, dy) \equiv (\pm 1, 0)\text{ or }(0, \pm 1) \pmod L \iff |dx| + |dy| = 1$. Therefore no distinct canonical key can alias $k_0 = 1$, $k_1 = n_{0\sigma}$, $k_2 = c_{0\sigma}^\dagger c_{e\sigma}$, or $k_3 = -n_{0\uparrow} n_{0\downarrow}$.
  3. **Safe remainder aliasing**: If two distinct remainder canonical keys $k_a, k_b \notin \{k_0, k_1, k_2, k_3\}$ wrap around on $\mathbb{Z}_L^2$ to the same monomial (up to sign $\pm 1$), the $\ell_1$ bound remains valid by the triangle inequality: $|r_a \omega(k_a) + r_b \omega(k_b)| = |r_a \pm r_b|\,|\omega(k_a)| \le |r_a| + |r_b|$.

Every premise above is checked programmatically by `verify_lmin.py` inside `verify.sh` (`LMIN_CHECK: True`, `d_max: 6`, `L_min: 8`). Since $V_{\min} = 8^2 = 64$ versus $32^2 = 1024$ (Lean) and $52^2 = 2704$ (`#9294`), this cuts the minimum torus side by **4×** (and minimum volume by **16×**) relative to `Solution.lean`, and by **6.5×** relative to `#9294`.

---

## 4. Skew-Absorption Lemma and `Solution.lean` Cross-Check

In `Solution.lean`, the operator form on charge-$\pm 1$ basis words $w_0, \dots, w_{n_w - 1}$ with $D_4$ group elements $h \in D_4$ sums over upper-triangular pairs $i \le j$:

$$\sum_{i} C_{ii,h} M_{ii,h} + \sum_{i < j} 2 C_{ij,h} M_{ij,h} + \sum_{i < j} B_{ij,h}^{\mathrm{lean}} (M_{ij,h} - M_{ji,h}),$$

where $C_{ij,h}$ comes from the 6 irrep Gram matrices (`CLAm`/`CLAp`). Splitting $2 C_{ij,h} M_{ij,h} = C_{ij,h}(M_{ij,h} + M_{ji,h}) + C_{ij,h}(M_{ij,h} - M_{ji,h})$ yields an **exact algebraic identity**:

- The symmetric part matches our symmetrized Gram form $\operatorname{Tr}(R_A^T R_A A_{\mathrm{sym}})$ identically.
- The skew part is absorbed identically into our raw-monomial skew EOM multipliers via
  $$B_{ij,h}^{\mathrm{eff}} = B_{ij,h}^{\mathrm{lean}} + C_{ij,h} \qquad (i < j),$$
  mapped by $D_4$ invariance onto orbit-deduplicated pairs $(a, b)$ with $a < b$ in `RAW_Am` / `RAW_Ap`.

After also correcting the $D_4$ rotation center from `(14, 14)` to `(15, 15)` (Section 5), converting `Solution.lean`'s witness (commit `a1992a2d`, `U0 = 6293/1000`) reproduced Lean's exact `cII` and `cI` invariants to 10 significant digits:
- Normalized to $c_1(\mathrm{I}) = 1$ with integer factor scale `scale = 10^9` (exact `N1` ratio matching `Solution.lean`'s `1 : 4000` relative weight, scaled by `0.5` for `verify_h20_bin.py`'s `ufac = 1/2`):
  - **Identity (I) at $U_0 = 6293/1000$**: `c0 = -0.87521773`, `c1_eff = +0.99999998`, `rem = 9.785e-05`, **`wub_I = -1.19897007e-04 < 0`** (`eom = 5344`, `tight = False`).
  - **Identity (II) tail**: `c0' = -0.31279681`, `c1_eff' = +0.35702380`, `rem' = 3.716e-06`, **`wub_II = -3.97269430e-04 <= 0`**.
  - Note: an initial rounding test at `scale = 10^8` failed Identity (I) by `+9.91e-05` due to float64 `eigh` / integer-rounding error; raising `scale` to `10^9` gives a clean negative margin `-1.199e-04` certified with exact Python `Fraction` arithmetic.

---

## 5. $D_4$-Center Collision Discovery and Ablations

An unexpected obstacle while constructing and benchmarking local orbit bases was that `Solution.lean` defines `def rf b u := bif b then 30 - u else u`, whose $D_4$ rotation center is **`(15, 15)`**, not `(14, 14)`. Shifting the stored 5-bit word coordinates by `(-14, -14)` instead of `(-15, -15)` shifts every word off-center by `(1, 1)` and causes massive orbit collisions under $D_4$:

| Orbit Set | Center | Reps (`nw`) | Closed `|cl|` | $D_4$ Irrep Dims `[A1, A2, B1, B2, Ex]` | `d_max` ($L_{\min}$) |
| :--- | :--- | ---: | ---: | :--- | :--- |
| `lean_A.txt` | `(14, 14)` | 29 | 186 | `[29, 19, 25, 21, 46]` | 6 (8) |
| **`lean_A_15.txt`** | **`(15, 15)`** | **38** | **190** | **`[38, 11, 34, 13, 47]`** | **6 (8)** |
| `lean_N1.txt` | `(14, 14)` | 60 | 358 | `[60, 31, 50, 39, 89]` | 6 (8) |
| **`lean_N1_15.txt`** | **`(15, 15)`** | **82** | **474** | **`[82, 38, 72, 46, 118]`** | **6 (8)** |
| `lean_N0.txt` | `(14, 14)` | 312 | 2234 | `[310, 250, 290, 268, 558]` | 6 (8) |
| **`lean_N0_15.txt`** | **`(15, 15)`** | **414** | **2722** | **`[407, 274, 385, 294, 681]`** | **6 (8)** |

(Off-center shifting dropped 9 of 38 `A` orbits, 22 of 82 `N1` orbits, and 102 of 414 `N0` orbits—losing key $r = 2, 3$ spatial correlations while preserving the exact same `L_min = 8`! Direct comparison against `Solution.lean` at commit `a1992a2d` confirms that all 29 words in `lean_A.txt` and all 312 words in `lean_N0.txt` are $D_4$ and `(-14, -14)`-translation images of `WLAm` and `WLN0m`, respectively, and their Hermitian conjugates match `WLAp` and `WLN0p` under $D_4$ and translation; likewise `lean_A_15.txt` (38/38), `lean_N0_15.txt` (414/414), and `lean_N1_15.txt` (82/82) match `WLAm`, `WLN0m`, and `WLN1m` under `(-15, -15)` centering.)

Impact on the lower bound $n_{\min}$ at $U = 6.293$ (SCS v3.4.0, QDLDL):

| Configuration | Center | EOM Eqs | `n_min` | Status |
| :--- | :--- | ---: | ---: | :--- |
| `lean_N1`, `nnz <= 16` | `(14, 14)` | 642 | `0.769558` | solved (91.6 s) |
| `lean_N1`, `nnz <= 20` | `(14, 14)` | 1572 | `0.770111` | solved (77.3 s) |
| `lean_N1`, `nnz <= 24` | `(14, 14)` | 3384 | `0.772169` | solved (90.4 s) |
| `lean_N1`, full + `tight=1` | `(14, 14)` | 7754 | `0.772328` | solved (60.6 s) |
| **`lean_N1_15`, full (`tight=0`)** | **`(15, 15)`** | **10389** | **`0.825552`** | **inaccurate @ 5000 it (`+0.0532` jump!)** |
| `lean_N0`, `eom=0` | `(14, 14)` | 0 | `0.831781` | solved (1279.3 s) |
| `lean_N0`, full `eom=1` | `(14, 14)` | 7754 | `~0.837` | @ 1000 it (`pri=2.36e-2`) |
| **`lean_N0_15`, full `eom=1`** | **`(15, 15)`** | **10389** | **`> 0.875217`** | **certified exact-rational above `7/8`!** |

*(We also verified empirically with an AL-BM warm-start sweep on `lean_N0_15_raweom.bin` that the `(15, 15)` 5-letter basis itself drops below $0.875$ by $U = 6.250$ (`c0 = -0.873830, wub/c1 = +0.004676`) and $U = 6.200$ (`c0 = -0.872640, wub/c1 = +0.186866`), consistent with Foundation's `NOTES.md` estimate that pushing substantially below $U = 6.293$ requires enlarging the operator basis beyond these 38 `A` orbits.)*

---

## 6. Separately Solved Gram/EOM Certificate: `MinimalPseudospinFrom(10)` at $L_{\min} = 8$

To cross-check our algebra builder, solver, and exact-rational certification pipeline without reusing `Solution.lean`'s numerical witness weights, we solved the `(14, 14)`-centered `lean_N0_eom.bin` SDP from scratch (cold-start AL-BM + Identity (II) C++ solver `h20_solve_n1_cpp.cpp`, no Lean numerical witness) at $U_0 = 10$ (`scale = 10^7`, `eom = 4157` D4-basis EOM multipliers, `tight_bounds = false`):

- **Identity (I) at $U_0 = 10$**: `c0 = -0.90557775`, `c1_eff = +1.00000304`, `rem = 7.131e-03`, **`wub_I = -2.34444246e-02 < 0`**.
- **Identity (II) tail**: `c0' = -0.10595330`, `c1_eff' = +0.10959226`, `rem' = 1.324e-03`, **`wub_II = -8.73594027e-03 <= 0`**.
- **Exact verifier**: `VERDICT: PROVED`, **`TAMPER_TESTS_REJECTED=22/22`**.

This proves `MinimalPseudospinFrom(10)` on all tori with $L = 4(m+1) \ge 8$ as a **separately solved Gram/EOM certificate on the `Solution.lean`-derived operator basis and reduction**: although no numerical weights from `Solution.lean` are used, all 29 words in `orbits/lean_A.txt` and all 312 words in `orbits/lean_N0.txt` are $D_4$ and `(-14, -14)`-translation images of `Solution.lean`'s `WLAm` and `WLN0m` lists (with Hermitian conjugates matching `WLAp` and `WLN0p`), and the reduction from one-electron stability to `MinimalPseudospinFrom(10)` still relies on `HubbardPartial.minimal_of_no_stable`.

---

## 7. Deterministic Builder, Independent Audit, and Tamper Suite

`verify.sh` runs the complete chain from source:

1. **Deterministic C++17 builder (`h20_build_raweom.cpp`)**: Sorts canonical keys before ID registration and sorts emitted `(a, b, kid, c2)` triples before writing, yielding bit-for-bit identical `.bin` algebra tables across runs and OpenMP thread counts (`1 thread == 2 threads` asserted inside `verify.sh`):
   - `lean_N0_15_raweom.bin` (`mode=1` RAW, `75,128,358` bytes): `b37f0260c0981540915c496cd9fd4155249a709e09336a7c7aa61e9fd15c6c2e`
   - `lean_N1_15_raweom.bin` (`mode=1` RAW, `10,944,950` bytes): `d360b482577e597e9932f986e3ea2e86351f162723bf330293567f6c8b5b359a`
   - `lean_N0_eom.bin` (`mode=2` D4-basis, `62,158,474` bytes): `5cb7cfc97b3d5cf29717c4f4debfe7a8cfce680b6df9dfd0e9e727885d29ccd7`
2. **Torus-embedding check (`verify_lmin.py`)**: Confirms `d_max = 6`, `all_L_ge_Lmin_injective = True`, and `all_L_ge_Lmin_no_k0123_alias = True` for `L_min = 8` on all three orbit pairs.
3. **Independent normal-ordering audit (`audit_bin_vs_python.py`)**: Cross-checks random and boundary entries of every block (`Nm`, `Np`, `Am`, `Ap`, and `RAW` / D4-basis EOM blocks) plus all fixed key IDs (`0=1`, `1=n`, `2=t`, `3=-d`) against an independent pure-Python tuple/bitmask implementation: **`718` checks (`300` on `lean_N1_15_raweom.bin`, `173` on `lean_N0_15_raweom.bin`, `245` on `lean_N0_eom.bin`), `0` mismatches**.
4. **Exact-rational verifier & 22-case adversarial tamper suite (`verify_h20_bin.py --tamper`)**: Checks exact integer types (rejecting floats and booleans), positive `scale`, `L_min >= 8` with `4 | L_min`, `U0 > 0`, exact row widths, allowed block names, strictly upper-triangular unique `B_eom` pairs, exact arbitrary-precision `Fraction` evaluation of Identities (I) and (II), and exact rejection of all **22/22** adversarial mutations on **both** certificates (`neg_scale`, `bool_scale`, `bad_L_min_mod4`, `zero_U0`, `neg_U0`, `missing_R_N1`, `unknown_block_RA`, `float_in_RN`, `bool_in_RA`, `bad_width_RN1`, `zero_RN`, `zero_RA`, `zero_RN1`, `drop_U0_to_1`, `flip_max_RA_entry`, `unknown_block_Beom`, `beom_a_ge_b`, `beom_dup_pair`, `beom_float_val`, `beom_bool_val`, `beom_flip_max`, `bad_tight_type`).

---

## 8. Scope and Relation to Open `H20`

This is a **partial result** toward `H20`. It covers strong coupling $U \ge 6.293$ on all square tori $L = 4(m+1) \ge 8$ ($m \ge 1$) with an independent standalone exact-rational checker (and includes a separately solved $U \ge 10$, $L \ge 8$ Gram/EOM certificate on the `Solution.lean`-derived `(14, 14)`-centered operator basis and `minimal_of_no_stable` reduction, without reusing Lean's numerical witness weights). Combined with accepted weak-coupling submissions `#8024` ($0 < U \le 0.36$ for $L \ge 32$; $0.16$ for $L \ge 16$; $0.32$ for $L \ge 24$) and `#9294` ($0 < U \le 0.510$ for $L \ge 52$; $0.501$ for $L \ge 40$; $0.485$ for $L \ge 32$), the intermediate-coupling window ($0.510 < U < 6.293$ at $L \ge 52$; $0.485 < U < 6.293$ at $L \ge 32$; $0.16 < U < 6.293$ at $L = 16$; $0 < U < 6.293$ at $L \in \{8, 12\}$) remains open. This work makes no claim regarding $d$-wave pairing or superconductivity.
