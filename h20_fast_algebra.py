"""
Fast bitmask normal-ordering algebra and D4-irrep block decomposition
for the 2D square-lattice Hubbard model (PC-4354 H20).

Modes are indexed on a finite box x in [0, BX-1], y in [0, BY-1], s in {0, 1}:
    idx(x, y, s) = (x * BY + y) * 2 + s.
A normal-ordered monomial is (cre_mask, ann_mask) representing:
    prod_{i in cre asc} c_i^dag  *  prod_{j in ann asc} c_j.
Notice: with ascending order on BOTH cre and ann:
  - Transpose of (c, a) is (a, c) with sign +1!
    Proof: (c_{i1}^dag .. c_{ik}^dag c_{j1} .. c_{jk})^T
           = c_{jk}^dag .. c_{j1}^dag c_{ik} .. c_{i1}
           = (-1)^{k(k-1)/2} (-1)^{k(k-1)/2} c_{j1}^dag .. c_{jk}^dag c_{i1} .. c_{ik}
           = +(a, c)!
  - Multiplication of (c1, a1) * (c2, a2) only needs Wick contractions between a1 and c2!
"""
import math

# Box offset to keep coordinates nonnegative for shifts up to radius ~4
# Use dynamic coordinate lists for canonicalization so any lattice radius works cleanly.
# For local normal-ordering products, map active modes to [0..K-1] or use fixed box 12x12 (288 bits, Python int is instant!).
BOX = 12
OFF = 5  # coordinates in [-5, 6]

def mode_id(x, y, s):
    return ((x + OFF) * BOX + (y + OFF)) * 2 + s

def id_to_xys(m):
    s = m & 1
    xy = m >> 1
    y = (xy % BOX) - OFF
    x = (xy // BOX) - OFF
    return x, y, s

def parity_below(mask, bit_idx):
    return (mask & ((1 << bit_idx) - 1)).bit_count() & 1

def bits_list(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out

def _swap_parity(mask1, mask2):
    """Number of pairs (i in mask1, j in mask2) with i > j, mod 2."""
    # Fast loop over set bits of smaller mask
    p = 0
    if mask1.bit_count() <= mask2.bit_count():
        m = mask1
        while m:
            lsb = m & -m
            p ^= (mask2 & (lsb - 1)).bit_count() & 1
            m ^= lsb
    else:
        m = mask2
        tot = mask1.bit_count() & 1
        while m:
            lsb = m & -m
            # count of i in mask1 with i > j = tot - count(i < j) - (i==j)
            p ^= tot ^ ((mask1 & (lsb - 1)).bit_count() & 1) ^ ((mask1 >> (lsb.bit_length() - 1)) & 1)
            m ^= lsb
    return p & 1

def mul_monomials(c1, a1, c2, a2):
    """
    Exact normal-ordered product of (c1, a1) * (c2, a2).
    Returns dict {(cre, ann): coeff}.
    Proof of sign:
      prod(c1^dag) prod(a1) prod(c2^dag) prod(a2)
      Contract any subset S of overlap O = a1 & c2!
      Start by pulling a1 past c2^dag while summing over subsets S of O:
      Let k = |a1|, m = |c2|, r = |S|.
      Actually recursive contraction over single mode p in O is 5 lines and 100% transparent:
      Write a1 = c_p * a1' (with sign) and c2 = c_p^dag * c2' (with sign);
      Better: pull ONE bit p of a1 & c2 to the meeting point:
      Wait: standard Wick theorem for ascending order:
        c_{i1}..c_{ik} c_{j1}^dag..c_{jm}^dag
      For each subset S subseteq O = a1 & c2:
        Remove S from a1 and c2; move remaining a1' past remaining c2';
        Move c1 together with c2' (check c1 & c2' == 0), and a1' together with a2 (check a1' & a2 == 0).
      Let's compute the exact sign for each subset S directly by sorting the uncontracted indices
      and counting the exact inversion parity of contracting S!
    """
    ov = a1 & c2
    if ov == 0:
        if (c1 & c2) or (a1 & a2):
            return {}
        # Move a1 past c2 (sign: (-1)^{|a1|*|c2|}), merge c1 with c2, merge a1 with a2
        p = ((a1.bit_count() * c2.bit_count()) & 1) ^ _swap_parity(c1, c2) ^ _swap_parity(a1, a2)
        return {(c1 | c2, a1 | a2): -1 if p else 1}

    # With overlap O = {p_1 < p_2 < ... < p_t}:
    # First move every p in O to the END of a1 and to the START of c2:
    # Let's do clean recursive elimination of the HIGHEST bit p in ov!
    # Wait: if we split a1 = {p} U a1' and c2 = {p} U c2', pulling p to the RIGHT of a1 gives (-1)^{count(a1 > p)},
    # pulling p to the LEFT of c2 gives (-1)^{count(c2 < p)}, and then c_p c_p^dag = 1 - c_p^dag c_p!
    # For the '1' branch: just drop p from both a1 and c2, sign = (-1)^{count(a1>p) + count(c2<p)}!
    # For the '-c_p^dag c_p' branch: move c_p^dag left past a1' (sign (-1)^{|a1'|}) into c1,
    #   and move c_p right past c2' (sign (-1)^{|c2'|}) into a2 (if p not in c1 and p not in a2)!
    # Even simpler: iterate over all 2^{|O|} subsets S (for 5-letter words |O| <= 3 so <= 8 terms!!).
    out = {}
    ov_bits = bits_list(ov)
    # Process ov_bits one by one on a list of (c1, a1, c2, a2, sgn)
    stack = [(c1, a1, c2, a2, 1)]
    for p in ov_bits:
        bit = 1 << p
        nstack = []
        for cc1, aa1, cc2, aa2, sgn in stack:
            # Position of p in aa1 (from right) and in cc2 (from left)
            r_pos = (aa1 >> (p + 1)).bit_count()  # elements of aa1 > p
            l_pos = (cc2 & (bit - 1)).bit_count() # elements of cc2 < p
            base_sgn = -sgn if ((r_pos + l_pos) & 1) else sgn
            aa1p = aa1 ^ bit
            cc2p = cc2 ^ bit
            # Branch 1: contraction (1)
            nstack.append((cc1, aa1p, cc2p, aa2, base_sgn))
            # Branch 2: normal order (- c_p^dag c_p) -> c_p^dag goes into c1, c_p goes into a2
            if not (cc1 & bit) and not (aa2 & bit):
                # Move c_p^dag past aa1p to join cc1 (sign: |aa1p| + count(cc1 > p))
                # Move c_p past cc2p to join aa2 (sign: |cc2p| + count(aa2 < p))
                # Plus minus sign from -c_p^dag c_p
                ep = 1 ^ (aa1p.bit_count() & 1) ^ (cc2p.bit_count() & 1) \
                     ^ ((cc1 >> (p + 1)).bit_count() & 1) ^ ((aa2 & (bit - 1)).bit_count() & 1)
                nstack.append((cc1 | bit, aa1p, cc2p, aa2 | bit, -base_sgn if ep else base_sgn))
        stack = nstack
    for cc1, aa1, cc2, aa2, sgn in stack:
        if (cc1 & cc2) or (aa1 & aa2):
            continue
        p = ((aa1.bit_count() * cc2.bit_count()) & 1) ^ _swap_parity(cc1, cc2) ^ _swap_parity(aa1, aa2)
        key = (cc1 | cc2, aa1 | aa2)
        v = out.get(key, 0) + (-sgn if p else sgn)
        if v == 0:
            out.pop(key, None)
        else:
            out[key] = v
    return out

def word_to_poly(word):
    """word is list of (is_cre, (x, y, s)). Returns dict {(c_mask, a_mask): coeff}."""
    poly = {(0, 0): 1}
    for d, (x, y, s) in reversed(word):
        bit = 1 << mode_id(x, y, s)
        lc, la = (bit, 0) if d else (0, bit)
        npoly = {}
        for (c, a), coeff in poly.items():
            for k, v in mul_monomials(lc, la, c, a).items():
                nv = npoly.get(k, 0) + coeff * v
                if nv == 0:
                    npoly.pop(k, None)
                else:
                    npoly[k] = nv
        poly = npoly
    return poly

def mul_polys(p1, p2):
    out = {}
    for (c1, a1), v1 in p1.items():
        for (c2, a2), v2 in p2.items():
            vv = v1 * v2
            for k, v in mul_monomials(c1, a1, c2, a2).items():
                nv = out.get(k, 0) + vv * v
                if nv == 0:
                    out.pop(k, None)
                else:
                    out[k] = nv
    return out

def poly_T(p):
    out = {}
    for (c, a), v in p.items():
        r = c.bit_count()
        s = a.bit_count()
        sgn = -1 if (((r * (r - 1) // 2) + (s * (s - 1) // 2)) & 1) else 1
        out[(a, c)] = sgn * v
    return out

D4 = [(fx, fy, sw) for fx in (1, -1) for fy in (1, -1) for sw in (False, True)]

def sort_sign_int(lst):
    arr = list(lst)
    sgn = 1
    n = len(arr)
    for i in range(n):
        for j in range(i + 1, n):
            if arr[i] > arr[j]:
                arr[i], arr[j] = arr[j], arr[i]
                sgn = -sgn
    return tuple(arr), sgn

_canon_cache = {}
def canon_monomial(c_mask, a_mask):
    key = (c_mask, a_mask)
    res = _canon_cache.get(key)
    if res is not None:
        return res
    if c_mask == 0 and a_mask == 0:
        val = (((), ()), 1)
        _canon_cache[key] = val
        return val
    nc = c_mask.bit_count()
    na = a_mask.bit_count()
    if nc != na:
        val = (None, 0)
        _canon_cache[key] = val
        return val
    cre = [id_to_xys(m) for m in bits_list(c_mask)]
    ann = [id_to_xys(m) for m in bits_list(a_mask)]
    if sum(k[2] for k in cre) != sum(k[2] for k in ann):
        val = (None, 0)
        _canon_cache[key] = val
        return val
    best = None
    best_sign = 1
    for tr in (False, True):
        c0, a0 = (ann, cre) if tr else (cre, ann)
        for sf in (0, 1):
            for fx, fy, sw in D4:
                tc = [((fy * y, fx * x, s ^ sf) if sw else (fx * x, fy * y, s ^ sf)) for x, y, s in c0]
                ta = [((fy * y, fx * x, s ^ sf) if sw else (fx * x, fy * y, s ^ sf)) for x, y, s in a0]
                sc, sg1 = sort_sign_int(tc)
                sa, sg2 = sort_sign_int(ta)
                ox, oy = min([(x, y) for x, y, _ in sc] + [(x, y) for x, y, _ in sa])
                sc2 = tuple((x - ox, y - oy, s) for x, y, s in sc)
                sa2 = tuple((x - ox, y - oy, s) for x, y, s in sa)
                cand = (sc2, sa2)
                if best is None or cand < best:
                    best = cand
                    best_sign = sg1 * sg2
                elif cand == best and sg1 * sg2 != best_sign:
                    val = (None, 0)
                    _canon_cache[key] = val
                    return val
    val = (best, best_sign)
    _canon_cache[key] = val
    return val

def lo_poly(p):
    out = {}
    for (c, a), v in p.items():
        ck, sgn = canon_monomial(c, a)
        if ck is not None:
            nv = out.get(ck, 0) + v * sgn
            if nv == 0:
                out.pop(ck, None)
            else:
                out[ck] = nv
    return out

def br_H_poly(p):
    """Return (br_T_poly, br_2WmN_poly) for [T, p] and 2*[W - N/2, p]."""
    nb = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    t_out, v_out = {}, {}
    def add(d, k, val):
        nv = d.get(k, 0) + val
        if nv == 0: d.pop(k, None)
        else: d[k] = nv
    # Derivation on monomial: [H, c_{i1}^dag .. c_{ik}^dag c_{j1} .. c_{jm}]
    for (cm, am), coeff in p.items():
        cbits = bits_list(cm)
        abits = bits_list(am)
        # Apply to each creation bit
        for pos, bi in enumerate(cbits):
            x, y, s = id_to_xys(bi)
            rest_c = cm ^ (1 << bi)
            # factor out c_{bi}^dag to the left: sign (-1)^pos
            fsgn = -coeff if (pos & 1) else coeff
            for dx, dy in nb:
                nb_bit = 1 << mode_id(x + dx, y + dy, s)
                if not (rest_c & nb_bit):
                    # insert nb_bit into rest_c, hopping sign -1
                    ins = (rest_c & (nb_bit - 1)).bit_count()
                    sg = -fsgn if (ins & 1) else fsgn
                    add(t_out, (rest_c | nb_bit, am), -sg)
            # 2*[W - N/2, c_{x,y,s}^dag] = c_{x,y,s}^dag (2 n_{x,y,1-s} - 1)
            # Since n_{x,y,1-s} commutes with all modes except (x,y,1-s):
            opp_id = mode_id(x, y, 1 - s)
            opp = 1 << opp_id
            if (rest_c & opp) and opp_id > bi:
                # n_opp sits immediately after c_bi^dag, so left of c_opp^dag => n_opp = 1
                add(v_out, (cm, am), coeff)
            elif (rest_c & opp) or (am & opp):
                # c_opp^dag sits left of n_opp (opp_id < bi), or c_opp sits right of n_opp => n_opp = 0
                add(v_out, (cm, am), -coeff)
            else:
                sg = ((cm >> (opp_id + 1)).bit_count() + (am & (opp - 1)).bit_count()) & 1
                add(v_out, (cm | opp, am | opp), -2 * coeff if sg else 2 * coeff)
                add(v_out, (cm, am), -coeff)
        # Apply to each annihilation bit
        for pos, bi in enumerate(abits):
            x, y, s = id_to_xys(bi)
            rest_a = am ^ (1 << bi)
            # factor out c_{bi} to the right: sign (-1)^{|abits| - 1 - pos}
            fsgn = -coeff if ((len(abits) - 1 - pos) & 1) else coeff
            for dx, dy in nb:
                nb_bit = 1 << mode_id(x + dx, y + dy, s)
                if not (rest_a & nb_bit):
                    ins = (rest_a >> (mode_id(x + dx, y + dy, s) + 1)).bit_count()
                    sg = -fsgn if (ins & 1) else fsgn
                    add(t_out, (cm, rest_a | nb_bit), +sg)
            # [2(W - N/2), c_{bi}] = -c_{bi} (2 n_opp - 1) = -(2 n_opp - 1) c_{bi}
            # Because n_opp sits to the RIGHT of rest_a (at the end, wait: to the LEFT of c_{bi}, so BETWEEN cm and rest_a!):
            # Wait: c_{bi} is on the RIGHT of rest_a, so n_opp sits to the RIGHT of rest_a!
            # Thus c_opp^dag * n_opp = 0, c_opp * n_opp = c_opp!
            opp_id = mode_id(x, y, 1 - s)
            opp = 1 << opp_id
            if (rest_a & opp) and opp_id < bi:
                # n_opp sits immediately before c_bi, so right of c_opp => c_opp n_opp = c_opp => n_opp = 1
                add(v_out, (cm, am), -coeff)
            elif (rest_a & opp) or (cm & opp):
                # n_opp c_opp = 0 (opp_id > bi) or c_opp^dag n_opp = 0 => n_opp = 0
                add(v_out, (cm, am), coeff)
            else:
                sg = ((cm >> (opp_id + 1)).bit_count() + (am & (opp - 1)).bit_count()) & 1
                add(v_out, (cm | opp, am | opp), 2 * coeff if sg else -2 * coeff)
                add(v_out, (cm, am), coeff)
    return t_out, v_out

# Self-test against tuple algebra from discover_h20.py!
if __name__ == '__main__':
    import random, time
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import discover_h20 as ref

    rng = random.Random(42)
    sites = [(0,0), (1,0), (0,1), (-1,0)]
    def rand_word(L):
        return [(rng.choice([True, False]), (rng.choice(sites)[0], rng.choice(sites)[1], rng.choice([0,1]))) for _ in range(L)]

    def poly_to_tuple_dict(p):
        out = {}
        for (c, a), v in p.items():
            cr = tuple(id_to_xys(m) for m in bits_list(c))
            an = tuple(id_to_xys(m) for m in bits_list(a))
            out[(cr, an)] = v
        return out

    # Test 500 random word products & commutators
    errs = 0
    for _ in range(500):
        w1 = rand_word(rng.randint(1, 4))
        w2 = rand_word(rng.randint(1, 3))
        p1, p2 = word_to_poly(w1), word_to_poly(w2)
        got = poly_to_tuple_dict(mul_polys(p1, p2))
        exp = ref.normal_order(w1 + w2)
        if got != exp:
            print("MUL MISMATCH:", w1, w2, got, exp)
            errs += 1
        bt, bv = br_H_poly(p1)
        rt, rv = ref.br_H_parts(w1)
        if poly_to_tuple_dict(bt) != rt:
            print("BR_T MISMATCH:", w1, poly_to_tuple_dict(bt), rt)
            errs += 1
        if poly_to_tuple_dict(bv) != rv:
            print("BR_V MISMATCH:", w1, poly_to_tuple_dict(bv), rv)
            errs += 1
    print(f"Bitmask self-test (500 random words): errs={errs}")
