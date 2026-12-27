"""Minimal dependency-free D4 symmetry group helpers for PC-4354 H20."""
import h20_fast_algebra as fa

# 8 elements of D4 acting on (x, y): (fx, fy, swap_xy).
D4_LIST = [
    (1, 1, False),    # e
    (-1, 1, True),    # R270: (x, y) -> (y, -x)
    (-1, -1, False),  # R180: (-x, -y)
    (1, -1, True),    # R90:  (x, y) -> (-y, x)
    (1, -1, False),   # sx:   (x, -y)
    (-1, 1, False),   # sy:   (-x, y)
    (1, 1, True),     # sd1:  (y, x)
    (-1, -1, True),   # sd2:  (-y, -x)
]

IRREP_CHARS = {
    'A1': [1, 1, 1, 1, 1, 1, 1, 1],
    'A2': [1, 1, 1, 1, -1, -1, -1, -1],
    'B1': [1, -1, 1, -1, 1, 1, -1, -1],
    'B2': [1, -1, 1, -1, -1, -1, 1, 1],
    'Ex': [2, 0, -2, 0, 2, -2, 0, 0],
    'Ey': [2, 0, -2, 0, -2, 2, 0, 0],
}

ACTIVE_IRREPS = ['A1', 'A2', 'B1', 'B2', 'Ex']


def act_d4_monomial(cm, am, g):
    fx, fy, sw = g

    def map_mask(mask):
        mapped = []
        for b in fa.bits_list(mask):
            x, y, s = fa.id_to_xys(b)
            nx, ny = (fy * y, fx * x) if sw else (fx * x, fy * y)
            mapped.append(fa.mode_id(nx, ny, s))
        sgn = 1
        n = len(mapped)
        for i in range(n):
            for j in range(i + 1, n):
                if mapped[i] > mapped[j]:
                    mapped[i], mapped[j] = mapped[j], mapped[i]
                    sgn = -sgn
        nm = 0
        for mb in mapped:
            nm |= (1 << mb)
        return nm, sgn

    nc, sc = map_mask(cm)
    na, sa = map_mask(am)
    return (nc, na), sc * sa
