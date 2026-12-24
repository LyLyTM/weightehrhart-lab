"""Weighted Ehrhart h* for squared linear forms: exact simplex laboratory.

Model (defined explicitly by this lab; only the arXiv abstract was read):
for a lattice simplex P in R^d and a linear form l, put

    L(t) = sum_{x in tP cap Z^d} (l.x + c)^2          (c = 0 by default)

L is a polynomial in t of degree <= d+2, and the weighted h*-polynomial
is defined by  sum_{t>=0} L(t) z^t = h*(z) / (1-z)^(d+3), i.e.

    h*_k = sum_{j<=k} (-1)^(k-j) C(d+3, k-j) L(j),
    L(t) = sum_k h*_k C(t+d+2-k, d+2).

Exact computation uses the fundamental parallelepiped of the cone over P:
lattice points of the cone decompose uniquely as p + sum_i n_i (v_i, 1)
with p in the parallelepiped and n_i >= 0.  Summing the quadratic weight
over n gives, for each parallelepiped point p = (x, h) with A = l.x + c,
b_i = l.v_i, S = sum b_i:

    z^h * [ A^2 (1-z)^2 + 2 A S z (1-z) + (sum b_i^2) z (1+z)
            + (S^2 - sum b_i^2) z^2 ] / (1-z)^(d+3).

Parallelepiped points are enumerated through coset representatives of
Z^(d+1) / M Z^(d+1) (M = columns (v_i, 1)) obtained from a row Hermite
normal form, then reduced into the parallelepiped.  Their heights are
the classical Ehrhart h*-vector of the simplex.

h*_k is a quadratic form in l; its matrix H_k is built exactly over the
integers and positive semidefiniteness is tested exactly: a symmetric
matrix is PSD iff every principal minor is >= 0.

Everything is exact integer arithmetic, standard library only.
"""

from itertools import combinations, product
from math import comb
import random


# ---------------------------------------------------------------- integers

def det_int(A):
    """Determinant of a small integer matrix (Laplace expansion)."""
    n = len(A)
    if n == 0:
        return 1
    if n == 1:
        return A[0][0]
    return sum(((-1) ** j) * A[0][j] *
               det_int([row[:j] + row[j + 1:] for row in A[1:]])
               for j in range(n))


def adjugate(A):
    n = len(A)
    return [[((-1) ** (i + j)) *
             det_int([row[:i] + row[i + 1:]
                      for r, row in enumerate(A) if r != j])
             for j in range(n)] for i in range(n)]


def row_hnf(A):
    """Upper-triangular row Hermite normal form (rows generate same lattice).

    Assumes A is square and nonsingular.  Diagonal entries are positive.
    """
    H = [list(row) for row in A]
    n = len(H)
    for i in range(n):
        while True:
            nz = [r for r in range(i, n) if H[r][i] != 0]
            if len(nz) <= 1:
                break
            nz.sort(key=lambda r: abs(H[r][i]))
            piv = nz[0]
            for r in nz[1:]:
                q = H[r][i] // H[piv][i]
                H[r] = [a - q * b for a, b in zip(H[r], H[piv])]
        nz = [r for r in range(i, n) if H[r][i] != 0]
        if nz and nz[0] != i:
            H[i], H[nz[0]] = H[nz[0]], H[i]
        if H[i][i] < 0:
            H[i] = [-v for v in H[i]]
    return H


# ------------------------------------------------------------------ simplex

def _cone_matrix(verts):
    d = len(verts) - 1
    n = d + 1
    return [[verts[j][i] for j in range(n)] for i in range(d)] + [[1] * n]


def parallelepiped_points(verts):
    """Integer points (x, h) of the fundamental parallelepiped of cone(P).

    Returns (points, det) or None if the simplex is degenerate.
    len(points) == |det| = normalized volume of the simplex.
    """
    verts = [tuple(v) for v in verts]
    d = len(verts) - 1
    n = d + 1
    M = _cone_matrix(verts)
    det = det_int(M)
    if det == 0:
        return None
    MT = [[M[i][j] for i in range(n)] for j in range(n)]
    H = row_hnf(MT)                      # rows of H generate column lattice of M
    diag = [H[i][i] for i in range(n)]   # coset reps: 0 <= rep_i < diag_i
    adj = adjugate(M)
    pts = []
    for rep in product(*[range(v) for v in diag]):
        num = [sum(adj[i][j] * rep[j] for j in range(n)) for i in range(n)]
        fl = [num[i] // det for i in range(n)]       # floor of M^{-1} rep
        p = [rep[i] - sum(M[i][j] * fl[j] for j in range(n))
             for i in range(n)]
        pts.append((tuple(p[:d]), p[d]))
    return pts, det


def classic_h_star(verts):
    """Classical Ehrhart h*-vector of the simplex (height counts)."""
    r = parallelepiped_points(verts)
    if r is None:
        return None
    pts, _ = r
    d = len(verts) - 1
    h = [0] * (d + 1)
    for _, hh in pts:
        h[hh] += 1
    return h


def h_star_weighted(verts, form, c=0, pts=None):
    """Weighted h* coefficients [h*_0 .. h*_{d+2}] for weight (l.x + c)^2."""
    verts = [tuple(v) for v in verts]
    d = len(verts) - 1
    if pts is None:
        r = parallelepiped_points(verts)
        if r is None:
            return None
        pts, _ = r
    b = [sum(form[i] * v[i] for i in range(d)) for v in verts]
    S = sum(b)
    Sb2 = sum(v * v for v in b)
    cross = S * S - Sb2
    h = [0] * (d + 3)
    for x, hh in pts:
        A = sum(form[i] * x[i] for i in range(d)) + c
        coeff = (A * A,
                 -2 * A * A + 2 * A * S + Sb2,
                 A * A - 2 * A * S + S * S)
        for k in range(3):
            h[hh + k] += coeff[k]
    return h


def h_matrices(verts, pts=None):
    """Integer matrices H_k with h*_k(l) = l^T H_k l (c = 0), k = 0..d+2."""
    verts = [tuple(v) for v in verts]
    d = len(verts) - 1
    if pts is None:
        r = parallelepiped_points(verts)
        if r is None:
            return None
        pts, _ = r
    s = [sum(v[i] for v in verts) for i in range(d)]
    V = [[sum(v[i] * v[j] for v in verts) for j in range(d)]
         for i in range(d)]
    H = [[[0] * d for _ in range(d)] for _ in range(d + 3)]
    for x, hh in pts:
        for i in range(d):
            for j in range(d):
                H[hh][i][j] += x[i] * x[j]
                H[hh + 1][i][j] += (-2 * x[i] * x[j]
                                    + x[i] * s[j] + s[i] * x[j] + V[i][j])
                H[hh + 2][i][j] += (x[i] - s[i]) * (x[j] - s[j])
    return H


def principal_minors(H):
    """All principal minors of a symmetric integer matrix."""
    d = len(H)
    out = []
    for r in range(1, d + 1):
        for idx in combinations(range(d), r):
            out.append(det_int([[H[i][j] for j in idx] for i in idx]))
    return out


def is_psd_exact(H):
    return all(v >= 0 for v in principal_minors(H))


def psd_failures(verts, pts=None):
    """Indices k where H_k is not PSD (some squared linear form gives h*_k<0)."""
    H = h_matrices(verts, pts=pts)
    if H is None:
        return None
    return [k for k, M in enumerate(H) if not is_psd_exact(M)]


# ------------------------------------------------------------- brute checks

def weighted_L_brute(verts, t, form, c=0):
    """L(t) by direct enumeration of lattice points in tP (small cases)."""
    verts = [tuple(v) for v in verts]
    d = len(verts) - 1
    if t == 0:
        return c * c
    M = _cone_matrix(verts)
    det = det_int(M)
    adj = adjugate(M)
    sgn = 1 if det > 0 else -1
    box = [(min(t * v[i] for v in verts), max(t * v[i] for v in verts))
           for i in range(d)]
    total = 0
    for x in product(*[range(a, b + 1) for a, b in box]):
        if all(sgn * (sum(row[i] * x[i] for i in range(d)) + row[d] * t) >= 0
               for row in adj):
            total += (sum(form[i] * x[i] for i in range(d)) + c) ** 2
    return total


def L_from_h(h, d, t):
    return sum(h[k] * comb(t + d + 2 - k, d + 2) if t >= k else 0
               for k in range(len(h)))


def h_from_L(L, d):
    m = d + 2
    return [sum((-1) ** (k - j) * comb(m + 1, k - j) * L[j]
                for j in range(k + 1)) for k in range(m + 1)]


# -------------------------------------------------------------------- boxes

def box_h_star(sides, form, c=0):
    """Weighted h* of the box [0,a1] x ... x [0,ad] by direct enumeration."""
    d = len(sides)
    L = []
    for t in range(d + 3):
        total = 0
        for x in product(*[range(t * a + 1) for a in sides]):
            total += (sum(form[i] * x[i] for i in range(d)) + c) ** 2
        L.append(total)
    return h_from_L(L, d)


# ----------------------------------------------------------------- families

def standard_simplex(d):
    return [(0,) * d] + [tuple(1 if i == j else 0 for i in range(d))
                         for j in range(d)]


def reeve_simplex(d, v):
    """conv(0, e_1, ..., e_{d-1}, v) in dimension d."""
    verts = [(0,) * d]
    verts += [tuple(1 if i == j else 0 for i in range(d))
              for j in range(d - 1)]
    verts.append(tuple(v))
    return verts


# The 4-dimensional counterexample found by this lab's PSD census
# (random search, seed 23): h*_3 < 0 for form (-3, -3, 5, -1).
COUNTEREXAMPLE_VERTS = [(1, 10, 12, 9), (5, 6, 4, 6), (1, 8, 11, 11),
                        (4, 2, 5, 9), (3, 9, 6, 12)]
COUNTEREXAMPLE_FORM = (-3, -3, 5, -1)


def census_random(d, coord, trials, seed, origin_vertex=False):
    """Random simplex census: PSD failures of H_k, exact.

    Returns dict with counts, failures by k, first examples, max |det|.
    """
    rng = random.Random(seed)
    checked = 0
    fail_simplices = 0
    by_k = {}
    examples = []
    max_det = 0
    det_fail = []
    for _ in range(trials):
        if origin_vertex:
            verts = [(0,) * d] + [tuple(rng.randint(0, coord)
                                         for _ in range(d))
                                  for _ in range(d)]
        else:
            verts = [tuple(rng.randint(0, coord) for _ in range(d))
                     for _ in range(d + 1)]
        if len(set(verts)) < d + 1:
            continue
        r = parallelepiped_points(verts)
        if r is None:
            continue
        pts, det = r
        checked += 1
        max_det = max(max_det, abs(det))
        fails = psd_failures(verts, pts=pts)
        if fails:
            fail_simplices += 1
            det_fail.append(abs(det))
            for k in fails:
                by_k[k] = by_k.get(k, 0) + 1
            if len(examples) < 5:
                examples.append((verts, fails, det))
    return {"checked": checked, "fail_simplices": fail_simplices,
            "by_k": by_k, "examples": examples, "max_det": max_det,
            "det_fail": det_fail}
