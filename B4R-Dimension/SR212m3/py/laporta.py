# -*- coding: utf-8 -*-
"""
Laporta IBP reduction engine for the SR212m3 two-loop sunrise family.

Family:  D1 = l1^2 - msq        (propagator)
         D2 = (l1+p)^2          (ISP)
         D3 = l2^2 - msq        (propagator)
         D4 = (l2+p)^2          (ISP)
         D5 = (l1+l2+p)^2 - msq (propagator)
J(nu) = int d^d l1 d^d l2 prod_a D_a^{-nu_a},  kinematics msq=1, s=p^2=3/2.

Exact arithmetic: all coefficients are rational (Fraction). Linear algebra is
done mod a 31-bit prime; final coefficients are recovered by extended-gcd
rational reconstruction. No floating point anywhere.
"""
from fractions import Fraction
from math import isqrt, gcd
from collections import defaultdict
import itertools
import time

PRIME = 2**31 - 1          # Mersenne prime, int64-safe
MSQ = Fraction(1)
SKIN = Fraction(3, 2)      # s = p^2

MASTERS = [
    (1, 0, 1, 0, 0),    # M1
    (1, 1, 1, 0, 0),    # M2
    (0, 1, 0, 1, 1),    # M3
    (0, 1, -1, 1, 1),   # M4
    (1, 0, 1, 0, 1),    # M5
    (1, -1, 1, -1, 1),  # M6
    (1, 1, 1, 1, 0),    # M7
    (1, 1, 1, 1, 1),    # M8
]
MASTER_SET = set(MASTERS)

# --------------------------------------------------------------------------
# Scalar products as linear forms in D1..D5 plus a constant.
# A linear form is (const, [c1..c5]) meaning const + sum_b c_b D_b.
# --------------------------------------------------------------------------
def _lf(const, coeffs):
    return (Fraction(const), tuple(Fraction(c) for c in coeffs))

ZERO_LF = _lf(0, (0, 0, 0, 0, 0))

# basis momenta coords: l1=(1,0,0), l2=(0,1,0), p=(0,0,1)
L1 = (1, 0, 0)
L2 = (0, 1, 0)
P0 = (0, 0, 1)

# propagator/ISP momenta q_a (a = 1..5 -> index 0..4)
Q = [L1, (1, 0, 1), L2, (0, 1, 1), (1, 1, 1)]
# coefficient of (l1, l2) in q_a
AMAT = [(1, 0), (1, 0), (0, 1), (0, 1), (1, 1)]

# fundamental scalar products
_HALF = Fraction(1, 2)
SP = {}
SP[(L1, L1)] = _lf(MSQ, (1, 0, 0, 0, 0))                      # l1.l1 = D1 + msq
SP[(L2, L2)] = _lf(MSQ, (0, 0, 1, 0, 0))                      # l2.l2 = D3 + msq
SP[(P0, P0)] = _lf(SKIN, (0, 0, 0, 0, 0))                     # p.p   = s
SP[(L1, P0)] = _lf(-(MSQ + SKIN) * _HALF, (-_HALF, _HALF, 0, 0, 0))   # (D2-D1-msq-s)/2
SP[(L2, P0)] = _lf(-(MSQ + SKIN) * _HALF, (0, 0, -_HALF, _HALF, 0))   # (D4-D3-msq-s)/2
SP[(L1, L2)] = _lf((MSQ + SKIN) * _HALF, (0, -_HALF, 0, -_HALF, _HALF))  # (D5-D2-D4+msq+s)/2


def _lf_add(a, b):
    return (a[0] + b[0], tuple(x + y for x, y in zip(a[1], b[1])))


def _lf_scale(a, k):
    k = Fraction(k)
    return (a[0] * k, tuple(x * k for x in a[1]))


def sp_dot(u, v):
    """Scalar product of two momenta (3-vectors in basis l1,l2,p) as a linear
    form in D_a. Uses bilinearity and the fundamental SP table."""
    tot = ZERO_LF
    basis = [L1, L2, P0]
    for i in range(3):
        if u[i] == 0:
            continue
        for j in range(3):
            if v[j] == 0:
                continue
            key = (basis[i], basis[j])
            lf = SP.get(key) or SP[(key[1], key[0])]
            tot = _lf_add(tot, _lf_scale(lf, u[i] * v[j]))
    return tot


# --------------------------------------------------------------------------
# Zero-sector criterion: sector theta is zero iff U_theta == 0 or F_theta == 0
# --------------------------------------------------------------------------
def compute_zero_sectors():
    import sympy as sp
    x1, x2, x3, x4, x5 = sp.symbols('x1 x2 x3 x4 x5')
    xs = [x1, x2, x3, x4, x5]
    msq, s = sp.symbols('msq s')
    U = (x1 + x2 + x5) * (x3 + x4 + x5) - x5**2
    A = sp.Matrix([[x1 + x2 + x5, x5], [x5, x3 + x4 + x5]])
    u = sp.Matrix([x2 + x5, x4 + x5])
    F = U * (x1 + x3 + x5) * msq - s * (U * (x2 + x4 + x5)
                                        - (u.T * A.adjugate() * u)[0])
    zero = set()
    for mask in range(32):
        subs = {xs[a]: 0 for a in range(5) if not (mask >> a) & 1}
        if sp.expand(U.subs(subs)) == 0 or sp.expand(F.subs(subs)) == 0:
            zero.add(mask)
    return zero


ZERO_SECTORS = compute_zero_sectors()


def sector_mask(nu):
    m = 0
    for a in range(5):
        if nu[a] > 0:
            m |= (1 << a)
    return m


def is_zero_integral(nu):
    return sector_mask(nu) in ZERO_SECTORS


# --------------------------------------------------------------------------
# IBP identities.
# 0 = int d/dl_i^mu [ v^mu prod_a D_a^{-nu_a} ]
#   = d*delta_{v,l_i} J(nu)
#     + sum_a (-2 nu_a A_ai) [ sum_b c_b^{(i,a)} J(nu+e_a-e_b) + c0^{(i,a)} J(nu+e_a) ]
# where v.q_a = c0 + sum_b c_b D_b.
# Each row maps shifted index tuple -> [c0, c1] with coeff = c0 + c1*d.
# --------------------------------------------------------------------------
VS = [L1, L2, P0]   # v in {l1, l2, p}


def ibp_row(nu, i, vi):
    row = defaultdict(lambda: [Fraction(0), Fraction(0)])
    if vi == i:
        row[nu][1] += 1                     # d * J(nu)
    v = VS[vi]
    for a in range(5):
        if AMAT[a][i] == 0 or nu[a] == 0:
            continue
        c0, cb = sp_dot(v, Q[a])
        fac = -2 * nu[a] * AMAT[a][i]
        ea = [0] * 5
        ea[a] = 1
        for b in range(5):
            if cb[b] == 0:
                continue
            idx = list(nu)
            idx[a] += 1
            idx[b] -= 1
            row[tuple(idx)][0] += fac * cb[b]
        if c0 != 0:
            idx = list(nu)
            idx[a] += 1
            row[tuple(idx)][0] += fac * c0
    return row


# --------------------------------------------------------------------------
# Box machinery
# --------------------------------------------------------------------------
def dot_of(nu):
    return sum(max(n - 1, 0) for n in nu)


def rank_of(nu):
    return sum(max(-n, 0) for n in nu)


def complexity(nu):
    """Laporta ordering key; larger = more complex = eliminated earlier."""
    npos = sum(1 for n in nu if n > 0)
    return (npos, dot_of(nu), rank_of(nu), tuple(nu))


class Reducer:
    """Builds all IBP equations from the seed box {dot<=seed_dot, rank<=seed_rank}
    and reduces targets at rational d values."""

    def __init__(self, seed_dot, seed_rank):
        self.seed_dot = seed_dot
        self.seed_rank = seed_rank
        t0 = time.time()
        rows = []
        lo, hi = -seed_rank, seed_dot + 1
        for nu in itertools.product(range(lo, hi + 1), repeat=5):
            if dot_of(nu) > seed_dot or rank_of(nu) > seed_rank:
                continue
            for i in (0, 1):
                for vi in (0, 1, 2):
                    raw = ibp_row(nu, i, vi)
                    entries = []
                    for idx, (c0, c1) in raw.items():
                        if c0 == 0 and c1 == 0:
                            continue
                        if is_zero_integral(idx):
                            continue
                        entries.append((idx, c0, c1))
                    if entries:
                        rows.append(entries)
        self.rows = rows
        # column set
        cols = set(MASTER_SET)
        for entries in rows:
            for idx, _, _ in entries:
                cols.add(idx)
        self.cols = sorted(cols, key=complexity, reverse=True)
        self.col_id = {c: k for k, c in enumerate(self.cols)}
        self.ncols = len(self.cols)
        self.build_time = time.time() - t0

    def box_covers(self, targets):
        """Check the unknown box (seed box shifted by +-1) covers targets."""
        missing = [t for t in targets
                   if not is_zero_integral(t)
                   and (dot_of(t) > self.seed_dot + 1
                        or rank_of(t) > self.seed_rank + 1)]
        return missing

    def solve_modp(self, dval, p=PRIME):
        """Run sparse Gaussian elimination mod p at d = dval (Fraction).
        Returns (exprs, free_cols): exprs maps pivot column index ->
        dict master-col-id -> value mod p; free_cols = list of free col ids."""
        dnum = dval.numerator % p
        dden = pow(dval.denominator % p, p - 2, p)
        dmod = dnum * dden % p
        col_id = self.col_id
        rows = []
        for entries in self.rows:
            r = {}
            for idx, c0, c1 in entries:
                v = (c0.numerator * pow(c0.denominator % p, p - 2, p)
                     + c1.numerator * pow(c1.denominator % p, p - 2, p) * dmod) % p
                if v:
                    k = col_id[idx]
                    nv = (r.get(k, 0) + v) % p
                    if nv:
                        r[k] = nv
                    elif k in r:
                        del r[k]
            if r:
                rows.append(r)
        n = self.ncols
        master_ids = {col_id[m] for m in MASTER_SET}
        col2rows = defaultdict(set)
        for ri, r in enumerate(rows):
            for k in r:
                col2rows[k].add(ri)
        alive = set(range(len(rows)))
        pivot_row_of_col = {}
        pivot_col_of_row = {}
        queue = list(range(n))   # cols already sorted: most complex first
        qi = 0
        while qi < len(queue):
            c = queue[qi]
            qi += 1
            if c in master_ids or c in pivot_row_of_col:
                continue
            rs = col2rows.get(c)
            if not rs:
                continue
            cand = [r for r in rs if r in alive]
            if not cand:
                # c appears only in pivot rows: release the shortest one
                pr = min(rs, key=lambda r: len(rows[r]))
                oldc = pivot_col_of_row.pop(pr)
                del pivot_row_of_col[oldc]
                alive.add(pr)
                queue.append(oldc)
                cand = [pr]
            pr = min(cand, key=lambda r: len(rows[r]))
            row = rows[pr]
            inv = pow(row[c], p - 2, p)
            if inv != 1:
                for k in row:
                    row[k] = row[k] * inv % p
            pivot_row_of_col[c] = pr
            pivot_col_of_row[pr] = c
            alive.discard(pr)
            for r in rs:
                if r == pr:
                    continue
                rr = rows[r]
                f = rr.get(c)
                if f is None:
                    continue
                del rr[c]
                for k, v in row.items():
                    if k == c:
                        continue
                    nv = (rr.get(k, 0) - f * v) % p
                    if nv:
                        if k not in rr:
                            col2rows[k].add(r)
                        rr[k] = nv
                    else:
                        if k in rr:
                            del rr[k]
                            col2rows[k].discard(r)
            col2rows[c] = {pr}
        exprs = {}
        for c, pr in pivot_row_of_col.items():
            exprs[c] = {k: (-v) % p for k, v in rows[pr].items() if k != c}
        free_cols = [c for c in range(n) if c not in pivot_row_of_col]
        return exprs, free_cols

    def reduce_modp(self, targets, dval, p=PRIME, strict=True):
        """Reduce targets at d=dval mod p. Returns {target: [v1..v8] mod p}
        (values for M1..M8 in order)."""
        missing = self.box_covers(targets)
        if missing:
            raise ValueError("box too small for targets: %r" % (missing,))
        exprs, free_cols = self.solve_modp(dval, p)
        free_nus = sorted(self.cols[c] for c in free_cols)
        if strict and set(free_nus) != MASTER_SET:
            raise RuntimeError(
                "free variables are not the 8 masters at d=%s.\n"
                "free set (%d): %s" % (dval, len(free_nus), free_nus))
        col_id = self.col_id
        mids = [col_id[m] for m in MASTERS]
        out = {}
        for t in targets:
            t = tuple(t)
            if is_zero_integral(t):
                out[t] = [0] * 8
                continue
            if t in MASTER_SET:
                v = [0] * 8
                v[MASTERS.index(t)] = 1 % p
                out[t] = v
                continue
            c = col_id.get(t)
            if c is None or c not in exprs:
                raise RuntimeError("target %s not solved at d=%s" % (t, dval))
            e = exprs[c]
            out[t] = [e.get(m, 0) for m in mids]
        return out


# --------------------------------------------------------------------------
# Rational reconstruction (scalar, mod p -> Q)
# --------------------------------------------------------------------------
class RatrecSuspect(Exception):
    pass


def ratrec_scalar(u, p=PRIME, suspect_ratio=4):
    """Find a/b with b*u == a (mod p), |a|, b <= sqrt(p/2). Returns Fraction.
    Raises RatrecSuspect if the result is suspiciously close to the bound
    (then a second prime / CRT is needed)."""
    u %= p
    if u == 0:
        return Fraction(0)
    bound = isqrt(p // 2)
    r0, r1, t0, t1 = p, u, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 == 0:
        raise RatrecSuspect("t=0 for u=%d" % u)
    g = gcd(r1, t1)
    if g != 1:
        raise RatrecSuspect("gcd!=1 for u=%d" % u)
    if t1 < 0:
        r1, t1 = -r1, -t1
    if abs(r1) > bound // suspect_ratio or t1 > bound // suspect_ratio:
        raise RatrecSuspect("near bound: %d/%d (bound %d)" % (r1, t1, bound))
    return Fraction(r1, t1)


def reduce_to_Q(self, targets, dval, p=PRIME, strict=True):
    """reduce_modp + rational reconstruction of every coefficient."""
    raw = self.reduce_modp(targets, dval, p=p, strict=strict)
    out = {}
    suspects = 0
    for t, vec in raw.items():
        qv = []
        for v in vec:
            try:
                qv.append(ratrec_scalar(v, p))
            except RatrecSuspect:
                suspects += 1
                qv.append(None)
        out[t] = qv
    return out, suspects


Reducer.reduce_to_Q = reduce_to_Q


# --------------------------------------------------------------------------
# Univariate rational-function reconstruction mod p (Newton interp + EEA)
# Polynomials are lists of ints mod p, lowest degree first.
# --------------------------------------------------------------------------
def _pmul(a, b, p):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                r[i + j] = (r[i + j] + ai * bj) % p
    return r


def _padd(a, b, p):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        r[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
    return _ptrim(r)


def _psub(a, b, p):
    n = max(len(a), len(b))
    r = [0] * n
    for i in range(n):
        r[i] = ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
    return _ptrim(r)


def _ptrim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _pdeg(a):
    return len(a) - 1


def _pdivmod(a, b, p):
    a = list(a)
    if not b:
        raise ZeroDivisionError
    db = _pdeg(b)
    invlb = pow(b[-1], p - 2, p)
    q = [0] * max(1, (len(a) - db))
    while len(a) >= len(b) and a:
        k = len(a) - len(b)
        c = a[-1] * invlb % p
        q[k] = c
        for j in range(len(b)):
            a[k + j] = (a[k + j] - c * b[j]) % p
        _ptrim(a)
    return _ptrim(q), a


def _peval(a, x, p):
    r = 0
    for c in reversed(a):
        r = (r * x + c) % p
    return r


def interp_poly(xs, ys, p):
    """Newton interpolation, returns coefficient list mod p."""
    n = len(xs)
    coef = list(ys)          # divided differences in place
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p) % p
    # convert Newton basis to monomial basis
    poly = [coef[0]]
    basis = [1]
    for j in range(1, n):
        basis = _pmul(basis, [(-xs[j - 1]) % p, 1], p)
        poly = _padd(poly, _pmul([coef[j]], basis, p), p)
    return poly


def ratrec_func(xs, ys, p, max_num, max_den):
    """Reconstruct rational function f = num/den with deg num <= max_num,
    deg den <= max_den, from samples f(xs[i]) = ys[i] (all mod p).
    Returns (num, den) normalized with den monic, or None on failure."""
    f = interp_poly(xs, ys, p)
    M = [1]
    for x in xs:
        M = _pmul(M, [(-x) % p, 1], p)
    r0, r1 = M, f
    t0, t1 = [0], [1]
    while _pdeg(r1) > max_num:
        q, r = _pdivmod(r0, r1, p)
        r0, r1, t0, t1 = r1, r, t1, _psub(t0, _pmul(q, t1, p), p)
        if not r1:
            return None
    if not t1 or _pdeg(t1) > max_den:
        return None
    inv = pow(t1[-1], p - 2, p)
    num = [c * inv % p for c in r1]
    den = [c * inv % p for c in t1]
    return _ptrim(num), _ptrim(den)


def poly_modp_to_Q(poly, p=PRIME):
    """Map polynomial coefficients mod p to rationals via ratrec_scalar."""
    return [ratrec_scalar(c, p) for c in poly]


def frac_to_modp(x, p=PRIME):
    return x.numerator % p * pow(x.denominator % p, p - 2, p) % p


# --------------------------------------------------------------------------
# Phase 1 self test
# --------------------------------------------------------------------------
def selftest(log):
    t0 = time.time()
    log("Phase 1 self-test: Laporta engine")
    log("zero sectors (%d of 32): %s" % (
        len(ZERO_SECTORS),
        sorted(''.join(str(a + 1) for a in range(5) if (m >> a) & 1)
               for m in ZERO_SECTORS)))
    red = Reducer(seed_dot=1, seed_rank=2)
    log("box: seeds dot<=1 rank<=2 -> %d equations, %d unknowns (built in %.1fs)"
        % (len(red.rows), red.ncols, red.build_time))
    targets = list(MASTERS) + [(2, 1, 1, 1, 1), (1, 1, 1, 1, 2),
                               (1, -1, 1, 0, 1), (2, 0, 1, 0, 1)]
    dtest = Fraction(11, 2)
    t1 = time.time()
    out, suspects = red.reduce_to_Q(targets, dtest)
    dt = time.time() - t1
    log("reduction at d=%s took %.2fs, ratrec suspects=%d" % (dtest, dt, suspects))
    ok = True
    for i, m in enumerate(MASTERS):
        if out[m] != [Fraction(1 if j == i else 0) for j in range(8)]:
            ok = False
            log("FAIL: master M%d does not reduce to unit vector: %s" % (i + 1, out[m]))
    log("masters reduce to unit vectors: %s" % ("OK" if ok else "FAIL"))
    log("M8 corner = %s reduces to e8: %s" % (MASTERS[7], out[MASTERS[7]]))
    for t in [(2, 1, 1, 1, 1), (1, 1, 1, 1, 2), (1, -1, 1, 0, 1), (2, 0, 1, 0, 1)]:
        log("J%s = %s . M   (at d=%s)" % (t, out[t], dtest))
    log("Phase 1 self-test done in %.1fs" % (time.time() - t0))
    return ok


if __name__ == '__main__':
    lines = []

    def log(msg):
        print(msg)
        lines.append(str(msg))

    ok = selftest(log)
    with open(__file__.rsplit('/', 1)[0] + '/results_phase123.log', 'w', encoding='utf-8') as f:
        f.write("SR212m3 py/ pipeline results (exact arithmetic, prime p = %d)\n" % PRIME)
        f.write("kinematics: msq = 1, s = p^2 = 3/2\n\n")
        f.write('\n'.join(lines) + '\n')
    print("selftest", "PASSED" if ok else "FAILED")
