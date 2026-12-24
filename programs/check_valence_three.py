#!/usr/bin/env python3
"""Size of the Lorentzian term at a vertex of valence three with arbitrary spins (floating point).

f = the normalised invariant state with spins j1, j2, j3 on the three segments and spin zero on the arcs.  The program computes t f,
  t = i eps^ijk tr((K - K_i)(V - V_j)(K - K_k)),  K = i[V,H],  H = i eps^ijk tr{b_ij, V - V_k},  V = |Q|^(1/2),  Q = 6 J1.(J2 x J3),
F_i = h_i F h_i^-1, b_ij = h_i a_ij h_j^-1, with three independent arcs a_ij and without real factors, and compares its norm with
(j1 j2 j3)^(3/4) (1+d)^(-9/4), d = the smallest of j1+j2-j3, j2+j3-j1, j3+j1-j2 (Section 6 of the paper).

Method.  t f is a sum of f times polynomials of degree at most two in the loops b_12, b_13, b_23.  Invariant vectors in
V_j1 x V_j2 x V_j3 x U (U = spins of the loops and of the trace indices) are written as vectors of highest weight j3 in V_j1 x V_j2 x U,
and V_j1 x V_j2 is written in the basis |k,m>, |k - j3| <= 5.  So the matrices are small for all spins.  Traces are taken with singlets.

Checks: (1) the eigenvalues of Q on J1+J2+J3 = 1/2 and 1 against the closed formula of Section 6; (2) the norms of the parts of t f for
the spins (1/2,1/2,1) and (1,1/2,1/2) against check_conjugation.py, which uses another method; (3) the exponent of the norm of t f in
s = j1+j2+j3 along three thin families, 9/4 for d = 0 and for d = 1 and 3/2 if two of the three numbers are fixed; (4) at two fixed shapes the
norm changes little while the spins grow; (5) the quotient by the bound does not grow along the families.
The projections on non-zero spin are left out; at the spins of (3) to (5) they act as 1.
How (3) is done.  As in Step 2 of the proof in Section 6 every coefficient of t f along such a family is s^p times a power series in
s^(-1/2).  So the local exponents between s and 4 s are p + b s^(-1/2) + c s^(-1) + ..., and at small s they can be far from p (2.03 for
d = 0, s = 80).  Two Richardson steps remove the terms b and c.  The change in the last step is printed as an estimate of the error.
Controls, which have to fail: the same norms times s^(-1/10) (exponents 2.15 and 1.4) in (3); |eps^ijk| in place of eps^ijk in (4).
The theorem gives upper bounds; that the exponents are attained is an observation of this program.  No proof depends on it.
"""
import itertools
import sys
from math import lgamma, sqrt
import numpy as np
import scipy.sparse as sp
import check_conjugation as cc

LOOPS, CYC, grow = cc.LOOPS, cc.CYC, cc.grow
SING = np.array([0, 1, -1, 0]) / sqrt(2)


def aux_dims(sec, ntr):
    d = []
    for l in sec:
        d += [l + 1, l + 1]
    return d + [2] * ntr


_aux = {}


def aux(sec, ntr):
    """Spin operators on U: loops[I] = part of J_I that acts on the loops, tr[p] = trace index p; and a basis of irreducible parts."""
    key = (sec, ntr)
    if key in _aux:
        return _aux[key]
    d = aux_dims(sec, ntr)
    zero = sp.csr_matrix((int(np.prod(d)),) * 2, dtype=complex)
    loops = [[zero] * 3 for _ in range(3)]
    for l, (i, k) in enumerate(LOOPS):
        for a in range(3):
            loops[i][a] = loops[i][a] + cc.place(d, {2 * l: cc.left(sec[l])[a]})
            loops[k][a] = loops[k][a] + cc.place(d, {2 * l + 1: cc.spin(sec[l])[a]})
    tr = [[cc.place(d, {6 + p: cc.spin(1)[a]}) for a in range(3)] for p in range(ntr)]
    U = [sum((x[a] for x in loops), zero) + sum((x[a] for x in tr), zero) for a in range(3)]
    Up, Um = (U[0] + 1j * U[1]).tocsr(), (U[0] - 1j * U[1]).tocsr()
    wt = np.rint(2 * U[2].diagonal().real).astype(int)
    parts = []                      # (2u, [matrix of the vectors of weight u, u-1, ..., -u])
    for tu in range(wt.max(), -1, -1):
        ix = np.where(wt == tu)[0]
        if not len(ix):
            continue
        up = np.where(wt == tu + 2)[0]
        if len(up):
            M = Up[up][:, ix].toarray()
            _, s, vh = np.linalg.svd(M, full_matrices=True)
            r = int((s > 1e-9).sum())
            B = vh[r:].conj().T
        else:
            B = np.eye(len(ix))
        if B.shape[1] == 0:
            continue
        X = np.zeros((len(wt), B.shape[1]), complex)
        X[ix] = B
        chain = [X]
        for q in range(tu):
            u, nu = tu / 2, tu / 2 - q
            chain.append(Um @ chain[-1] / sqrt(u * (u + 1) - nu * (nu - 1)))
        parts.append((tu, chain))
    _aux[key] = (loops, tr, parts, wt)
    return _aux[key]


class Vertex:
    def __init__(self, j1, j2, j3, Um=4):
        self.j = (j1, j2, j3)
        ks = [j3 + q for q in range(-Um - 1, Um + 2) if abs(j1 - j2) <= j3 + q <= j1 + j2]
        self.km = [(k, j3 + q / 2) for k in ks for q in range(-2 * Um - 4, 2 * Um + 5) if abs(j3 + q / 2) <= k and (k - j3 - q / 2) % 1 == 0]
        self.pos = {x: n for n, x in enumerate(self.km)}
        n = len(self.km)
        Jz, Pp, Pz = (sp.lil_matrix((n, n)) for _ in range(3))
        for (k, m), i in self.pos.items():
            Pz[i, i] = m
            if k > 0:
                Jz[i, i] = m * (k * (k + 1) + j1 * (j1 + 1) - j2 * (j2 + 1)) / (2 * k * (k + 1))
                if (k - 1, m) in self.pos:
                    b = sqrt((k * k - (j1 - j2) ** 2) * ((j1 + j2 + 1) ** 2 - k * k) / (4 * k * k * (4 * k * k - 1)))
                    o = self.pos[k - 1, m]
                    Jz[o, i] = Jz[i, o] = sqrt(k * k - m * m) * b
            if (k, m + 1) in self.pos:
                Pp[self.pos[k, m + 1], i] = sqrt(k * (k + 1) - m * (m + 1))
        Jz, Pp, Pz = Jz.tocsr(), Pp.tocsr(), Pz.tocsr()
        Jp = Jz @ Pp - Pp @ Jz
        self.J1 = [(Jp + Jp.T) / 2, (Jp - Jp.T) / 2j, Jz]
        self.P = [(Pp + Pp.T) / 2, (Pp - Pp.T) / 2j, Pz]
        self.J2 = [p - q for p, q in zip(self.P, self.J1)]
        J, P = self.J1, self.P
        self.W = [J[1] @ P[2] - J[2] @ P[1] - 1j * J[0], J[2] @ P[0] - J[0] @ P[2] - 1j * J[1], J[0] @ P[1] - J[1] @ P[0] - 1j * J[2]]  # J1 x J2
        self.ks, self._b, self._v, self._d, self.asym = ks, {}, {}, {}, 0.0

    def basis(self, sec, ntr):
        """Orthonormal vectors of highest weight j3 in (sum of the |k,m>) x U."""
        key = (sec, ntr)
        if key not in self._b:
            _, _, parts, wt = aux(sec, ntr)
            j3, nU, cols = self.j[2], len(wt), []
            for tu, chain in parts:
                u = tu / 2
                for k in self.ks:
                    if not abs(k - u) <= j3 <= k + u or (k + u - j3) % 1:
                        continue
                    c = []
                    for q in range(tu + 1):
                        nu = u - q
                        m = j3 - nu
                        c.append(None if abs(m) > k else (lgamma(k + m + 1) - lgamma(k - m + 1) + lgamma(u + nu + 1) - lgamma(u - nu + 1)) / 2)
                    top = max(x for x in c if x is not None)
                    c = np.array([0 if x is None else (-1) ** q * np.exp(x - top) for q, x in enumerate(c)])
                    c /= np.linalg.norm(c)
                    X = 0
                    for q in range(tu + 1):
                        if c[q]:
                            e = sp.csr_matrix(([c[q]], ([self.pos[k, j3 - u + q]], [0])), shape=(len(self.km), 1))
                            X = X + sp.kron(e, sp.csr_matrix(chain[q]), format="csr")
                    cols.append(X)
            self._b[key] = sp.hstack(cols, format="csr") if cols else sp.csr_matrix((len(self.km) * nU, 0))
        return self._b[key]

    def Q(self, sec, ntr, att):
        """Q with trace index p added to J_att[p] (att[p] = 0, 1, 2 or None); J1+J2+J3 there = - (indices that are not attached)."""
        loops, tr, _, wt = aux(sec, ntr)
        I = sp.identity(len(self.km), format="csr")
        free = [p for p in range(ntr) if p >= len(att) or att[p] is None]
        B = self.basis(sec, ntr)
        if not free:
            return np.zeros((B.shape[1],) * 2, complex)
        b1, b2 = [list(loops[0]), list(loops[1])]
        for p, g in enumerate(att):
            if g == 0:
                b1 = [x + y for x, y in zip(b1, tr[p])]
            if g == 1:
                b2 = [x + y for x, y in zip(b2, tr[p])]
        t = [sum(tr[p][a] for p in free) for a in range(3)]
        cr = lambda x, y: [x[1] @ y[2] - x[2] @ y[1], x[2] @ y[0] - x[0] @ y[2], x[0] @ y[1] - x[1] @ y[0]]
        c1, c2, c0 = cr(b2, t), cr(t, b1), cr(b1, b2)
        M = sp.kron(I, sum(c0[a] @ t[a] for a in range(3)), format="csr")
        for a in range(3):
            M = M + sp.kron(self.W[a], t[a], format="csr") + sp.kron(self.J1[a], c1[a], format="csr") + sp.kron(self.J2[a], c2[a], format="csr")
        q = -6 * (B.conj().T @ (M @ B)).toarray()
        self.asym = max(self.asym, np.abs(q - q.conj().T).max() / (1 + np.abs(q).max()))
        return (q + q.conj().T) / 2

    def V(self, sec, ntr, att):
        key = (sec, ntr, att)
        if key not in self._v:
            w, X = np.linalg.eigh(self.Q(sec, ntr, att))
            cut = 1e-11 * (np.abs(w).max() if len(w) else 0)
            w = np.where(np.abs(w) <= cut, 0, np.abs(w))
            self._v[key] = (X * np.sqrt(w)) @ X.conj().T
        return self._v[key]

    def singlet(self, sec, ntr):
        """x -> x (tensor) singlet of two more trace indices, in the two bases."""
        I = sp.identity(self.basis(sec, ntr).shape[0], format="csr")
        return (self.basis(sec, ntr + 2).conj().T @ (sp.kron(I, sp.csr_matrix(SING).T, format="csr") @ self.basis(sec, ntr))).toarray()

    def D(self, l, sec, sec2):
        """-i (b - b^-1) for the loop number l, matrix in the third trace index (of four)."""
        if (sec, sec2) in self._d:
            return self._d[sec, sec2]
        F = np.array([[0, 1], [-1, 0]])
        d, d2 = aux_dims(sec, 4), aux_dims(sec2, 4)
        f, R = sqrt((sec[l] + 1) / (sec2[l] + 1)), 0
        for A, Bx in itertools.product((0, 1), repeat=2):
            E = np.zeros((2, 2)); E[A, Bx] = 1
            E = E - F.T @ E.T @ F                               # b^-1 = F^T b^T F
            M = sp.identity(1, format="csr")
            for i, n in enumerate(d):
                X = cc.cg(sec[l], sec2[l], A) if i == 2 * l else cc.cg(sec[l], sec2[l], Bx) if i == 2 * l + 1 else E if i == 8 else np.eye(n)
                M = sp.kron(M, sp.csr_matrix(X), format="csr")
            R = R + f * M
        I = sp.identity(len(self.km), format="csr")
        self._d[sec, sec2] = -1j * (self.basis(sec2, 4).conj().T @ (sp.kron(I, R, format="csr") @ self.basis(sec, 4))).toarray()
        return self._d[sec, sec2]

    def H(self, sec, sec2, i):
        l = next(q for q in range(3) if sec[q] != sec2[q])
        a, b = LOOPS[l]
        c = 3 - a - b
        sign = 1 if (a, b, c) in CYC else -1                    # b_13 = b_31^-1
        D = sign * self.D(l, sec, sec2)
        E1, E2 = self.singlet(sec, 2), self.singlet(sec2, 2)
        return 2 * E2.conj().T @ (D @ self.V(sec, 4, (i, None, c, None)) + self.V(sec2, 4, (i, None, c, None)) @ D) @ E1

    def K(self, sec, sec2, i):
        H = self.H(sec, sec2, i)
        return 1j * (self.V(sec2, 2, (i, None)) @ H - H @ self.V(sec, 2, (i, None)))

    def t(self):
        """Parts of t f for the different spins of the loops; second value: the same with |eps^ijk| (control)."""
        zero = (0, 0, 0)
        out, bad = {}, {}
        E0 = self.singlet(zero, 0)
        for s in grow(zero):
            K0 = self.K(zero, s, None)
            X1 = [K0 - self.K(zero, s, k) for k in range(3)]
            Y = [self.V(s, 2, (None, None)) - self.V(s, 2, (j, None)) for j in range(3)]
            for s2 in grow(s):
                K0b = self.K(s, s2, None)
                X2 = [K0b - self.K(s, s2, i) for i in range(3)]
                E2 = self.singlet(s2, 0).conj().T
                for a, b, c in itertools.permutations(range(3)):
                    z = 2j * E2 @ (X2[a] @ (Y[b] @ (X1[c] @ E0)))
                    out[s2] = out.get(s2, 0) + (z if (a, b, c) in CYC else -z)
                    bad[s2] = bad.get(s2, 0) + z
        return out, bad


def norm(parts):
    return sqrt(sum(np.linalg.norm(x) ** 2 for x in parts.values()))


def smallest(j1, j2, j3):
    return min(j1 + j2 - j3, j2 + j3 - j1, j3 + j1 - j2)


def entry(j1, j2, j3, J, k):
    """Entry of Q between k-1 and k on functions with J1+J2+J3 of spin J, up to a phase: (3/2) a_k."""
    x = ((j1 + j2 + k + 1) * (j2 + k - j1) * (j1 + k - j2) * (j1 + j2 - k + 1)
         * (j3 + J + k + 1) * (J + k - j3) * (j3 + k - J) * (j3 + J - k + 1))
    return 1.5 * sqrt(max(x, 0) / (4 * k * k - 1)) if k > 0.5 else 0.0


def formula_defect(j1, j2, j3):
    """Eigenvalues of Q with one trace index: not attached (J = 0 and 1) and attached to germ 1 (J = 1/2, spin j1 -+ 1/2)."""
    v, zero, e = Vertex(j1, j2, j3), (0, 0, 0), 0.0
    lam = sqrt(entry(j1, j2, j3, 1, j3) ** 2 + entry(j1, j2, j3, 1, j3 + 1) ** 2)
    q = v.Q(zero, 2, (None, None))
    want = sorted([lam, -lam] + [0.0] * (len(q) - 2))
    e = max(e, np.abs(np.linalg.eigvalsh(q) - want).max() / lam)
    want = []
    for x in (j1 + 0.5, j1 - 0.5):
        if x >= 0:
            y = entry(x, j2, j3, 0.5, j3 + 0.5)
            want += [y, -y]
    got = np.linalg.eigvalsh(v.Q(zero, 2, (0, None)))
    # a triangle that does not exist gives an entry zero and fewer states
    want = sorted(want, key=abs, reverse=True)[: len(got)]
    return max(e, np.abs(got - np.sort(want)).max() / max(abs(x) for x in want))


def other_method(base):
    """Norms of the parts of t f from check_conjugation.py, which works on the full space of three spins and loops."""
    cc.BASE = base
    cc._spins.clear()
    cc._vol.clear()
    d = [x + 1 for x in base]
    J = [sum(cc.place(d, {I: cc.left(base[I])[a]}) for I in range(3)).toarray() for a in range(3)]
    _, s, vh = np.linalg.svd(np.vstack(J))
    assert s[-1] < 1e-10 < s[-2]
    return {x: float(np.linalg.norm(y @ vh[-1].conj())) for x, y in cc.t_blocks((0, 1, 2)).items()}


THIN = (
    ("d = 0, j1:j2:j3 = 3:2:5", [(3 * m, 2 * m, 5 * m) for m in (8, 32, 128, 512, 2048, 8192)], 2.25),
    ("d = 1, j1:j2 = 3:2", [(3 * m, 2 * m, 5 * m - 1) for m in (8, 32, 128, 512, 2048, 8192)], 2.25),
    ("d = 1, d' = 6 fixed", [(3.5, m, m + 2.5) for m in (20, 80, 320, 1280, 5120, 20480)], 1.5),
)
SHAPES = (
    ("equal spins", [(m, m, m) for m in (10, 20, 40, 80, 160)]),
    ("shape 3:4:5", [(3 * m, 4 * m, 5 * m) for m in (4, 8, 16, 32, 64)]),
)
TOL = 0.01


def exponents(rows):
    return [np.log(b[1] / a[1]) / np.log(b[0] / a[0]) for a, b in zip(rows, rows[1:])]


def limit(e):
    """Limit of the local exponents e (s grows by the factor 4) without the terms s^(-1/2) and s^(-1); change in the last step."""
    x = [2 * b - a for a, b in zip(e, e[1:])]
    y = [(4 * b - a) / 3 for a, b in zip(x, x[1:])]
    return y[-1], abs(y[-1] - y[-2])


def accepted(rows, want):
    lim, err = limit(exponents(rows))
    return abs(lim - want) < TOL and err < TOL


def main():
    ok = True

    def report(name, val, good):
        nonlocal ok
        ok = ok and bool(good)
        print(f"{name:<86s} {val:10.3e}  {'ok' if good else 'FAILED'}", flush=True)

    for j in ((0.5, 0.5, 1), (1, 1, 1), (3, 2, 4), (5.5, 4, 8.5), (30, 20, 47), (300, 200, 499)):
        e = formula_defect(*j)
        report(f"eigenvalues of Q against the formula, spins {j}", e, e < 1e-9)
    for base in ((1, 1, 2), (2, 1, 1)):
        j = tuple(x / 2 for x in base)
        a, b = Vertex(*j).t()[0], other_method(base)
        e = max(abs(float(np.linalg.norm(a[x])) - b[x]) for x in b) / norm(a)
        report(f"parts of t f against check_conjugation.py, spins {j}", e, e < 1e-7 and set(a) == set(b))
    def family(name, spins):
        rows = []
        for j in spins:
            v = Vertex(*j)
            good, bad = v.t()
            n, d = norm(good), smallest(*j)
            rows.append((sum(j), n, n / ((j[0] * j[1] * j[2]) ** 0.75 * (1 + d) ** -2.25), norm(bad)))
            print(f"  {name}: spins {j}, norm {n:.6e}, quotient by the bound {rows[-1][2]:.5f}", flush=True)
            report("    Q is symmetric", v.asym, v.asym < 1e-9)
        return rows

    for name, spins, want in THIN:
        rows = family(name, spins)
        lim, err = limit(exponents(rows))
        print("  local exponents in s: " + ", ".join(f"{x:.4f}" for x in exponents(rows)), flush=True)
        report(f"  limit of the exponent {lim:.4f}, expected {want}, change in the last step", err, accepted(rows, want))
        lower = [(x[0], x[1] * x[0] ** -0.1) for x in rows]
        report("  control: the norms times s^(-1/10) are rejected, limit", limit(exponents(lower))[0], not accepted(lower, want))
        report("  quotient, last by first value", rows[-1][2] / rows[0][2], rows[-1][2] < 1.05 * rows[0][2])
    for name, spins in SHAPES:
        rows = family(name, spins)
        e = exponents(rows)
        print("  local exponents in s: " + ", ".join(f"{x:.4f}" for x in e), flush=True)
        report("  largest norm by smallest norm", max(x[1] for x in rows) / min(x[1] for x in rows), max(x[1] for x in rows) < 1.1 * min(x[1] for x in rows))
        report("  last local exponent", e[-1], abs(e[-1]) < 0.02)
        report("  quotient, last by first value", rows[-1][2] / rows[0][2], rows[-1][2] < 1.05 * rows[0][2])
        slope = np.log(rows[-1][3] / rows[-2][3]) / np.log(rows[-1][0] / rows[-2][0])
        report("  control: with |eps| the norm grows, exponent", slope, slope > 1)
    last = 0.0
    for d in (0, 1, 2, 4, 8, 16, 32):
        j = (300, 200, 500 - d)
        q = norm(Vertex(*j).t()[0]) / ((j[0] * j[1] * j[2]) ** 0.75 * (1 + d) ** -2.25)
        last = max(last, q)
        print(f"  spins {j}, d = {d}: quotient by the bound {q:.5f}", flush=True)
    print(f"  largest quotient of this family {last:.5f} (printed only)", flush=True)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
