#!/usr/bin/env python3
"""Test of the exchange operator S: S T_v S^(-1) = -T_v and S H_v S^(-1) = -H_v at one vertex (floating point).

The operators commute with multiplication by the holonomies of the arcs.  So the arcs a_ij can be given fixed values in SU(2), and
T(a), H(a) act on functions of the segments h_1, .., h_n.  If p is a permutation of the edges, then
     (S f)(h, a) = f(h', a'),   h'_i = h_p(i) a_p(i)i ,   a'_ij = a_ip(i) a_p(i)p(j) a_p(j)j ,
and S T S^(-1) = -T says:  U(a) T(a') = -T(a) U(a)  with  (U(a) F)(h) = F(h').  The program tests this equation, and the same for H.

A function of (h_1, .., h_n) with spins t_1/2, .., t_n/2 is a matrix F: left index = states at v, right index = states at the points
x_1, .., x_n.  J_i and V act on the left index.  Multiplication by a holonomy acts on both.  h_k Y h_k^(-1) is Y with J_k replaced by
J_k + tau, where tau acts on a new index of dimension two.  All projections on non-zero spin and all factors E^(-1/2) are included.

Vertices: valence three with spins (1, 1/2, 1/2) and the exchange of edges 2 and 3; valence four with spins (1/2, 1/2, 1/2, 1/2), signs
of the tangents t_4 = t_1 + t_2 - t_3, and the exchange of edges 1 and 2.
Controls, which have to fail: the exchange of the edges without the factors a_ij; at valence four the exchange of edges 1 and 3, which does
not reverse all signs; and the equation with + in place of -.  No proof depends on this program.
"""
import itertools
import sys
import numpy as np

TOL = 1e-9
F2 = np.array([[0, 1], [-1, 0]])
rng = np.random.default_rng(7)


def spin(t):
    m = np.arange(t, -t - 1, -2) / 2
    j = t / 2
    up = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1) if t else np.zeros((1, 1))
    return [(up + up.T) / 2, (up - up.T) / 2j, np.diag(m).astype(complex)]


def group(theta, t):
    """matrix of exp(i theta.J) in the representation of spin t/2"""
    w, U = np.linalg.eigh(sum(x * s for x, s in zip(theta, spin(t))))
    return (U * np.exp(1j * w)) @ U.conj().T


def cg(t, T, A):
    """coupling of spin 1/2 (A = 0: up, 1: down) with spin t/2 to spin T/2, matrix (T+1) x (t+1)"""
    C = np.zeros((T + 1, t + 1))
    j = t / 2
    for a in range(t + 1):
        m = j - a
        row = int(round(T / 2 - m - (0.5 if A == 0 else -0.5)))
        if 0 <= row <= T:
            if T == t + 1:
                C[row, a] = np.sqrt((j + (m if A == 0 else -m) + 1) / (t + 1))
            else:
                C[row, a] = -np.sqrt((j - m) / (t + 1)) if A == 0 else np.sqrt((j + m) / (t + 1))
    return C


def kron(ops):
    M = np.ones((1, 1))
    for x in ops:
        M = np.kron(M, x)
    return M


class Vertex:
    def __init__(self, tangents):
        self.n = len(tangents)
        self.sigma = {}
        for q in itertools.permutations(range(self.n), 3):
            self.sigma[q] = int(np.sign(round(np.linalg.det(np.array([tangents[i] for i in q], float)), 9)))
        self.triples = [q for q in itertools.combinations(range(self.n), 3) if self.sigma[q]]
        self.vol, self.wei, self.hb, self.kb = {}, {}, {}, {}

    def J(self, t, shifts):
        """J_i on (left states at v) x C2 for each shift; shifts = germs whose J gets an additional spin 1/2"""
        d = [x + 1 for x in t] + [2] * len(shifts)
        out = [[kron([-spin(t[i])[a].T if k == i else np.eye(n) for k, n in enumerate(d)]) for a in range(3)] for i in range(self.n)]
        for pos, g in enumerate(shifts):
            for a in range(3):
                out[g][a] = out[g][a] + kron([spin(1)[a] if k == self.n + pos else np.eye(n) for k, n in enumerate(d)])
        return out

    def V(self, t, shifts=()):
        if (t, shifts) not in self.vol:
            J = self.J(t, shifts)
            Q = 0
            for i, j, k in self.triples:
                s = self.sigma[i, j, k]
                Q = Q + 6 * s * sum(J[i][a] @ (J[j][(a + 1) % 3] @ J[k][(a + 2) % 3] - J[j][(a + 2) % 3] @ J[k][(a + 1) % 3]) for a in range(3))
            w, U = np.linalg.eigh(Q)
            w = np.where(abs(w) < 1e-9, 0, abs(w))
            self.vol[t, shifts] = (U * np.sqrt(w)) @ U.conj().T
        return self.vol[t, shifts]

    def weight(self, D, t, outer=None):
        """p_D E^(-1/2) on (left states) or, with J_outer shifted, on (left states) x C2"""
        def number(z):                  # z = set of the germs with spin zero
            e = sum(not z & set(q) for q in self.triples)
            return e ** -0.5 if e and not z & set(D) else 0.0
        z = {i for i in range(self.n) if t[i] == 0}
        dim = int(np.prod([x + 1 for x in t]))
        if outer is None:
            return number(z) * np.eye(dim)
        if (D, t, outer) not in self.wei:
            J = self.J(t, (outer,))[outer]
            w, U = np.linalg.eigh(sum(a @ a for a in J))
            c = np.where(w < 0.1, number(z | {outer}), number(z - {outer}))
            self.wei[D, t, outer] = (U * c) @ U.conj().T
        return self.wei[D, t, outer]

    def loop_left(self, i, j, t, T):
        """left part of h_i a h_j^(-1): matrices [A][B]"""
        def one(A, B):
            r = 0
            for b in range(2):
                if F2[b, B]:
                    r = r + F2[b, B] * kron([cg(t[k], T[k], A) if k == i else cg(t[k], T[k], b) if k == j else np.eye(t[k] + 1) for k in range(self.n)])
            return r
        return [[one(A, B) for B in range(2)] for A in range(2)]

    def loop_right(self, i, j, a, t, T):
        inv = np.linalg.inv(F2)
        f = np.sqrt((t[i] + 1) * (t[j] + 1) / ((T[i] + 1) * (T[j] + 1)))
        r = 0
        for C, D, d in itertools.product(range(2), repeat=3):
            if inv[D, d]:
                r = r + f * a[C, D] * inv[D, d] * kron([cg(t[k], T[k], C) if k == i else cg(t[k], T[k], d) if k == j else np.eye(t[k] + 1) for k in range(self.n)])
        return r

    def H(self, i, j, t, T, outer=None):
        """left part of the terms of H_v with the loop (i, j), from spins t to spins T"""
        key = (i, j, t, T, outer)
        if key in self.hb:
            return self.hb[key]
        o = 1 if outer is None else 2
        sh = () if outer is None else (outer,)
        L = [[np.kron(x, np.eye(o)) for x in row] for row in self.loop_left(i, j, t, T)]
        d, dT = L[0][0].shape[1], L[0][0].shape[0]
        R = np.zeros((dT, d), complex)
        for k in range(self.n):
            s = self.sigma.get((i, j, k), 0)
            if not s:
                continue
            D = tuple(sorted((i, j, k)))
            X = np.kron(self.V(t, sh), np.eye(2)) - self.V(t, sh + (k,))
            Y = np.kron(self.V(T, sh), np.eye(2)) - self.V(T, sh + (k,))
            X, Y = X.reshape(d, 2, d, 2), Y.reshape(dT, 2, dT, 2)
            r = 0
            for A in range(2):
                for B in range(2):
                    r = r + L[A][B] @ X[:, B, :, A] + Y[:, A, :, B] @ L[B][A]
            R = R + 1j * s * self.weight(D, T, outer) @ r @ self.weight(D, t, outer)
        self.hb[key] = R
        return R

    def XK(self, m, i, j, t, T):
        """h_m [h_m^(-1), K], left part, loop (i, j), as array (left, 2, left, 2)"""
        key = (m, i, j, t, T)
        if key not in self.kb:
            H0 = self.H(i, j, t, T)
            K0 = 1j * (self.V(T) @ H0 - H0 @ self.V(t))
            H1 = self.H(i, j, t, T, m)
            K1 = 1j * (self.V(T, (m,)) @ H1 - H1 @ self.V(t, (m,)))
            self.kb[key] = (np.kron(K0, np.eye(2)) - K1).reshape(H0.shape[0], 2, H0.shape[1], 2)
        return self.kb[key]

    def loops(self, t):
        """all (i, j, new spins) that one loop can produce"""
        for i, j in itertools.permutations(range(self.n), 2):
            for x, y in itertools.product((1, -1), repeat=2):
                T = list(t)
                T[i] += x
                T[j] += y
                if min(T) >= 0:
                    yield i, j, tuple(T)

    def apply_H(self, a, t, f):
        out = {}
        for i, j, T in self.loops(t):
            out[T] = out.get(T, 0) + self.H(i, j, t, T) @ f @ self.loop_right(i, j, a[i, j], t, T).T
        return out

    def apply_T(self, a, t, f, targets):
        """T(a) f for f with spins t, only the parts with spins in targets"""
        out = {}
        for i, j, m in self.loops(t):
            g = f @ self.loop_right(i, j, a[i, j], t, m).T
            for i2, j2, T in self.loops(m):
                if T not in targets:
                    continue
                r = 0
                for (p, q, s), sg in self.sigma.items():
                    if sg:
                        D = tuple(sorted((p, q, s)))
                        w = self.weight(D, T)[0, 0] * self.weight(D, t)[0, 0]
                        if w == 0:
                            continue
                        dm = self.V(m).shape[0]
                        Y = (np.kron(self.V(m), np.eye(2)) - self.V(m, (q,))).reshape(dm, 2, dm, 2)
                        Z = np.tensordot(Y, self.XK(s, i, j, t, m), axes=((2, 3), (0, 1)))
                        r = r + 1j * sg * w * np.einsum("aAbB,bBcA->ac", self.XK(p, i2, j2, m, T), Z)
                if not np.isscalar(r):
                    out[T] = out.get(T, 0) + r @ g @ self.loop_right(i2, j2, a[i2, j2], m, T).T
        return out


def move(p, right, t, f):
    """F(h_1, ..) -> F(h_p(1) b_1, ..), b_i given by its matrices right[i](t_i); returns the new spins and the new coefficients"""
    n = len(t)
    d = [x + 1 for x in t]
    F = f.reshape(d + d)
    for i in range(n):
        F = np.moveaxis(np.tensordot(right[i](t[i]), F, axes=(1, n + i)), 0, n + i)
    pos = [0] * n
    for i in range(n):
        pos[p[i]] = i                   # the variable h_p(i) carries now the spin t_i
    F = F.transpose(pos + [n + i for i in pos])
    T = tuple(t[i] for i in pos)
    D = int(np.prod(d))
    return T, F.reshape(D, D)


def test(tangents, p, t, targets, with_arcs=True):
    """sizes of U(a) X(a') f + X(a) U(a) f and of the same with -, relative to the size of X(a) U(a) f, for X = H and X = T"""
    n = len(t)
    v = Vertex(tangents)
    th = {}
    for i, j in itertools.combinations(range(n), 2):
        th[i, j] = rng.normal(size=3)
        th[j, i] = -th[i, j]
    a = {q: group(x, 1) for q, x in th.items()}
    one = np.eye(2)
    A = lambda i, j: one if i == j else a[i, j]
    if with_arcs:
        a2 = {(i, j): A(i, p[i]) @ A(p[i], p[j]) @ A(p[j], j) for i, j in a}
        right = [(lambda s, i=i: np.eye(s + 1) if p[i] == i else group(th[p[i], i], s)) for i in range(n)]
    else:
        a2 = {(i, j): a[i, j] for i, j in a}
        right = [(lambda s: np.eye(s + 1)) for _ in range(n)]
    d = int(np.prod([x + 1 for x in t]))
    f = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    t1, f1 = move(p, right, t, f)
    res = []
    for name in ("H", "T"):
        if name == "H":
            left, rightside = v.apply_H(a2, t, f), v.apply_H(a, t1, f1)
        else:
            left, rightside = v.apply_T(a2, t, f, targets), v.apply_T(a, t1, f1, {move(p, right, s, np.zeros((int(np.prod([x + 1 for x in s])),) * 2))[0] for s in targets})
        plus = minus = size = 0.0
        for s, g in left.items():
            s1, g1 = move(p, right, s, g)
            r = rightside.get(s1, 0 * g1)
            plus += np.linalg.norm(g1 + r) ** 2
            minus += np.linalg.norm(g1 - r) ** 2
            size += np.linalg.norm(r) ** 2
        res.append((plus ** .5 / size ** .5, minus ** .5 / size ** .5, size ** .5))
    if n == 3 and with_arcs:            # H and T are symmetric: <f, X f> is real for the same spins
        tf = v.apply_T(a, t, f, {t})[t]
        res.append((abs(np.vdot(f, tf).imag) / np.linalg.norm(f) / np.linalg.norm(tf), 0, np.linalg.norm(tf)))
    return res


def main():
    ok = True

    def report(name, val, good):
        nonlocal ok
        ok = ok and bool(good)
        print(f"{name:<86s} {val:10.3e}  {'ok' if good else 'FAILED'}", flush=True)

    e = np.eye(3)
    three, four = [e[0], e[1], e[2]], [e[0], e[1], e[2], e[0] + e[1] - e[2]]
    s3, s4 = (2, 1, 1), (1, 1, 1, 1)
    g3 = {(2, 1, 1), (2, 2, 2), (3, 2, 1), (3, 1, 2), (4, 2, 2), (4, 1, 1), (2, 3, 1)}
    g4 = {(1, 1, 1, 1), (2, 2, 1, 1), (3, 1, 1, 1), (2, 1, 2, 1)}
    r = test(three, (0, 2, 1), s3, g3)
    report("valence 3: size of T f", r[1][2], r[1][2] > 1e-3)
    report("valence 3: S H S^-1 = -H, relative defect", r[0][0], r[0][0] < TOL)
    report("valence 3: S T S^-1 = -T, relative defect", r[1][0], r[1][0] < TOL)
    report("valence 3: T is symmetric, imaginary part of <f,Tf>", r[2][0], r[2][0] < TOL)
    report("control: S T S^-1 = +T, relative defect", r[1][1], r[1][1] > .1)
    r = test(three, (0, 2, 1), s3, g3, with_arcs=False)
    report("control: exchange without the arcs, H, relative defect", r[0][0], r[0][0] > .1)
    report("control: exchange without the arcs, T, relative defect", r[1][0], r[1][0] > .1)
    r = test(four, (1, 0, 2, 3), s4, g4)
    report("valence 4: size of T f", r[1][2], r[1][2] > 1e-3)
    report("valence 4: S H S^-1 = -H, relative defect", r[0][0], r[0][0] < TOL)
    report("valence 4: S T S^-1 = -T, relative defect", r[1][0], r[1][0] < TOL)
    r = test(four, (2, 1, 0, 3), s4, g4)
    report("control: valence 4, a transposition that does not reverse all signs, H", r[0][0], r[0][0] > .1)
    report("control: valence 4, a transposition that does not reverse all signs, T", r[1][0], r[1][0] > .1)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
