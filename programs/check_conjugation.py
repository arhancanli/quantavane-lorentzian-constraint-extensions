#!/usr/bin/env python3
"""Control of the signs in the proof of Theorem 1, at one vertex of valence three (floating point).

States: functions of the three segments s_1, s_2, s_3 at v with fixed spins, times polynomials of degree at most two in the
loop holonomies b_12, b_13, b_23, b_ij = s_i a_ij s_j^(-1).  J_I acts at v on s_I and on the loops that contain s_I.
The program builds, from the formulas of Section 2 and without real factors,
  V = |Q|^(1/2),   H = i eps^ijk tr{h_ij, h_k[h_k^-1,V]},   K = i[V,H],
  t = i eps^ijk tr( h_i[h_i^-1,K] h_j[h_j^-1,V] h_k[h_k^-1,K] )
as matrices on states without loops (t leads to degree 0 and 2), once with the numbering (1,2,3) and once with the numbering
(2,1,3), which is the positive one on the mirror graph.  C is complex conjugation of functions.

Checks: C J C^-1 = -J;  C b C^-1 = conj(b);  C H C^-1 = H(mirror);  C t C^-1 = t(mirror);  t is symmetric; H and t are not zero.
Controls, which have to FAIL as symmetries of t: C alone, and C times the parity of the spins on the arcs (the conjugation
that commutes with H).  No proof depends on this program.
"""
import itertools
import sys
import numpy as np
import scipy.sparse as sp

BASE = (1, 1, 2)            # twice the spins on s_1, s_2, s_3
LOOPS = ((0, 1), (0, 2), (1, 2))
TOL = 1e-6


def spin(tj):
    """Spin matrices Jx, Jy, Jz for spin tj/2, basis m = j, j-1, .., -j."""
    j = tj / 2
    m = [j - k for k in range(tj + 1)]
    up = np.zeros((tj + 1, tj + 1))
    for k in range(1, tj + 1):
        up[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return [(up + up.T) / 2, (up - up.T) / 2j, np.diag(m).astype(complex)]


def left(tj):               # action of J on the row index of D(b): [J,b] = -tau b
    return [-a.T for a in spin(tj)]


def cg(tj, tk, A):
    """Coupling of spin tj/2 with spin 1/2 (A = 0: +1/2, A = 1: -1/2) to spin tk/2; matrix (tk+1) x (tj+1)."""
    C = np.zeros((tk + 1, tj + 1))
    j = tj / 2
    for a in range(tj + 1):
        m = j - a
        M = m + (0.5 if A == 0 else -0.5)
        row = int(round(tk / 2 - M))
        if not 0 <= row <= tk:
            continue
        if tk == tj + 1:
            C[row, a] = np.sqrt((j + (m if A == 0 else -m) + 1) / (tj + 1))
        else:
            C[row, a] = -np.sqrt((j - m) / (tj + 1)) if A == 0 else np.sqrt((j + m) / (tj + 1))
    return C


def dims(sec):
    d = [t + 1 for t in BASE]
    for k in sec:
        d += [k + 1, k + 1]
    return d + [2, 2]       # two index spaces: outer trace (in t), inner trace (in H)


def place(d, ops):
    """Tensor product with the matrices ops[position] and identities elsewhere."""
    M = sp.identity(1, format="csr")
    for i, n in enumerate(d):
        M = sp.kron(M, sp.csr_matrix(ops[i]) if i in ops else sp.identity(n), format="csr")
    return M


def J_total(sec, shifts):
    """J_1, J_2, J_3 on sector x C2 x C2; shifts = (outer germ or None, inner germ or None)."""
    d = dims(sec)
    if sec not in _spins:
        J = [[place(d, {I: left(BASE[I])[a]}) for a in range(3)] for I in range(3)]
        for l, (i, k) in enumerate(LOOPS):
            for a in range(3):
                J[i][a] = J[i][a] + place(d, {3 + 2 * l: left(sec[l])[a]})
                J[k][a] = J[k][a] + place(d, {4 + 2 * l: spin(sec[l])[a]})
        _spins[sec] = J
    J = [list(x) for x in _spins[sec]]
    for pos, g in enumerate(shifts):
        if g is not None:
            for a in range(3):
                J[g][a] = J[g][a] + place(d, {9 + pos: spin(1)[a]})
    return J


_vol = {}
_spins = {}


def vol(sec, shifts):
    """|Q|^(1/2), Q = 6 J1.(J2 x J3), block by block in the total magnetic number."""
    key = (sec, shifts)
    if key not in _vol:
        J = J_total(sec, shifts)
        Q = 0
        for a, b, c, s in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (2, 1, 0, -1), (1, 0, 2, -1)):
            Q = Q + s * (J[0][a] @ J[1][b] @ J[2][c])
        Q = 6 * Q.tocsr()
        mz = np.rint(2 * (J[0][2] + J[1][2] + J[2][2]).diagonal().real).astype(int)
        rows, cols, vals = [], [], []
        for m in set(mz.tolist()):
            ix = np.where(mz == m)[0]
            w, U = np.linalg.eigh(Q[ix][:, ix].toarray())
            w = np.where(abs(w) < 1e-9, 0, abs(w))
            rows.append(np.repeat(ix, len(ix)))
            cols.append(np.tile(ix, len(ix)))
            vals.append(((U * np.sqrt(w)) @ U.conj().T).ravel())
        _vol[key] = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=Q.shape)
    return _vol[key]


def mult(l, sec, sec2):
    """The matrix b_l, as an operator from sector sec to sec2 with entries in the inner index space."""
    d, d2 = dims(sec), dims(sec2)
    f = np.sqrt((sec[l] + 1) / (sec2[l] + 1))
    R = 0
    for A, B in itertools.product((0, 1), repeat=2):
        M = sp.identity(1, format="csr")
        for i, n in enumerate(d):
            if i == 3 + 2 * l:
                X = cg(sec[l], sec2[l], A)
            elif i == 4 + 2 * l:
                X = cg(sec[l], sec2[l], B)
            elif i == 10:
                X = np.zeros((2, 2)); X[A, B] = 1
            else:
                X = np.eye(n)
            M = sp.kron(M, sp.csr_matrix(X), format="csr")
        R = R + f * M
    assert R.shape == (int(np.prod(d2)), int(np.prod(d)))
    return R


def loop_minus_inverse(i, k, sec, sec2):
    """h_ik - h_ik^(-1) with values in the inner index space; for SU(2) h^(-1) = e^-1 h^T e with e the antisymmetric matrix."""
    sign = 1
    if (i, k) not in LOOPS:
        i, k, sign = k, i, -1
    b = mult(LOOPS.index((i, k)), sec, sec2)
    n2, n1 = b.shape[0] // 2, b.shape[1] // 2
    E = [[b[np.arange(n2) * 2 + A][:, np.arange(n1) * 2 + B] for B in (0, 1)] for A in (0, 1)]
    inv = sp.bmat([[E[1][1], -E[0][1]], [-E[1][0], E[0][0]]], format="csr")          # in the order index x states
    dirb = sp.bmat(E, format="csr")
    D = (dirb - inv).tocsr()
    p2 = np.arange(2 * n2).reshape(2, n2).T.reshape(-1)
    p1 = np.arange(2 * n1).reshape(2, n1).T.reshape(-1)
    return sign * D[p2][:, p1]


def tr_last(M):
    a, b = M.shape
    return np.einsum("iAjA->ij", M.reshape(a // 2, 2, b // 2, 2))


def grow(sec):
    out = []
    for l in range(3):
        for dk in (1, -1):
            s = list(sec); s[l] += dk
            if s[l] >= 0:
                out.append(tuple(s))
    return out


CYC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def H_block(sec, sec2, outer, num):
    """H from sec to sec2 on states x C2(outer), J of the germ `outer` shifted by the outer index; num = numbering of the germs."""
    l = next(q for q in range(3) if sec[q] != sec2[q])
    R = 0
    for a, b, c in CYC:
        i, k, n = num[a], num[b], num[c]
        if set((i, k)) != set(LOOPS[l]):
            continue
        L = loop_minus_inverse(i, k, sec, sec2)
        W1 = vol(sec, (outer, None)) - vol(sec, (outer, n))
        W2 = vol(sec2, (outer, None)) - vol(sec2, (outer, n))
        R = R + 1j * tr_last((L @ W1 + W2 @ L).toarray())
    return R


def V_outer(sec, outer):
    return tr_last(vol(sec, (outer, None)).toarray()) / 2


def K_block(sec, sec2, outer, num):
    H = H_block(sec, sec2, outer, num)
    return 1j * (V_outer(sec2, outer) @ H - H @ V_outer(sec, outer))


def t_blocks(num, braces=False):
    zero = (0, 0, 0)
    ones = grow(zero)
    sg0 = 1 if braces else -1           # h{h^-1,K} = K + hKh^-1 instead of h[h^-1,K] = K - hKh^-1 in the last place
    X1 = {s: {i: K_block(zero, s, None, num) + sg0 * K_block(zero, s, i, num) for i in range(3)} for s in ones}
    out = {}
    for s in ones:
        Y = {j: V_outer(s, None) - V_outer(s, j) for j in range(3)}
        for s2 in grow(s):
            X2 = {i: K_block(s, s2, None, num) - K_block(s, s2, i, num) for i in range(3)}
            tot = 0
            for a, b, c in itertools.permutations(range(3)):
                sg = 1 if (a, b, c) in CYC else -1
                tot = tot + sg * tr_last(X2[num[a]] @ Y[num[b]] @ X1[s][num[c]])
            out[s2] = out.get(s2, 0) + 1j * tot
    return out


def conj_matrix(sec, index_spaces=0):
    """C = U o (complex conjugation of coefficients), C D_mn = (-1)^(m-n) D_(-m,-n); on the segments i^(2m) e_(-m)."""
    def flip(tj):
        U = np.zeros((tj + 1, tj + 1), complex)
        for a in range(tj + 1):
            U[tj - a, a] = 1j ** (tj - 2 * a)
        return U
    d = dims(sec)[: 9 + index_spaces]
    ops = {I: flip(BASE[I]) for I in range(3)}
    for l in range(3):
        ops[3 + 2 * l] = flip(sec[l])
        ops[4 + 2 * l] = flip(sec[l]).conj()
    return place(d, ops)


def nrm(A):
    return float(np.linalg.norm(A))


def main():
    ok = True

    def report(name, val, good):
        nonlocal ok
        ok = ok and bool(good)
        print(f"{name:<74s} {val:10.3e}  {'ok' if good else 'FAILED'}", flush=True)

    zero = (0, 0, 0)
    # the building blocks
    e = 0.0
    for sec in (zero, (1, 0, 0), (0, 1, 1)):
        U = conj_matrix(sec, 2)
        for I in J_total(sec, (None, None)):
            for a in I:
                e = max(e, abs(U @ a.conj() @ U.conj().T + a).max())
    report("C J C^-1 = -J", e, e < TOL)
    e = 0.0
    for l, sec, sec2 in ((0, zero, (1, 0, 0)), (1, (1, 0, 0), (1, 1, 0)), (0, (1, 0, 0), (2, 0, 0)), (0, (1, 0, 0), zero)):
        b = mult(l, sec, sec2)
        J, J2 = J_total(sec, (None, None)), J_total(sec2, (None, None))
        t = [place(dims(sec2), {10: x}) for x in spin(1)]
        t1 = [place(dims(sec), {10: x}) for x in spin(1)]
        for a in range(3):
            e = max(e, abs(J2[LOOPS[l][0]][a] @ b - b @ J[LOOPS[l][0]][a] + t[a] @ b).max(),
                    abs(J2[LOOPS[l][1]][a] @ b - b @ J[LOOPS[l][1]][a] - b @ t1[a]).max())
        F = np.array([[0, 1], [-1, 0]])                                     # conj(h) = F h F^-1
        U, U2 = conj_matrix(sec, 2), conj_matrix(sec2, 2)
        f1, f2 = place(dims(sec), {10: F}), place(dims(sec2), {10: F})
        e = max(e, abs(U2 @ b.conj() @ U.conj().T - f2 @ b @ f1.T).max())
    report("[J_i,b] = -tau b, [J_k,b] = b tau, C b C^-1 = conj(b)", e, e < TOL)

    num, mir = (0, 1, 2), (1, 0, 2)
    C0 = conj_matrix(zero).toarray()

    def conj(A, sec2):
        return conj_matrix(sec2) @ A.conj() @ C0.conj().T

    # H from degree 0 to degree 1; the outer index space is a spectator there
    h = {s: tr_last(H_block(zero, s, None, num)) / 2 for s in grow(zero)}
    hm = {s: tr_last(H_block(zero, s, None, mir)) / 2 for s in h}
    size = max(nrm(x) for x in h.values())
    report("H is not zero, norm", size, size > 1e-3)
    e = max(nrm(conj(h[s], s) - hm[s]) for s in h) / size
    report("C H C^-1 = H on the mirror graph", e, e < TOL)
    e = max(nrm((-1) ** sum(s) * conj(h[s], s) - h[s]) for s in h) / size
    report("C x parity commutes with H", e, e < TOL)

    t, tm = t_blocks(num), t_blocks(mir)
    size = max(nrm(x) for x in t.values())
    report("t is not zero, norm", size, size > 1e-3)
    e = max(nrm(t[s]) for s in t if sum(s) == 2)
    report("t adds two loops, norm of this part", e, e > 1e-3)
    e = nrm(t[zero] - t[zero].conj().T) / size
    report("t is symmetric (block of degree 0)", e, e < TOL)
    e = max(nrm(conj(t[s], s) - tm[s]) for s in t) / size
    report("C t C^-1 = t on the mirror graph", e, e < TOL)

    e = max(nrm(conj(t[s], s) - t[s]) for s in t) / size
    report("control: C alone does not commute with t, defect", e, e > 0.1)
    e = max(nrm((-1) ** sum(s) * conj(t[s], s) - t[s]) for s in t) / size
    report("control: C x parity does not commute with t, defect", e, e > 0.1)
    tb = t_blocks(num, braces=True)[zero]
    e = nrm(tb - tb.conj().T) / nrm(tb)
    report("control: with braces in the last factor t is not symmetric, defect", e, e > 0.01)
    e = max(nrm((-1) ** sum(s) * conj(t[s], s) + t[s]) for s in t) / size
    report("C x parity anticommutes with t", e, e < TOL)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
