#!/usr/bin/env python3
"""Which vertices have a permutation of the edges that reverses all signs?  Exact integer arithmetic, Python 3 only.

The tangents t_1, .., t_n of the edges at a vertex are vectors in R^3, and sigma_IJK is the sign of det(t_I, t_J, t_K).
A permutation p of {1, .., n} REVERSES the vertex if sigma_p(I)p(J)p(K) = -sigma_IJK for all I, J, K.

Part 1.  Valence four.  If not all signs vanish, three tangents are a basis, after renumbering t_1, t_2, t_3.  The signs then depend
         only on the signs of the coordinates of t_4.  All 26 cases are tried, with transpositions only.
Part 2.  Valence five.  Take t_1, t_2, t_3 as basis, and scale the basis vectors so that t_4 has coordinates 0, 1, -1.  The signs
         depend on t_5 = (a, b, c) only through the signs of a, b, c and the order of the numbers a s_1, b s_2, c s_3 for t_4 = (s_1, s_2, s_3).
         All cases occur with a, b, c in {-3, .., 3}.  All are tried, with all 120 permutations.
         One example with dependent triples without such a permutation is checked separately (it has a proof by hand in the paper).
Part 3.  Valence six.  One vertex with independent triples for which none of the 720 permutations works.
Part 4.  Classes of sign patterns under permutations, independent triples.  Comparison with Table 3 of J. Brunnemann and D. Rideout,
         arXiv:1003.2348: 16, 384, 23808 patterns and 3, 4, 41 classes at valence 4, 5, 6.  At valence six the patterns come from random
         integer vectors with a fixed seed; the number of classes that contain the negatives of their patterns is an observation.
Control. The identity must not reverse any vertex, and at valence four a transposition chosen without looking at the signs must fail
         in some cases.
"""
import itertools
import random
import sys


def det(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0]))


def sgn(x):
    return (x > 0) - (x < 0)


def signs(t):
    return {q: sgn(det(t[q[0]], t[q[1]], t[q[2]])) for q in itertools.combinations(range(len(t)), 3)}


def value(s, i, j, k):
    """sigma_ijk for any order of different indices"""
    q = (i, j, k)
    odd = (q[0] > q[1]) + (q[0] > q[2]) + (q[1] > q[2])
    return s[tuple(sorted(q))] * (-1) ** odd


def reverses(s, p):
    return all(value(s, p[i], p[j], p[k]) == -x for (i, j, k), x in s.items())


def transpositions(n):
    for i, j in itertools.combinations(range(n), 2):
        p = list(range(n))
        p[i], p[j] = j, i
        yield tuple(p)


def orbit(s, n):
    """all sign patterns that come from s by a permutation, as tuples"""
    keys = list(itertools.combinations(range(n), 3))
    full = {q: value(s, *q) for q in itertools.permutations(range(n), 3)}
    return {tuple(full[p[i], p[j], p[k]] for i, j, k in keys) for p in itertools.permutations(range(n))}


def classes(patterns, n):
    """number of patterns, of classes, and of classes that contain the negatives of their patterns"""
    keys = list(itertools.combinations(range(n), 3))
    left, count, mirror = set(patterns), 0, 0
    total = 0
    while left:
        x = next(iter(left))
        o = orbit(dict(zip(keys, x)), n)
        count += 1
        mirror += tuple(-y for y in x) in o
        total += len(o)
        left -= o
    return total, count, mirror


BASIS = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def main():
    ok = True

    def report(name, val, good):
        nonlocal ok
        ok = ok and good
        print(f"{name:<98s} {val:>6}  {'ok' if good else 'FAILED'}")

    four = [signs(BASIS + [t]) for t in itertools.product((-1, 0, 1), repeat=3) if any(t)]
    report("valence 4: cases", len(four), len(four) == 26)
    report("valence 4: cases without a transposition that reverses all signs",
           sum(not any(reverses(s, p) for p in transpositions(4)) for s in four),
           all(any(reverses(s, p) for p in transpositions(4)) for s in four))
    n = sum(not reverses(s, (1, 0, 2, 3)) for s in four)
    report("control: valence 4, cases in which the fixed transposition (12) fails", n, n > 0)
    report("control: valence 4, cases reversed by the identity", sum(reverses(s, (0, 1, 2, 3)) for s in four),
           not any(reverses(s, (0, 1, 2, 3)) for s in four))

    patterns = {}
    for t4 in itertools.product((-1, 0, 1), repeat=3):
        if any(t4):
            for t5 in itertools.product(range(-3, 4), repeat=3):
                if any(t5):
                    s = signs(BASIS + [t4, t5])
                    patterns.setdefault(tuple(s.values()), (s, t4, t5))
    perms = list(itertools.permutations(range(5)))
    indep = [x for x in patterns.values() if all(x[0].values())]
    bad = [x for x in patterns.values() if not any(reverses(x[0], p) for p in perms)]
    report("valence 5: different sign patterns", len(patterns), len(patterns) > 0)
    report("valence 5: patterns with all triples independent", len(indep), len(indep) > 0)
    b = sum(all(x[0].values()) for x in bad)
    report("valence 5: of these, without a permutation that reverses all signs", b, b == 0)
    inv = [p for p in perms if all(p[p[i]] == i for i in range(5))]
    c = sum(not any(reverses(x[0], p) for p in inv) for x in indep)
    report("valence 5: of these, without such a permutation that is its own inverse", c, c == 0)

    def equal_pair(t):
        """two tangents with the same direction"""
        return any(sgn(t[i][0]) == sgn(t[j][0]) and sgn(t[i][1]) == sgn(t[j][1]) and sgn(t[i][2]) == sgn(t[j][2])
                   and t[i][0] * t[j][1] == t[i][1] * t[j][0] and t[i][0] * t[j][2] == t[i][2] * t[j][0]
                   and t[i][1] * t[j][2] == t[i][2] * t[j][1] for i, j in itertools.combinations(range(5), 2))

    print(f"valence 5: patterns with dependent triples and no such permutation: {len(bad)}")
    d = sum(not equal_pair(BASIS + [x[1], x[2]]) for x in bad)
    print(f"valence 5: of these, with five different directions of the tangents: {d}")
    if bad:
        x = bad[0]
        print("   an example: t_4 =", x[1], " t_5 =", x[2])
    for x in bad:
        if not equal_pair(BASIS + [x[1], x[2]]):
            print("   with five different directions: t_4 =", x[1], " t_5 =", x[2], " vanishing signs:",
                  [tuple(i + 1 for i in q) for q, v in x[0].items() if v == 0])
            break

    x = signs([(1, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1)])
    b = sum(reverses(x, p) for p in perms)
    report("valence 5, tangents (1,0,0) twice, (1,1,0), (0,1,0), (0,0,1): such permutations", b, b == 0)

    s6 = signs(SIX)
    report("valence 6, example: triples with dependent tangents", sum(v == 0 for v in s6.values()), all(s6.values()))
    k = sum(reverses(s6, p) for p in itertools.permutations(range(6)))
    report("valence 6, example: permutations that reverse all signs", k, k == 0)

    for n, pats, want in ((4, [tuple(x.values()) for x in four if all(x.values())], (16, 3)),
                          (5, [tuple(x[0].values()) for x in indep], (384, 4))):
        both = set(pats) | {tuple(-y for y in x) for x in pats}
        t, c, m = classes(both, n)
        report(f"valence {n}: sign patterns", t, t == want[0])
        report(f"valence {n}: classes under permutations", c, c == want[1])
        report(f"valence {n}: classes that contain the negatives of their patterns", m, m == c)
    random.seed(12)
    seen = set()
    for _ in range(30000):
        v = signs([tuple(random.randint(-9, 9) for _ in range(3)) for _ in range(6)])
        if all(v.values()):
            seen.add(tuple(v.values()))
    t, c, m = classes(seen, 6)
    report("valence 6: sign patterns in the classes found", t, t == 23808)
    report("valence 6: classes found", c, c == 41)
    print(f"valence 6: classes that contain the negatives of their patterns: {m}")
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS FAILED")
    return 0 if ok else 1


SIX = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (1, -2, -1), (-1, 1, 3)]

if __name__ == "__main__":
    sys.exit(main())
