# Checks the theorems of "Counting well-aligned pairs of permutations and translation classes of Bruhat intervals"
# on small cases, from the definitions of Section 1. Python 3.8 or later, no packages. The last line has to be
# CONFIRMED. If anything is wrong, the program stops with an error before that.
#
# A permutation w is the tuple (w(1), ..., w(n)). A matching is the tuple of its chords (opener, closer) on the
# points 1, ..., 2n, sorted by the closers. So chord number c is the entry c - 1.
from itertools import permutations
from math import comb
import time

START = time.time()


def check(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


def say(text):
    print("%5.1f s  %s" % (time.time() - START, text), flush=True)


# ---------------------------------------------------------------- Part 1: well-aligned pairs

def delta(w):
    """delete the letter 1 and lower the other letters by 1"""
    return tuple(a - 1 for a in w if a != 1)


def aligned(v, w):
    i, j = v.index(1), w.index(1)
    return i <= j and all(v[t] < v[t + 1] for t in range(i, j))


def well_aligned(v, w):
    while v:
        if not aligned(v, w):
            return False
        v, w = delta(v), delta(w)
    return True


def insertions(w):
    """all permutations u with delta(u) = w"""
    u = tuple(a + 1 for a in w)
    return [u[:i] + (1,) + u[i:] for i in range(len(u) + 1)]


def predicted(nmax):
    """W_0, ..., W_nmax from the differential equation W'(2 - W) = W^2, W(0) = 1"""
    a = [1]
    for m in range(nmax):
        a.append(sum(comb(m, i) * a[i] * a[m - i] for i in range(m + 1))
                 + sum(comb(m, i) * a[i + 1] * a[m - i] for i in range(m)))
    return a


def part1():
    W = predicted(7)
    pairs = []
    for n in range(1, 7):
        S = list(permutations(range(1, n + 1)))
        pairs = [(v, w) for v in S for w in S if well_aligned(v, w)]
        check(len(pairs) == W[n], "number of well-aligned pairs for n = %d" % n)
        if n == 3:
            for v in S:
                print("         v = %d%d%d: %d of the 17 pairs" % (v + (sum(a == v for a, b in pairs),)))
    seven = sum(aligned(a, b) for v, w in pairs for a in insertions(v) for b in insertions(w))
    check(seven == W[7], "number of well-aligned pairs for n = 7")
    say("well-aligned pairs for n = 1, ..., 7: %s, as the differential equation says" % W[1:])


# ---------------------------------------------------------------- Part 2: translation classes of Bruhat intervals

# numbers of circular planar electrical networks with n boundary vertices and 0, 1, 2, ... edges in a critical
# representative: the table at the end of Section 4.3 of Alman, Lian and Tran, arXiv:1309.2697v1
NETWORKS = {
    1: [1],
    2: [1, 1],
    3: [1, 3, 3, 1],
    4: [1, 6, 14, 16, 10, 4, 1],
    5: [1, 10, 40, 85, 110, 97, 65, 35, 15, 5, 1],
    6: [1, 15, 90, 295, 609, 873, 948, 840, 636, 421, 246, 126, 56, 21, 6, 1],
    7: [1, 21, 175, 805, 2366, 4872, 7567, 9459, 10031, 9359, 7861, 6027, 4249, 2765, 1661, 917, 462, 210, 84,
        28, 7, 1],
}


def a111088(nmax):
    """the recurrence that defines the sequence A111088 of the OEIS"""
    a = [1, 1, 2, 8]
    for n in range(4, nmax + 1):
        a.append(2 * (n - 1) * a[n - 1] + sum((j - 1) * a[j] * a[n - j] for j in range(2, n - 1)))
    return a


def length(w):
    n = len(w)
    return sum(w[i] > w[j] for i in range(n) for j in range(i + 1, n))


def dominant(w):
    n = len(w)
    return not any(w[i] < w[k] < w[j] for i in range(n) for j in range(i + 1, n) for k in range(j + 1, n))


def exchange(w, i, j):
    """w times the transposition of the positions i and j (counted from 0)"""
    u = list(w)
    u[i], u[j] = u[j], u[i]
    return tuple(u)


class Bruhat:
    """the Bruhat order on S_n: the transitive closure of the covers u < ut with length(ut) = length(u) + 1.
    Sets of permutations are stored as the bits of an integer."""

    def __init__(self, n):
        self.n = n
        self.S = list(permutations(range(1, n + 1)))
        self.number = {w: k for k, w in enumerate(self.S)}
        self.length = [length(w) for w in self.S]
        self.transpositions = [(i, j) for i in range(n) for j in range(i + 1, n)]
        N = len(self.S)
        self.lower = [[] for _ in range(N)]          # lower[y] = all (x, t) with x covered by y = xt
        for x, w in enumerate(self.S):
            for t, (i, j) in enumerate(self.transpositions):
                y = self.number[exchange(w, i, j)]
                if self.length[y] == self.length[x] + 1:
                    self.lower[y].append((x, t))
        order = sorted(range(N), key=lambda x: self.length[x])
        self.down = [0] * N                          # down[w] = {x : x <= w}
        self.up = [0] * N                            # up[v] = {x : x >= v}
        for y in order:
            self.down[y] = 1 << y
            for x, t in self.lower[y]:
                self.down[y] |= self.down[x]
        for y in reversed(order):
            self.up[y] |= 1 << y
            for x, t in self.lower[y]:
                self.up[x] |= self.up[y]


def members(bits):
    text = bin(bits)[:1:-1]
    k = text.find("1")
    while k >= 0:
        yield k
        k = text.find("1", k + 1)


def matching_of(v, w):
    """the chords given by the boundary of the diagram of v and by the points of w; None if a chord would have its
    closer before its opener"""
    n = len(v)
    diagram = {(v[j], i + 1) for i in range(n) for j in range(i + 1, n) if v[i] > v[j]}
    rows = [sum((r, c) in diagram for c in range(1, n + 1)) for r in range(1, n + 1)]
    check(all((r, c) in diagram for r in range(1, n + 1) for c in range(1, rows[r - 1] + 1))
          and rows == sorted(rows, reverse=True), "the diagram of a dominant permutation is a partition")
    opener, closer, point, column = {}, {}, 0, 0
    for r in range(n, 0, -1):                        # from the lower left corner to the upper right corner
        while column < rows[r - 1]:
            column += 1
            point += 1
            closer[column] = point
        point += 1
        opener[r] = point
    while column < n:
        column += 1
        point += 1
        closer[column] = point
    chords = tuple((opener[w[c - 1]], closer[c]) for c in range(1, n + 1))
    return chords if all(o < c for o, c in chords) else None


def crossing_graph(M):
    n = len(M)
    return frozenset((c, d) for c in range(n) for d in range(c + 1, n) if M[c][0] < M[d][0] < M[c][1])


def partners(M):
    p = [0] * (2 * len(M) + 1)
    for o, c in M:
        p[o], p[c] = c, o
    return p


def stable(p, a, b):
    return all(a <= p[t] <= b for t in range(a, b + 1))


def canonical(M):
    """no stable segment is directly followed by an opener"""
    p = partners(M)
    return not any(stable(p, a, o - 1) for o, c in M for a in range(o - 2, 0, -2))


def full(M):
    """no dividing line: for i < j some chord joins the points 2i, ..., 2j - 1 to the others"""
    p, n = partners(M), len(M)
    return not any(stable(p, 2 * i, 2 * j - 1) for i in range(1, n + 1) for j in range(i + 1, n + 1))


def phi(word):
    """the bijection of Section 6 for a matching that is written as the word of the names of its chords"""
    if not word:
        return ()
    ends = {}
    for t, name in enumerate(word):
        ends.setdefault(name, []).append(t)
    T, todo = {word[-1]}, [word[-1]]
    while todo:
        a, b = ends[todo.pop()]
        for name, (c, d) in ends.items():
            if name not in T and (a < c < b < d or c < a < d < b):
                T.add(name)
                todo.append(name)
    runs, points, run, seen = [], [], [], set()
    for name in word:
        if name not in T:
            run.append(name)
            continue
        if name in seen:
            runs.append(tuple(run))
        else:
            check(not run, "a run of a canonical matching directly in front of an opener")
        run = []
        seen.add(name)
        points.append(name)
    out = []
    for t, name in enumerate(points):
        if t % 2 == 0:
            out.extend(phi(runs[t // 2]))
        out.append(name)
    return tuple(out)


def word_of(M):
    word = [0] * (2 * len(M))
    for name, (o, c) in enumerate(M):
        word[o - 1] = word[c - 1] = name
    return tuple(word)


def matching_of_word(word):
    first, chords = {}, []
    for t, name in enumerate(word, 1):
        if name in first:
            chords.append((first[name], t))
        else:
            first[name] = t
    return tuple(chords)


def by_size(graphs, n):
    sizes = [0] * (n * (n - 1) // 2 + 1)
    for X in graphs:
        sizes[len(X)] += 1
    return sizes


def part2():
    A = a111088(7)
    for n in range(1, 7):
        B = Bruhat(n)
        dominants = [v for v in B.S if dominant(v)]
        classes, names, intervals, T = {}, {}, 0, len(B.transpositions)
        for v in dominants:
            a = B.number[v]
            inverse = [0] * (n + 1)
            for i, value in enumerate(v):
                inverse[value] = i + 1
            # pairs[y] = the set of all (v^{-1}x, v^{-1}y) with x covered by y and x >= v, as bits
            pairs = {}
            for y in members(B.up[a]):
                bits = 0
                for x, t in B.lower[y]:
                    if B.up[a] >> x & 1:
                        bits |= 1 << (B.number[tuple(inverse[value] for value in B.S[x])] * T + t)
                pairs[y] = bits
            for b, w in enumerate(B.S):
                M = matching_of(v, w)
                check((M is not None) == bool(B.up[a] >> b & 1), "Lemma 3.1 for n = %d" % n)
                if M is None:
                    continue
                check(well_aligned(v, w), "v <= w with v dominant, but not well-aligned")
                intervals += 1
                names[M] = "[%s,%s]" % ("".join(map(str, v)), "".join(map(str, w)))
                interval = B.up[a] & B.down[b]
                # Two intervals are translation-equivalent if and only if these sets are equal. In an interval the
                # order is generated by the covers, and an isomorphism of posets respects the covers.
                key = 0
                for y in members(interval):
                    key |= pairs[y]
                X = crossing_graph(M)
                check(len(X) == B.length[b] - B.length[a], "Lemma 3.2 (b) for n = %d" % n)
                if n <= 5:
                    for i, j in B.transpositions:
                        inside = interval >> B.number[exchange(w, i, j)] & 1
                        check(inside == ((i, j) in X), "Lemma 3.2 (a) for n = %d" % n)
                classes.setdefault(key, []).append((M, X))
        check(intervals == len({M for c in classes.values() for M, X in c}), "matchings and intervals")
        graphs = [c[0][1] for c in classes.values()]
        check(all(X == c[0][1] for c in classes.values() for M, X in c), "one crossing graph for every class")
        check(len(set(graphs)) == len(classes), "different classes have different crossing graphs")
        check(all(sum(canonical(M) for M, X in c) == 1 for c in classes.values()), "one canonical matching in a class")
        check(len(classes) == A[n], "number of classes for n = %d" % n)
        check(by_size(graphs, n) == NETWORKS[n], "classes of given length for n = %d" % n)
        if n == 3:                                   # the eight classes in Figure 2 of the paper
            for c in classes.values():
                M, X = next((M, X) for M, X in c if canonical(M))
                chords = [" ".join("%d%d" % chord for chord in Y) for Y in (M, matching_of_word(phi(word_of(M))))]
                print("         class of %d: interval %s, matching %s, crossing pairs of chords: %s, full matching %s" % (
                    len(c), names[M], chords[0], " ".join("%d%d" % (i + 1, j + 1) for i, j in sorted(X)) or "none", chords[1]))
        say("n = %d: %d intervals [v,w] with v dominant, %d translation classes, by length %s" % (
            n, intervals, len(classes), by_size(graphs, n)))


def matchings(points):
    if not points:
        yield ()
        return
    for k in range(1, len(points)):
        for M in matchings(points[1:k] + points[k + 1:]):
            yield ((points[0], points[k]),) + M


def part3():
    A = a111088(7)
    for n in range(1, 8):
        images, graphs, canonicals, fulls = set(), set(), [], []
        for chords in matchings(tuple(range(1, 2 * n + 1))):
            M = tuple(sorted(chords, key=lambda chord: chord[1]))
            X = crossing_graph(M)
            graphs.add(X)
            if full(M):
                fulls.append(X)
            if canonical(M):
                canonicals.append(X)
                if n <= 6:
                    F = matching_of_word(phi(word_of(M)))
                    check(full(F) and len(crossing_graph(F)) == len(X), "the image of a canonical matching is full")
                    images.add(F)
        check(len(canonicals) == len(set(canonicals)) == len(graphs) == len(fulls) == A[n],
              "canonical matchings, crossing graphs and full matchings for n = %d" % n)
        check(n == 7 or len(images) == A[n], "the bijection for n = %d" % n)
        check(by_size(canonicals, n) == by_size(fulls, n) == NETWORKS[n], "numbers of crossings for n = %d" % n)
    say("n <= 7: as many canonical matchings as full ones and as crossing graphs, %d for n = 7" % A[7])


part1()
part2()
part3()
print("CONFIRMED")
