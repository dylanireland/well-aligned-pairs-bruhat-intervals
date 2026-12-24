# Second check of "Counting well-aligned pairs of permutations and translation classes of Bruhat intervals".
# It shares no code with verify.py and follows the steps of the proofs. Python 3.8 or later, no packages.
# The last line has to be CONFIRMED. If anything is wrong, the program stops with an error before that.
from fractions import Fraction
from itertools import permutations
from random import Random

rng = Random(20261224)


def expect(ok, what):
    if not ok:
        raise AssertionError(what)


# ------------------------------------------------------------------------- Part 1: the runs of a growing word

def factor(word, x):
    """length of the longest increasing factor of consecutive letters of the word that begins with the letter x"""
    i = word.index(x)
    r = 1
    while i + r < len(word) and word[i + r - 1] < word[i + r]:
        r += 1
    return r


def runs_part():
    top = 14
    # Weighted numbers of ways to insert n letters. A state is the list of the lengths of the runs.
    states, W = {(): 1}, [1]
    for n in range(1, top + 1):
        new = {}
        for runs, weight in states.items():
            t = runs + (1,)
            new[t] = new.get(t, 0) + weight
            for i, c in enumerate(runs):
                for b in range(1, c + 1):
                    t = runs[:i] + ((c - b,) if b < c else ()) + (b + 1,) + runs[i + 1:]
                    new[t] = new.get(t, 0) + weight * (b + 1)
        states = new
        W.append(sum(states.values()))
    # The same numbers as sums over permutations, and for small n as numbers of pairs: the pair (v,w) is counted if for
    # every x the letter x stands in the word of the letters >= x of w at one of the places i, ..., i + r - 1, where i is
    # its place in the corresponding word of v and r the length of the factor.
    for n in range(1, 8):
        total = 0
        for v in permutations(range(1, n + 1)):
            words = [[a for a in v if a >= x] for x in range(1, n + 1)]
            r = [factor(word, x) for x, word in enumerate(words, 1)]
            product = 1
            for a in r:
                product *= a
            total += product
            if n <= 5:
                pairs = 0
                for w in permutations(range(1, n + 1)):
                    shift = [[a for a in w if a >= x].index(x) - words[x - 1].index(x) for x in range(1, n + 1)]
                    pairs += all(0 <= s < a for s, a in zip(shift, r))
                expect(pairs == product, "Lemma 2.1 for v = %s" % (v,))
        expect(total == W[n], "sum over permutations for n = %d" % n)
    # The closed form 2/W + log W = 2 - x, as a power series in u = W - 1: x = sum of (-1)^(k-1) (2 - 1/k) u^k.
    x = [Fraction(0)] + [(-1) ** (k - 1) * (2 - Fraction(1, k)) for k in range(1, top + 1)]
    u = [Fraction(0)] + [Fraction(W[k], factorial(k)) for k in range(1, top + 1)]
    value, power = [Fraction(0)] * (top + 1), [Fraction(1)] + [Fraction(0)] * top
    for k in range(1, top + 1):
        power = times(power, u, top)
        value = [a + x[k] * b for a, b in zip(value, power)]
    expect(value == [0, 1] + [0] * (top - 1), "closed form")
    print("Part 1: W = %s, ... from the runs; 2/W + log W = 2 - x holds up to x^%d" % (
        ", ".join(map(str, W[:9])), top))


def factorial(k):
    out = 1
    for i in range(2, k + 1):
        out *= i
    return out


def times(f, g, top):
    out = [0] * (top + 1)
    for i, a in enumerate(f):
        if a:
            for j in range(min(len(g), top + 1 - i)):
                out[i + j] += a * g[j]
    return out


# -------------------------------------------------- Part 2: intervals from below, moves, and a matching from its graph
# Here a matching is the list s of the 2n points: s[p] is the other end of the chord that ends in p (from 0 on).

def random_matching(n):
    points = list(range(2 * n))
    rng.shuffle(points)
    s = [0] * (2 * n)
    for i in range(0, 2 * n, 2):
        s[points[i]], s[points[i + 1]] = points[i + 1], points[i]
    return s


def every_matching(n):
    if n == 0:
        yield []
        return
    for s in every_matching(n - 1):
        for k in range(1, 2 * n):                    # a new first point 0 whose partner is the point k
            old = [p + 1 + (p + 1 >= k) for p in range(2 * n - 2)]
            t = [0] * (2 * n)
            for p, q in enumerate(s):
                t[old[p]] = old[q]
            t[0], t[k] = k, 0
            yield t


def graph(s):
    """adjacency lists of the crossing graph; the chords have the numbers of their closers"""
    closers = [p for p in range(len(s)) if s[p] < p]
    number = {p: i for i, p in enumerate(closers, 1)}
    out = {i: set() for i in number.values()}
    for p in closers:
        for q in closers:
            if s[p] < s[q] < p < q:
                out[number[p]].add(number[q])
                out[number[q]].add(number[p])
    return out


def find_move(s):
    """a stable segment a, ..., o - 1 directly followed by an opener o, or None"""
    found = []
    for o in range(1, len(s)):
        if s[o] < o:
            continue
        low = o
        for a in range(o - 1, -1, -1):
            if s[a] >= o:
                break
            low = min(low, s[a])
            if low >= a:
                found.append((a, o))
    return rng.choice(found) if found else None


def move(s, a, o):
    """the opener o is moved in front of the point a"""
    new = lambda p: a if p == o else p + 1 if a <= p < o else p
    t = [0] * len(s)
    for p, q in enumerate(s):
        t[new(p)] = new(q)
    return t


def translated_interval(s):
    """The interval below the matching: all matchings that arise when crossing pairs are replaced by nested pairs. Every
    x is written as w^{-1}x, together with its lower covers."""
    closers = [p for p in range(len(s)) if s[p] < p]
    start = tuple(range(len(closers)))
    openers = [s[p] for p in closers]
    seen, todo, covers = {start}, [start], set()
    while todo:
        x = todo.pop()                               # closer i is matched with the opener openers[x[i]]
        chords = [(openers[x[i]], closers[i]) for i in range(len(x))]
        size = crossing_count(chords)
        for i in range(len(x)):
            for j in range(i + 1, len(x)):
                if chords[i][0] < chords[j][0] < chords[i][1]:
                    y = list(x)
                    y[i], y[j] = y[j], y[i]
                    y = tuple(y)
                    if crossing_count([(openers[y[k]], closers[k]) for k in range(len(y))]) == size - 1:
                        covers.add((y, x))
                    if y not in seen:
                        seen.add(y)
                        todo.append(y)
    return frozenset(seen), frozenset(covers)


def crossing_count(chords):
    return sum(a < c < b < d for a, b in chords for c, d in chords)


def component(g, start, removed=()):
    seen, todo = {start}, [start]
    while todo:
        for y in g[todo.pop()]:
            if y not in seen and y not in removed:
                seen.add(y)
                todo.append(y)
    return seen


def nested(g, c, d):
    """for c < d in a connected graph g that are not adjacent: is c nested in d? (rule of Lemma 5.1)"""
    K = component(g, c, g[d] | {d})
    if max(K) > d:
        return False
    answers = {e > d or x > e for x in K for e in g[x] & g[d]}
    expect(len(answers) == 1, "the rule gives the same answer for all edges")
    return answers.pop()


def rebuild(g):
    """the canonical matching with the labeled crossing graph g, as a word in the numbers of the chords"""
    if not g:
        return []
    names = sorted(g)
    T = sorted(component(g, names[-1]))
    h = {c: g[c] for c in T}
    before = {d: sum(1 for c in T if c < d and c not in h[d] and not nested(h, c, d)) for d in T}
    # the openers of T in their order: c before d (c < d) unless c is nested in d
    rank = {d: 0 for d in T}
    for i, c in enumerate(T):
        for d in T[i + 1:]:
            if d not in h[c] and nested(h, c, d):
                rank[c] += 1
            else:
                rank[d] += 1
    word, openers, last = [], sorted(T, key=lambda d: rank[d]), names[0] - 1
    for i, t in enumerate(T):
        word += [d for d in openers if before[d] == i]
        run = {c: g[c] for c in names if last < c < t}
        word += rebuild(run) + [t]
        last = t
    return word


def from_word(word):
    where, s = {}, [0] * len(word)
    for p, c in enumerate(word):
        if c in where:
            s[p], s[where[c]] = where[c], p
        where[c] = p
    return s


def matchings_part():
    A = [1, 1, 2, 8, 52, 464, 5184]
    for n in range(1, 6):                            # every matching: classes from the intervals, and from the graphs
        classes, graphs = {}, {}
        for s in every_matching(n):
            g = tuple(sorted((c, d) for c, row in graph(s).items() for d in row if c < d))
            key = translated_interval(s)
            expect(classes.setdefault(key, g) == g, "the graph depends on the class only")
            expect(graphs.setdefault(g, key) == key, "the class depends on the graph only")
            step = find_move(s)
            if step:
                expect(translated_interval(move(s, *step)) == key, "a move does not change the class")
        expect(len(classes) == A[n], "number of classes")
    canonical = 0
    for s in every_matching(6):                      # n = 6: every canonical matching is found again from its graph
        if find_move(s) is None:
            canonical += 1
            expect(from_word(rebuild(graph(s))) == s, "a canonical matching from its graph, n = 6")
    expect(canonical == A[6], "canonical matchings for n = 6")
    steps = 0
    for _ in range(3000):                            # larger matchings, sparse and dense ones
        n = rng.randint(7, 24)
        s = random_matching(n)
        if rng.random() < 0.8:
            s = short_chords(n)
        g = graph(s)
        step = find_move(s)
        while step:
            s = move(s, *step)
            steps += 1
            expect(graph(s) == g, "a move does not change the graph")
            step = find_move(s)
        expect(from_word(rebuild(g)) == s, "a canonical matching from its graph")
    print("Part 2: classes for n = 1, ..., 5: %s; %d canonical matchings for n = 6 and 3000 random ones with 7 to 24 "
          "chords found again from their graphs (%d moves)" % (A[1:6], canonical, steps))


def short_chords(n):
    """a random matching in which most chords are short, so that the crossing graph has many components"""
    word, open_chords, left = [], [], n
    while left or open_chords:
        if left and (not open_chords or rng.random() < 0.5):
            left -= 1
            open_chords.append(left)
            word.append(left)
        else:
            word.append(open_chords.pop(-1 if len(open_chords) == 1 or rng.random() < 0.6 else -2))
    return from_word(word)


# ------------------------------------------------------------------- the generating functions, with the variable q
# A polynomial in q is a list of integers, a series in x a list of such polynomials.

def add(f, g, sign=1):
    m = max(len(f), len(g))
    out = [(f[i] if i < len(f) else 0) + sign * (g[i] if i < len(g) else 0) for i in range(m)]
    while out and out[-1] == 0:
        out.pop()
    return out


def mul(f, g):
    out = [0] * (len(f) + len(g) - 1) if f and g else []
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] += a * b
    return add(out, [])


def series_mul(F, G, top):
    out = [[] for _ in range(top + 1)]
    for i in range(min(len(F), top + 1)):
        for j in range(min(len(G), top + 1 - i)):
            out[i + j] = add(out[i + j], mul(F[i], G[j]))
    return out


def crossings(n):
    """all matchings with n chords by their number of crossings: the formula of Touchard and Riordan"""
    f = []
    for j in range(n + 1):
        c = binomial(2 * n, n - j) - (binomial(2 * n, n - j - 1) if j < n else 0)
        f = add(f, [0] * (j * (j + 1) // 2) + [(-1) ** j * c])
    for _ in range(n):                               # division by 1 - q
        total, out = 0, []
        for a in f:
            total += a
            out.append(total)
        expect(out[-1] == 0, "division by 1 - q")
        f = add(out, [])
    return f


def binomial(n, k):
    return factorial(n) // factorial(k) // factorial(n - k)


def compose_solve(D, top):
    """the polynomials C_1, ..., C_top with D - 1 = C(x D^2)"""
    base = [[]] + series_mul(D, D, top)[:top]
    rest, C, power = [list(p) for p in D], [[]], [[1]]
    for k in range(1, top + 1):
        power = series_mul(power, base, top)
        C.append(rest[k])                            # the coefficient of x^k in base^k is 1
        for m in range(k, top + 1):
            rest[m] = add(rest[m], mul(C[k], power[m]), -1)
    return C


def canonical_series(C, top):
    """B with B - 1 = C(x B), coefficient by coefficient"""
    B = [[1]]
    for n in range(1, top + 1):
        total, base, power = [], [[]] + B, [[1]]
        for k in range(1, n + 1):
            power = series_mul(power, base, n)
            total = add(total, mul(C[k], power[n]))
        B.append(total)
    return B


ROW_8 = [1, 28, 308, 1876, 7350, 20272, 42090, 69620, 96334, 115980, 125044, 123176, 112380, 95836, 76868, 58220,
         41734, 28344, 18236, 11096, 6364, 3424, 1716, 792, 330, 120, 36, 8, 1]   # Alman, Lian and Tran, Section 4.3


def series_part():
    top = 9
    D = [crossings(n) for n in range(top + 1)]
    C = compose_solve(D, top)
    B = canonical_series(C, top)
    for n in range(1, 7):                            # connected and canonical matchings by their crossings
        found, connected = [], []
        for s in every_matching(n):
            g = graph(s)
            q = [0] * (sum(map(len, g.values())) // 2) + [1]
            if len(component(g, n)) == n:
                connected = add(connected, q)
            if find_move(s) is None:
                found = add(found, q)
        expect(connected == C[n], "connected matchings by crossings, n = %d" % n)
        expect(found == B[n], "canonical matchings by crossings, n = %d" % n)
    expect(B[8] == ROW_8, "the published numbers of networks for n = 8")
    # x D(x) put into B gives D
    base, power, total = [[]] + D[:top], [[1]], [[1]] + [[] for _ in range(top)]
    for k in range(1, top + 1):
        power = series_mul(power, base, top)
        total = [add(t, mul(B[k], p)) for t, p in zip(total, power)]
    expect(total == D, "B(x D(x)) = D(x) with the variable q")
    # q = 1, three ways to the same numbers: B - 1 = C(x B), the recurrence, and the coefficients of B^n
    top = 40
    c = [0, 1]
    for n in range(2, top + 1):
        c.append((n - 1) * sum(c[i] * c[n - i] for i in range(1, n)))
    b = [1, 1]
    for n in range(2, top + 1):
        b.append(2 * (n - 1) * b[n - 1] + sum((j - 1) * b[j] * b[n - j] for j in range(2, n - 1)))
    base, power, total = [0] + b[:top], [1] + [0] * top, [1] + [0] * top
    for k in range(1, top + 1):
        power = times(power, base, top)
        total = [t + c[k] * p for t, p in zip(total, power)]
    expect(total == b, "B - 1 = C(x B) for the numbers of the recurrence")
    power, odd = [1] + [0] * top, 1
    for n in range(1, top + 1):
        power = times(power, b, top)
        if n > 1:
            odd *= 2 * n - 3
        expect(power[n - 1] == n * odd, "coefficient of B^n")
    expect(all(sum(B[n]) == b[n] for n in range(10)), "q = 1")
    print("Series: %s, ... classes; by length for n = 8 as in the table of Alman, Lian and Tran; the formulas agree "
          "up to n = %d" % (", ".join(map(str, b[1:9])), top))


runs_part()
matchings_part()
series_part()
print("CONFIRMED")
