"""Second check for the note "Ranks in the Plackett-Luce model and the covariances of exponential spacings: partial results on a
conjecture of Khaledi and Kochar".

It shares no code with verify.py. It never lists orders. It works with sets of running machines, written as whole numbers (the bit i
stands for the machine i), and tests the formulas and the inequalities in the proofs. All numbers are exact fractions. Functions of the
times t and tau are evaluated where q = exp(-t) and z = exp(-tau) are fractions; then exp(-w t) = q ** w for a whole number w.

Python 3, no packages:   python3 second_check.py
"""
import random
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations

done = {}


def check(name, truth, *data):
    if not truth:
        raise SystemExit("ERROR in %s: %s" % (name, data))
    done[name] = done.get(name, 0) + 1


def bits(S):
    i = 0
    while S:
        if S & 1:
            yield i
        S >>= 1
        i += 1


def subsets(full, size):
    return [S for S in range(full + 1) if S & full == S and bin(S).count("1") == size]


def total(w, S):
    return sum((w[i] for i in bits(S)), Fr(0))


def product(numbers):
    result = Fr(1)
    for x in numbers:
        result *= x
    return result


def symmetric(numbers, h):
    """The elementary symmetric function e_h, and 0 for h < 0."""
    if h < 0:
        return Fr(0)
    e = [Fr(1)] + [Fr(0)] * h
    for x in numbers:
        for k in range(h, 0, -1):
            e[k] += x * e[k - 1]
    return e[h]


# ------------------------------------------------------------------------- C_s, the time with exactly s breakdowns before the clock


@lru_cache(maxsize=None)
def waiting(mu, g):
    """(C_0, ..., C_m) for machines with the rates mu and a clock with the rate g, from the sets of running machines."""
    m = len(mu)
    full = (1 << m) - 1
    reach = {full: Fr(1)}   # probability that this is the set of running machines at some time before the clock rings
    C = []
    for s in range(m + 1):
        layer = subsets(full, m - s)
        C.append(sum((reach[S] / (g + total(mu, S)) for S in layer), Fr(0)))
        for S in layer:
            for i in bits(S):
                T = S ^ 1 << i
                reach[T] = reach.get(T, Fr(0)) + reach[S] * mu[i] / (g + total(mu, S))
    check("sum of the rank probabilities", g * sum(C) == 1, mu, g)
    return tuple(C)


def wait(mu, g, s):
    return waiting(tuple(mu), Fr(g))[s] if 0 <= s <= len(mu) else Fr(0)


# ---------------------------------------------------------------------------------------------------- Proof of Theorem 1


def running_integral(mu, g, S):
    """The integral over t of exp(-gt) times the probability that S is the set of running machines at the time t."""
    m = len(mu)
    rest = [i for i in range(m) if not S >> i & 1]
    value = Fr(0)
    for k in range(1 << len(rest)):
        T = [rest[j] for j in bits(k)]
        value += Fr(-1) ** len(T) / (g + total(mu, S) + sum(mu[i] for i in T))
    return value


def step_1(mu, g):
    m = len(mu)
    full = (1 << m) - 1
    base = Fr(0)
    for s in range(1, m + 1):
        k = m - s + 1
        first = second = Fr(0)
        for S in subsets(full, k):
            weight = running_integral(mu, g, S)
            first += weight * sum(mu[i] / (g + total(mu, S) - mu[i]) for i in bits(S))
            second += weight
        check("Step 1, C_s", first == wait(mu, g, s), mu, g, s)
        check("Step 1, C_{s-1}", second == wait(mu, g, s - 1), mu, g, s)
    for i in range(m):
        base += mu[i] * (1 / g - 1 / mu[i]) * running_integral(mu, g, 1 << i)
    check("Step 3, equality for s = m", base == wait(mu, g, m) - wait(mu, g, m - 1), mu, g)


def step_2(mu, y):
    """Inequality (4) for any weights y that do not increase with the rate, and the formula with the pairs i, j."""
    m = len(mu)
    full = (1 << m) - 1
    eta = [mu[i] * y[i] for i in range(m)]
    H = sum(eta)
    for k in range(1, m + 1):
        mixture = E = pairs = Fr(0)
        for A in subsets(full, k - 1):
            yA = product(y[a] for a in bits(A))
            outside = [i for i in range(m) if not A >> i & 1]
            for j in range(m):
                mixture += yA * eta[j] / H * sum(eta[i] for i in outside) / (mu[j] + total(mu, A))
        for S in subsets(full, k):
            E += product(y[i] for i in bits(S))
        for B in subsets(full, k - 2) if k >= 2 else []:
            yB, u = product(y[b] for b in bits(B)), total(mu, B)
            outside = [i for i in range(m) if not B >> i & 1]
            for i in outside:
                for j in outside:
                    if i < j:
                        middle = 1 / (mu[i] + mu[j] + u)
                        brace = y[j] * (1 / (2 * mu[j] + u) - middle) + y[i] * (1 / (2 * mu[i] + u) - middle)
                        check("Step 2, braces", brace >= 0, mu, y)
                        pairs += yB * eta[i] * eta[j] * brace
        check("Step 2, formula", H * (mixture - E) == pairs, mu, y, k)
        check("Step 2, inequality", mixture >= E, mu, y, k)
        if k == 1:
            check("Step 2, equality for k = 1", mixture == E, mu, y)


def J(mu, k, q, z):
    y = [q ** w / (1 - q ** w) for w in mu]
    eta = [w * v for w, v in zip(mu, y)]
    small = [v * z ** w for w, v in zip(mu, y)]
    return sum(eta[i] * symmetric(small[:i] + small[i + 1:], k - 1) for i in range(len(mu))) / sum(eta)


GRID = [Fr(n, 12) for n in (11, 9, 7, 4, 1)]   # exp(-t) and exp(-tau), so the times increase


def step_4(mu):
    for k in range(1, len(mu) + 1):
        table = [[J(mu, k, q, z) for z in GRID] for q in GRID]
        for a in range(len(GRID)):
            for b in range(len(GRID) - 1):
                check("Step 4, tau", table[a][b + 1] <= table[a][b], mu, k)
                check("Step 4, t", table[b + 1][a] <= table[b][a], mu, k)


def step_5():
    for q, later in combinations(GRID, 2):
        quotient = [(later ** w / (1 - later ** w)) / (q ** w / (1 - q ** w)) for w in range(1, 12)]
        check("(2), the quotient falls with the rate", all(x > y for x, y in zip(quotient, quotient[1:])), q)
        for a in range(1, 9):
            for b in range(1, 9):
                value = [(1 - z ** a) / (z ** -b - 1) for z in (q, later)]
                check("Step 5, the second quotient falls", value[1] < value[0], a, b)


# ---------------------------------------------------------------------------------------------------- Proof of Theorem 2


def theorem_2(mu, g):
    R = g + sum(mu)
    th = [w / (R - w) for w in mu]
    p = lambda r: sum(x ** r for x in th)
    c = [wait(mu, g, s) for s in range(3)]
    check("Section 4, c_1/c_0", c[1] / c[0] == p(1), mu, g)
    m = len(mu)
    check("Section 4, c_2/c_0", c[2] / c[0] == sum(th[i] * th[j] * (1 + th[i]) / (1 - th[i] * th[j]) for i in range(m) for j in range(m) if i != j), mu, g)
    for a in range(1, 5):
        for b in range(1, 5):
            check("Section 4, power sums", p(a) * p(b) <= p(1) * p(a + b - 1), mu, g)
    if p(1) <= 1:
        check("Section 4, the end", c[2] / c[0] <= p(1) ** 2, mu, g)


# ---------------------------------------------------------------------------------------------------- Section 5


@lru_cache(maxsize=None)
def spacing(w, r):
    """The mean of the r-th spacing of machines with the rates w."""
    if r == 1:
        return 1 / sum(w)
    return sum(w[l] / sum(w) * spacing(w[:l] + w[l + 1:], r - 1) for l in range(len(w)))


def delta(w, l, r):
    """(pi_r(l) - pi_{r+1}(l)) / w[l]"""
    others = w[:l] + w[l + 1:]
    return wait(others, w[l], r - 1) - wait(others, w[l], r)


def K(w, r, q):
    return sum(w[l] * delta(w, l, r) * delta(w, l, q) for l in range(len(w)))


@lru_cache(maxsize=None)
def by_formula(w, i, j):
    """The covariance of the spacings i < j from Lemma 6."""
    if i == 1:
        return Fr(0)
    later = sum(w[l] / sum(w) * by_formula(w[:l] + w[l + 1:], i - 1, j - 1) for l in range(len(w)))
    return K(w, i - 1, j - 1) / sum(w) + later


@lru_cache(maxsize=None)
def mean_product(w, i, j):
    """The mean of D_i D_j for i < j: go to the set after i - 1 breakdowns."""
    if i > 1:
        return sum(w[l] / sum(w) * mean_product(w[:l] + w[l + 1:], i - 1, j - 1) for l in range(len(w)))
    return 1 / sum(w) * spacing(w, j)


def covariance(w, i, j):
    return mean_product(w, i, j) - spacing(w, i) * spacing(w, j)


def premise(others, z, r):
    """The assumption of Lemma 7."""
    C = lambda s: wait(others, z, s)
    return r == 1 or not C(r - 1) < C(r - 2) or C(r) <= C(r - 1)


def section_5(w):
    N = len(w)
    for l in range(N):
        for r in range(1, N):
            check("Lemma 6, delta", spacing(w[:l] + w[l + 1:], r) - spacing(w, r + 1) == delta(w, l, r), w, l, r)
    good = {r: True for r in range(1, N)}
    for a in range(N):
        for b in range(N):
            if w[a] < w[b]:
                O = tuple(w[i] for i in range(N) if i not in (a, b))
                for r in range(1, N):
                    F = lambda z: wait(O, z, r - 1) - wait(O, z, r - 2)
                    G = lambda z: wait(O, z, r) - wait(O, z, r - 1)
                    z = w[a] + w[b]
                    check("(6)", -delta(w, b, r) == F(w[b]) - F(z) + G(z), w, r)
                    check("(6)", -delta(w, a, r) == F(w[a]) - F(z) + G(z), w, r)
                    good[r] = good[r] and premise(O, z, r)
                    if premise(O, z, r) and delta(w, b, r) <= 0:
                        check("Lemma 7", delta(w, a, r) <= delta(w, b, r), w, r)
    for q in range(2, N):
        for r in range(1, q):
            if good[r] and good[q] and all(delta(w, l, r) <= 0 for l in range(N) if delta(w, l, q) < 0):
                check("Lemma 8", K(w, r, q) >= 0, w, r, q)


def theorem_5(w):
    n = len(w)
    for j in range(2, n + 1):
        for i in range(1, j):
            c = covariance(w, i, j)
            check("Lemma 6, covariance", c == by_formula(w, i, j), w, i, j)
            if n <= 4 or i <= 2 or (j == n and i in (3, n - 1)):
                check("Theorem 5", c >= 0, w, i, j)


def two_values(low, high, p, q):
    """The remark on rates with two different values: monotone ranks for all machines, and for a clock with the rate low + high."""
    others = lambda a, b: (low,) * a + (high,) * b
    up, down, sum_clock = waiting(others(p - 1, q), low), waiting(others(p, q - 1), high), waiting(others(p, q), low + high)
    check("two values", all(x <= y for x, y in zip(up, up[1:])), low, high, p, q)
    check("two values", all(x >= y for x, y in zip(down, down[1:])) and all(x >= y for x, y in zip(sum_clock, sum_clock[1:])), low, high, p, q)


def main():
    rnd = random.Random(466)
    pool = (1, 1, 2, 3, 4, 6, 9, 15, 40)
    draw = lambda n: tuple(Fr(rnd.choice(pool), rnd.choice((1, 1, 2, 3))) for _ in range(n))
    for _ in range(60):
        mu, g = draw(rnd.randint(2, 5)), draw(1)[0]
        step_1(mu, g)
        theorem_2(mu, g)
    for _ in range(150):
        mu = sorted(draw(rnd.randint(2, 5)))
        y = [Fr(rnd.randint(1, 60))]
        while len(y) < len(mu):
            y.append(y[-1] * Fr(rnd.choice((1, 2, 5, 9, 10)), 10))
        step_2(mu, y)
    for _ in range(25):
        step_4(sorted(rnd.choice((1, 2, 3, 5, 8)) for _ in range(rnd.randint(2, 5))))
    step_5()
    for _ in range(60):
        section_5(draw(rnd.randint(2, 5)))
    for _ in range(40):
        theorem_5(draw(rnd.randint(3, 5)))
    for _ in range(6):
        theorem_5(draw(6))
    for low, high in ((Fr(1), Fr(2)), (Fr(1), Fr(9)), (Fr(2), Fr(3))):
        for p in range(1, 4):
            for q in range(1, 4):
                two_values(low, high, p, q)
    for name in sorted(done):
        print("%-42s %6d times" % (name, done[name]))
    if len(done) != 23 or min(done.values()) < 9:
        raise SystemExit("ERROR: a test is missing or was used too seldom (%d tests)" % len(done))
    print("CONFIRMED")


main()
