"""First check for the note "Ranks in the Plackett-Luce model and the covariances of exponential spacings: partial results on a
conjecture of Khaledi and Kochar".

This program knows only the definitions and nothing of the proofs.

  Machines with the rates w[0], ..., w[n-1] are started together. The next machine to break down is machine l with the probability
  w[l] / (sum of the rates of all running machines). The rank of a machine is its position in the order of the breakdowns.
  If T is the sum of the rates of the running machines, then the time until the next breakdown (a gap) is exponential with the
  mean 1/T. If the order of the breakdowns is given, then the gaps are independent.

The program lists all orders and calculates with exact fractions.

Python 3, no packages:   python3 verify.py
"""
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from random import Random


def need(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


def orders(w):
    """All orders of the breakdowns: (order, probability, mean gaps if this is the order)."""
    for order in permutations(range(len(w))):
        running, probability, gaps = sum(w), Fraction(1), []
        for l in order:
            probability *= Fraction(w[l]) / running
            gaps.append(1 / Fraction(running))
            running -= w[l]
        yield order, probability, gaps


def ranks_and_covariances(w):
    """rank[l][r]: probability that machine l has the rank r+1.  cov[i][j]: covariance of the gaps i+1 and j+1, for i < j."""
    n = len(w)
    rank = [[Fraction(0)] * n for _ in w]
    mean = [Fraction(0)] * n
    product = [[Fraction(0)] * n for _ in w]
    for order, probability, gaps in orders(w):
        for r, l in enumerate(order):
            rank[l][r] += probability
        for i in range(n):
            mean[i] += probability * gaps[i]
            for j in range(i + 1, n):
                product[i][j] += probability * gaps[i] * gaps[j]
    need(all(sum(row) == 1 for row in rank), "the probabilities do not have the sum 1")
    return rank, [[product[i][j] - mean[i] * mean[j] for j in range(n)] for i in range(n)]


def is_unimodal(a):
    fallen = False
    for x, y in zip(a, a[1:]):
        if y > x and fallen:
            return False
        fallen = fallen or y < x
    return True


def never_falls(a):
    return all(x <= y for x, y in zip(a, a[1:]))


class Count:
    last = first = tie = peak = covariances = zero = odd_zero = 0


def check_ranks(p, w):
    """Theorem 1, Theorem 2 and Corollary 3 for the rank probabilities p of one machine."""
    if p[-1] >= p[-2]:
        need(never_falls(p), "Theorem 1 fails for the rates %s" % (w,))
        Count.last += len(set(p)) > 1
    if len(p) >= 3 and p[1] <= p[0]:
        need(p[2] < p[1] if p[1] < p[0] else p[2] <= p[1], "Theorem 2 fails for the rates %s" % (w,))
        Count.first += p[1] < p[0]
        Count.tie += p[1] == p[0]
    if len(p) <= 4:
        need(is_unimodal(p), "Corollary 3 fails for the rates %s" % (w,))
    Count.peak += p[0] < max(p) > p[-1]


def claimed(n):
    """The pairs i < j of gaps in Theorem 5, and the pairs 1, j."""
    if n <= 4:
        return {(i, j) for j in range(1, n + 1) for i in range(1, j)}
    return {(i, j) for j in range(2, n + 1) for i in (1, 2) if i < j} | {(3, n), (n - 1, n)}


def check_population(w):
    rank, cov = ranks_and_covariances(w)
    for l in range(len(w)):
        if l == 0 or w[l] != w[l - 1]:
            check_ranks(rank[l], w)
    for i, j in claimed(len(w)):
        c = cov[i - 1][j - 1]
        need(c >= 0, "Theorem 5 fails for the gaps %d, %d and the rates %s" % (i, j, w))
        if i == 1:
            need(c == 0, "the first gap is correlated with gap %d for the rates %s" % (j, w))
        else:
            Count.covariances += 1
            Count.zero += c == 0
            Count.odd_zero += c == 0 and len(set(w)) > 1


def rank_float(g, others):
    """The rank probabilities of a machine with the rate g among the others, with floating point numbers."""
    p = [0.0] * (len(others) + 1)
    for order in permutations(others):
        running, probability = g + sum(others), 1.0
        for s, x in enumerate(order):
            p[s] += probability * g / running
            probability *= x / running
            running -= x
        p[-1] += probability
    return [x / sum(p) for x in p]


def boundary(others):
    """A fraction a little below the rate g for which the last two ranks have the same probability. For smaller rates the last rank
    has the larger probability."""
    low, high = float(min(others)), float(max(others))
    for _ in range(40):
        g = (low * high) ** 0.5
        p = rank_float(g, others)
        if p[-1] >= p[-2]:
            low = g
        else:
            high = g
    return Fraction(int(low * 10 ** 6), 10 ** 6) - Fraction(1, 10 ** 5)


def main():
    # the examples in the introduction
    rank, cov = ranks_and_covariances((1, 2, 2))
    need(rank[0] == [Fraction(1, 5), Fraction(4, 15), Fraction(8, 15)], "the ranks in the introduction")
    need(cov[1][2] == Fraction(1, 225), "the covariance in the introduction")
    print("examples in the introduction: right")

    rates = {2: (1, 2, 3, 7, 50), 3: (1, 2, 3, 5, 8, 13, 40, 200), 4: (1, 2, 3, 5, 9, 30, 200), 5: (1, 2, 5, 20, 100), 6: (1, 3, 12)}
    for n in sorted(rates):
        k = 0
        for w in combinations_with_replacement(rates[n], n):
            check_population(w)
            k += 1
        print("%d machines: %d choices of the rates" % (n, k))

    # machines for which the last rank is only slightly more likely than the last but one
    random, k = Random(2000), 0
    for n in (3, 4, 4, 5, 5, 5, 6, 6):
        for _ in range(5):
            others = sorted(random.choice((1, 1, 2, 3, 5, 8, 20, 60)) for _ in range(n - 1))
            if others[0] == others[-1]:
                continue
            g = boundary(others)
            p = [Fraction(0)] * n
            for order, probability, _ in orders([g] + others):
                p[order.index(0)] += probability
            need(0 <= (p[-1] - p[-2]) / p[-1] < Fraction(1, 1000), "the search for the boundary failed for %s" % (others,))
            check_ranks(p, [g] + others)
            k += 1
    print("machines at the boundary of Theorem 1: %d" % k)

    print("Theorem 1 used %d times, Theorem 2 %d times (%d ties), %d machines with the peak inside" % (Count.last, Count.first, Count.tie, Count.peak))
    print("covariances in Theorem 5: %d, %d of them are 0, %d of these for different rates" % (Count.covariances, Count.zero, Count.odd_zero))
    need(min(Count.last, Count.first, Count.tie, Count.peak, Count.covariances, k) >= 10, "too few cases")
    print("CONFIRMED")


main()
