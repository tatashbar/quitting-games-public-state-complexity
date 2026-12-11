#!/usr/bin/env python3
"""Exact check of the truncated label controller of Section 4.3 (zero joint quitting).

Usage: python3 check_truncated_controller.py [--epsilon EPS] [--roles H]
"""

import argparse
from fractions import Fraction as F
from itertools import product

N = 12
T = ((3, -2, 6), (6, 3, -2), (-2, 6, 3))
R = tuple(tuple(F(x, 7) for x in row) for row in T)
ZERO, ONE, HALF = F(0), F(1), F(1, 2)
ROTATION_START = (F(103, 300), F(97, 300), F(1, 3))
TAIL = 6  # first A marker
SCALE = 10**18


def c(i, j):
    return 0 if i == j else -1


def singleton(i, j):
    if j >= 6:
        return F(i >= 6 and i != j)
    if i >= 6:
        h = i - 6
        cyclic_next = (h // 3) * 3 + (h + 1) % 3
        return singleton(h, j) - HALF * singleton(cyclic_next, j)
    if i < 3:
        return F(c(i, j) if j < 3 else -2 * c(i, j - 3))
    if j >= 3:
        return F(c(i - 3, j - 3))
    return 2 * (ONE - R[j][i - 3])


M = tuple(tuple(singleton(i, j) for j in range(N)) for i in range(N))


def mul_vec(matrix, x):
    return tuple(sum((a * v for a, v in zip(row, x)), ZERO) for row in matrix)


def ideal_data():
    x0 = tuple(F(2, 3) * x for x in ROTATION_START)
    x0 += tuple(F(1, 3) * x for x in ROTATION_START)
    x0 += (ZERO,) * 6
    w = mul_vec(M, x0)
    assert w[3:6] == tuple(F(m, 2100) for m in (1419, 1413, 1368))
    assert w[9:12] == tuple(F(m, 4200) for m in (1425, 1458, 1317))
    return x0, w


def roles(count):
    b = ROTATION_START
    for s in range(count):
        rb = mul_vec(R, b)
        z = tuple((4 * b[j] - rb[j]) / 3 for j in range(3))
        assert sum(z) == 1 and min(z) > F(3, 10)
        offset = 3 * (s % 2)
        yield tuple((offset + j, z[j]) for j in range(3))
        if s % 2 == 1:
            b = rb


def best_response(physical, after, delta, advance, i):
    """Exact average over a freshly sampled label at the current macro role.

    At a fixed label, forced Wait values are affine in the average value u
    after a stay-and-refresh. Enumerate the 8 stationary branch masks, solve
    the corresponding scalar equation, and verify all branch inequalities.
    The Bellman map is a strict contraction by at most 1-advance, so any
    accepted solution is the unique value for arbitrary history deviations.
    """
    rows = []
    for j, weight in physical:
        stop = ZERO if i == j else delta  # solo 0; every own joint payoff 1
        opposing = ZERO if i == j else delta
        constant = opposing * M[i][j] + (1 - opposing) * advance * after
        slope = (1 - opposing) * (1 - advance)
        rows.append((weight, stop, constant, slope))
    solutions = set()
    for mask in product((False, True), repeat=3):
        k = sum((w * (a if wait else q)
                 for (w, q, a, b), wait in zip(rows, mask)), ZERO)
        r = sum((w * b if wait else ZERO
                 for (w, q, a, b), wait in zip(rows, mask)), ZERO)
        assert r < 1
        u = k / (1 - r)
        if all((a + b*u >= q) if wait else (a + b*u <= q)
               for (w, q, a, b), wait in zip(rows, mask)):
            solutions.add(u)
    assert len(solutions) == 1
    u = solutions.pop()
    local = tuple(max(q, a + b*u) for w, q, a, b in rows)
    assert u == sum((row[0] * v for row, v in zip(rows, local)), ZERO)
    return u, local


def ceil_decimal(x):
    assert x >= 0
    return f"{(x.numerator * SCALE + x.denominator - 1) // x.denominator}e-18"


def verify(epsilon, count=None):
    assert 0 < epsilon <= 1
    delta = epsilon / 256
    advance = delta / (1 - delta)
    if count is None:
        count, boundary = 1, F(4, 5)
        while boundary > epsilon / 64:
            count += 1
            boundary *= F(4, 5)
    assert count > 0 and 0 < advance < 1
    x0, target = ideal_data()
    published_roles = list(roles(count))

    # Tail: only marker TAIL uses hazard delta, forever. Honest law is surely
    # its solo. Its own best value is zero; others can force a joint Quit
    # with probability delta, or wait until the passive singleton reward.
    law = tuple(F(i == TAIL) for i in range(N))
    truth = tuple(M[i][TAIL] for i in range(N))
    optimal = tuple(ZERO if i == TAIL else max(delta, truth[i]) for i in range(N))
    for q, physical in enumerate(reversed(published_roles)):
        assert len(physical) == 3 and len({j for j, w in physical}) == 3
        assert all(w > 0 for j, w in physical)
        row = dict(physical)
        # Exactly one emitter has a positive hazard at EACH physical label,
        # and each label has honest union delta. On hold, refresh the label;
        # on advance, refresh the next role's label if not at the tail.
        nu = tuple(row.get(i, ZERO) for i in range(N))
        next_truth, next_opt = truth, optimal
        law = tuple(HALF * (v + w) for v, w in zip(law, nu))
        truth = mul_vec(M, law)
        result = tuple(best_response(physical, next_opt[i], delta, advance, i)
                       for i in range(N))
        optimal = tuple(pair[0] for pair in result)
        assert all(u >= v for u, v in zip(optimal, truth))
        means = mul_vec(M, nu)
        assert truth == tuple(HALF * (v+w) for v, w in zip(next_truth, means))
        if q == count - 1:
            checked_local_truth = []
            for i in range(N):
                cells = tuple(delta*M[i][j] + (1-delta) *
                              ((1-advance)*truth[i] + advance*next_truth[i])
                              for j, _ in physical)
                assert truth[i] == sum((w*v for (_, w), v in zip(physical, cells)), ZERO)
                assert all(u >= v for u, v in zip(result[i][1], cells))
                checked_local_truth.append(cells)

    regret = max(u-v for u, v in zip(optimal, truth))
    payoff_error = max(abs(a-b) for a, b in zip(truth, target))
    law_error = HALF * sum((abs(a-b) for a, b in zip(law, x0)), ZERO)
    # Exact identity: pre-tail roles have exact singleton labels and r=1/2;
    # the entire terminal-law difference is bounded by reaching the tail.
    assert sum(law) == 1 and law_error == F(1, 2**count)
    assert regret < epsilon and payoff_error < epsilon
    print(f"epsilon={epsilon} delta={delta} roles={count} cues={3*count+1}")
    print(f"initial_regret_upper={ceil_decimal(regret)} exact_joint=0")
    print(f"payoff_sup_error_upper={ceil_decimal(payoff_error)} "
          f"terminal_total_variation_exact={law_error}")
    print("first_role=" + " ".join(f"{j}:{w}" for j,w in published_roles[0]))
    print("max_regret_player=" + str(max(range(N), key=lambda i: optimal[i]-truth[i])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epsilon", type=F, default=F(1, 1000))
    parser.add_argument("--roles", type=int, default=None)
    args = parser.parse_args()
    verify(args.epsilon, args.roles)

