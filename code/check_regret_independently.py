#!/usr/bin/env python3
"""Second exact check, written separately from the other programs, of the twelve-player
rotation game and of the two-player example.

Part 1. The payoff table is read from the exported JSON file (4,095 nonempty
coalitions) and compared entry by entry with a table rebuilt from the verbal
description in Section 4.1 of the paper (blocks C, -C L_A, -C L_B, C; marker
rule; joint payoff one to each quitter; Never -1).  The target w* = M x* is
recomputed and compared with the file.

Part 2. For a given number H of roles and a given epsilon (delta = epsilon/256,
as in the truncation program), the cue-level controller of Section 4.3 is built
from its description: 3H label cues plus one tail cue (marker A'_0 quits with
probability delta, self-loop).  From the full cue chain, with generic coalition
probabilities (products of independent Bernoulli quits), it computes with
fractions:
  - the terminal law over all coalitions and the probability of Never,
  - the joint-quitting probability J,
  - the truthful values and the initial payoff error against w*,
  - for every player the optimal value of the stopping problem on the cue
    states (exact policy iteration; the result is verified to be an excessive
    majorant of the quit payoff that is attained by a stopping rule, so it is
    the best payoff of any unilateral deviation that uses the public history),
  - the initial regret max_i sum_s pi_s (U_i(s) - V_i(s)).

Part 3. The two-player example of Proposition 2: two states (one never reached
under the prescribed play) give an exact equilibrium with the target law; with
one state, for every stationary pair (p1, p2) on a grid, player 1's regret is
at least the mass of {1}, which tends to 1/2 at the target law.

Usage: python3 check_regret_independently.py [TABLE.json] [H:EPS ...]
Default table: rotation_game_table.json.  Default cases: 2:1 3:1 4:1/10 6:1/10
50:1/1000 81:1/1000000.  Only the Python standard library is used.
"""
import itertools
import json
import sys
from fractions import Fraction as F

ZERO, ONE = F(0), F(1)


# ---------------------------------------------------------------- linear algebra
def solve(rows, rhs, n):
    """Solve sum_k rows[r][k] x_k = rhs[r] (rows: list of dicts) exactly."""
    rows = [dict(r) for r in rows]
    rhs = list(rhs)
    pivots = {}
    remaining = set(range(len(rows)))
    for k in range(n):
        cand = [r for r in remaining if rows[r].get(k, ZERO) != 0]
        if not cand:
            raise ZeroDivisionError("singular system")
        p = min(cand, key=lambda r: len(rows[r]))
        remaining.discard(p)
        pv = rows[p][k]
        for r in cand:
            if r == p:
                continue
            f = rows[r][k] / pv
            for c, v in rows[p].items():
                nv = rows[r].get(c, ZERO) - f * v
                if nv == 0:
                    rows[r].pop(c, None)
                else:
                    rows[r][c] = nv
            rhs[r] -= f * rhs[p]
        pivots[k] = p
    x = [ZERO] * n
    for k in reversed(range(n)):
        p = pivots[k]
        s = rhs[p] - sum((v * x[c] for c, v in rows[p].items() if c != k), ZERO)
        x[k] = s / rows[p][k]
    return x


# ---------------------------------------------------------------- generic quitting model
def coalition_law(p, players):
    """Probabilities of every set of quitters among `players` (frozensets)."""
    act = [i for i in players if p[i] != 0]
    out = {}
    for r in range(len(act) + 1):
        for A in itertools.combinations(act, r):
            pr = ONE
            for i in act:
                pr *= p[i] if i in A else 1 - p[i]
            if pr != 0:
                out[frozenset(A)] = pr
    return out


class Model:
    def __init__(self, n, payoff, never, hazards, P, pi):
        self.n, self.payoff, self.never = n, payoff, never
        self.h, self.P, self.pi = hazards, P, pi   # P[s] is a dict t -> prob
        self.S = len(hazards)

    def reach(self, start, surv):
        seen, todo = set(start), list(start)
        while todo:
            s = todo.pop()
            if surv[s] == 0:
                continue
            for t, q in self.P[s].items():
                if q != 0 and t not in seen:
                    seen.add(t); todo.append(t)
        return seen

    def terminal(self):
        laws = [coalition_law(p, range(self.n)) for p in self.h]
        surv = [law.get(frozenset(), ZERO) for law in laws]
        # states reached under the prescribed play; none of them may lie in a
        # closed class without quitting (asserted through nonsingularity)
        live = sorted(self.reach([s for s in range(self.S) if self.pi[s] != 0], surv))
        idx = {s: k for k, s in enumerate(live)}
        # d (I - diag(surv) P) = pi, as a system in d
        rows = [dict() for _ in live]
        for t in live:
            rows[idx[t]][idx[t]] = ONE
        for s in live:
            for t, q in self.P[s].items():
                if q != 0 and surv[s] != 0:
                    rows[idx[t]][idx[s]] = rows[idx[t]].get(idx[s], ZERO) - surv[s] * q
        dl = solve(rows, [self.pi[s] for s in live], len(live))
        d = [ZERO] * self.S
        for s in live:
            d[s] = dl[idx[s]]
        mu = {}
        for s in range(self.S):
            for A, q in laws[s].items():
                if A:
                    mu[A] = mu.get(A, ZERO) + d[s] * q
        return d, mu

    def truthful(self):
        laws = [coalition_law(p, range(self.n)) for p in self.h]
        # states from which no quit can ever occur get the Never payoff
        quiet = [s for s in range(self.S)
                 if not any(any(x != 0 for x in self.h[t]) for t in
                            self.reach([s], [ONE] * self.S))]
        V = []
        for i in range(self.n):
            rows, rhs = [], []
            for s in range(self.S):
                if s in quiet:
                    rows.append({s: ONE}); rhs.append(self.never[i])
                    continue
                row = {s: ONE}
                c0 = laws[s].get(frozenset(), ZERO)
                for t, q in self.P[s].items():
                    row[t] = row.get(t, ZERO) - c0 * q
                rows.append(row)
                rhs.append(sum((q * self.payoff(A)[i] for A, q in laws[s].items() if A), ZERO))
            V.append(solve(rows, rhs, self.S))
        return V   # V[i][s]

    def best(self, i):
        opp = [j for j in range(self.n) if j != i]
        Qs, Ws, Cs = [], [], []
        for s in range(self.S):
            law = coalition_law(self.h[s], opp)
            Qs.append(sum((q * self.payoff(A | {i})[i] for A, q in law.items()), ZERO))
            Ws.append(sum((q * self.payoff(A)[i] for A, q in law.items() if A), ZERO))
            Cs.append(law.get(frozenset(), ZERO))

        def W(U, s):
            return Ws[s] + Cs[s] * sum((q * U[t] for t, q in self.P[s].items()), ZERO)

        wait = [False] * self.S
        U = list(Qs)
        while True:
            new = [W(U, s) > Qs[s] if not wait[s] else W(U, s) >= Qs[s] for s in range(self.S)]
            if new == wait and all(U[s] == (W(U, s) if wait[s] else Qs[s]) for s in range(self.S)):
                break
            wait = new
            rows, rhs = [], []
            for s in range(self.S):
                if wait[s]:
                    row = {s: ONE}
                    for t, q in self.P[s].items():
                        row[t] = row.get(t, ZERO) - Cs[s] * q
                    rows.append(row); rhs.append(Ws[s])
                else:
                    rows.append({s: ONE}); rhs.append(Qs[s])
            U = solve(rows, rhs, self.S)
        # verification: U is attained by the stopping rule `wait`, and U >= Q, U >= W(U)
        assert all(U[s] >= Qs[s] and U[s] >= W(U, s) for s in range(self.S))
        assert all(U[s] >= self.never[i] for s in range(self.S))
        return U


# ---------------------------------------------------------------- Part 1: the table
def rebuild_table():
    R = [[F(x, 7) for x in row] for row in ((3, -2, 6), (6, 3, -2), (-2, 6, 3))]
    # inverse of R by Gauss-Jordan (not assuming orthogonality)
    Rinv = []
    for k in range(3):
        e = [ONE if j == k else ZERO for j in range(3)]
        Rinv.append(solve([{c: R[r][c] for c in range(3)} for r in range(3)], e, 3))
    Rinv = [[Rinv[c][r] for c in range(3)] for r in range(3)]   # columns -> matrix
    I = [[ONE if r == c else ZERO for c in range(3)] for r in range(3)]
    C = [[I[r][c] - 1 for c in range(3)] for r in range(3)]
    LA = [[2 * I[r][c] for c in range(3)] for r in range(3)]
    LB = [[2 * Rinv[r][c] for c in range(3)] for r in range(3)]
    mul = lambda X, Y: [[sum((X[r][k] * Y[k][c] for k in range(3)), ZERO) for c in range(3)] for r in range(3)]
    CLA, CLB = mul(C, LA), mul(C, LB)
    M = [[ZERO] * 12 for _ in range(12)]    # M[recipient][quitter]
    for r in range(3):
        for c in range(3):
            M[r][c] = C[r][c]; M[r][3 + c] = -CLA[r][c]
            M[3 + r][c] = -CLB[r][c]; M[3 + r][3 + c] = C[r][c]
    for g in (0, 3):
        for j in range(3):
            mk, core, nxt = 6 + g + j, g + j, g + (j + 1) % 3
            for q in range(6):
                M[mk][q] = M[core][q] - M[nxt][q] / 2
    for mk in range(6, 12):
        for q in range(6, 12):
            M[mk][q] = ONE if mk != q else ZERO
    return R, M


def table_payoff(M, A):
    A = sorted(A)
    if len(A) == 1:
        return [M[i][A[0]] for i in range(12)]
    return [ONE if i in A else ZERO for i in range(12)]


def part1(path):
    data = json.load(open(path))
    R, M = rebuild_table()
    assert len(data["terminal"]) == 4095 and data["Never"] == ["-1"] * 12
    for r in range(1, 13):
        for A in itertools.combinations(range(12), r):
            got = [F(x) for x in data["terminal"][",".join(map(str, A))]]
            assert got == table_payoff(M, A), A
    b0 = [F(1, 3) + F(1, 100), F(1, 3) - F(1, 100), F(1, 3)]
    xstar = [2 * x / 3 for x in b0] + [x / 3 for x in b0] + [ZERO] * 6
    wstar = [sum((M[i][j] * xstar[j] for j in range(12)), ZERO) for i in range(12)]
    assert [F(x) for x in data["target_singletons"]] == xstar
    assert [F(x) for x in data["target_payoff"]] == wstar
    print("table: all 4095 coalition payoff vectors equal the table rebuilt from Section 4.1; Never = -1")
    print("target w* = M x* equals the file:", " ".join(str(x) for x in wstar))
    table = {frozenset(map(int, k.split(","))): [F(x) for x in v] for k, v in data["terminal"].items()}
    return R, table, xstar, wstar


# ---------------------------------------------------------------- Part 2: controller
def ceil18(x):
    return f"{(x.numerator * 10**18 + x.denominator - 1) // x.denominator}e-18"


def part2(R, table, xstar, wstar, H, eps):
    delta = eps / 256
    a = delta / (1 - delta)
    b = [F(1, 3) + F(1, 100), F(1, 3) - F(1, 100), F(1, 3)]
    zs = []
    for s in range(H):
        Rb = [sum((R[r][c] * b[c] for c in range(3)), ZERO) for r in range(3)]
        raw = [2 * b[j] - Rb[j] / 2 for j in range(3)] if s % 2 == 0 else [b[j] - Rb[j] / 4 for j in range(3)]
        tot = sum(raw)
        zs.append([x / tot for x in raw])
        if s % 2 == 1:
            b = Rb
    S = 3 * H + 1
    tail = 3 * H
    hz, P = [], []
    for s in range(H):
        for j in range(3):
            p = [ZERO] * 12
            p[3 * (s % 2) + j] = delta
            hz.append(p)
            row = {}
            for k in range(3):
                row[3 * s + k] = row.get(3 * s + k, ZERO) + (1 - a) * zs[s][k]
                if s + 1 < H:
                    row[3 * (s + 1) + k] = a * zs[s + 1][k]
            if s + 1 == H:
                row[tail] = a
            P.append(row)
    pt = [ZERO] * 12
    pt[6] = delta
    hz.append(pt)
    P.append({tail: ONE})
    pi = [zs[0][k] for k in range(3)] + [ZERO] * (S - 3)
    m = Model(12, lambda A: table[A], [F(-1)] * 12, hz, P, pi)
    d, mu = m.terminal()
    never = 1 - sum(mu.values())
    J = sum((q for A, q in mu.items() if len(A) >= 2), ZERO)
    V = m.truthful()
    w = [sum((pi[s] * V[i][s] for s in range(S)), ZERO) for i in range(12)]
    w_from_law = [sum((q * table[A][i] for A, q in mu.items()), ZERO) - never for i in range(12)]
    assert w == w_from_law
    sing = [mu.get(frozenset([i]), ZERO) for i in range(12)]
    tv = (sum((abs(x - y) for x, y in zip(sing, xstar)), ZERO) + J + never) / 2
    err = max(abs(x - y) for x, y in zip(w, wstar))
    regrets = []
    for i in range(12):
        U = m.best(i)
        regrets.append(sum((pi[s] * (U[s] - V[i][s]) for s in range(S)), ZERO))
    reg = max(regrets)
    who = regrets.index(reg)
    print(f"H={H} roles, epsilon={eps}, delta={delta}, cues={S}")
    print(f"  first role law: " + " ".join(str(x) for x in zs[0]))
    print(f"  Never={never} J={J} terminal total variation to x*: {tv}")
    print(f"  initial payoff sup error: {float(err):.6e} (ceil {ceil18(err)})")
    print(f"  initial regret: {float(reg):.6e} (ceil {ceil18(reg)}), largest for player {who}")
    assert never == 0 and J == 0


# ---------------------------------------------------------------- Part 3: Proposition 2
def part3():
    pay = {frozenset([0]): [ZERO, ONE], frozenset([1]): [ONE, ZERO], frozenset([0, 1]): [ONE, ONE]}
    never = [F(-1), F(-1)]
    # two states: A (p = (1, 1/2)), D (all wait, self loop); everyone-waits row of A goes to D
    m = Model(2, lambda A: pay[A], never, [[ONE, F(1, 2)], [ZERO, ZERO]],
              [{1: ONE}, {1: ONE}], [ONE, ZERO])
    d, mu = m.terminal()
    assert mu == {frozenset([0]): F(1, 2), frozenset([0, 1]): F(1, 2)}
    V = m.truthful()
    for i in range(2):
        U = m.best(i)
        assert U[0] == V[i][0], (i, U, V)
    print(f"Proposition 2, two states: law {{1}}:1/2, {{1,2}}:1/2; truthful payoff ({V[0][0]}, {V[1][0]});"
          " best deviation values equal them: exact equilibrium")
    # one state: stationary hazards (p1, p2); player 1's regret >= mass of {1}
    grid = [F(k, 16) for k in range(17)]
    worst = None
    for p1 in grid:
        for p2 in grid:
            if p1 == 0 and p2 == 0:
                continue
            m1 = Model(2, lambda A: pay[A], never, [[p1, p2]], [{0: ONE}], [ONE])
            _, mu1 = m1.terminal()
            reg1 = m1.best(0)[0] - m1.truthful()[0][0]
            solo1 = mu1.get(frozenset([0]), ZERO)
            if p2 > 0:
                assert reg1 >= solo1
            else:
                assert mu1.get(frozenset([0, 1]), ZERO) == 0
            if p1 == 1 and p2 == F(1, 2):
                worst = (solo1, reg1, mu1)
    print("Proposition 2, one state: on the 16ths grid, p2 > 0 gives regret of player 1 >= mass of {1};"
          " p2 = 0 gives no joint mass")
    print("  at (p1, p2) = (1, 1/2): mass of {1} =", worst[0], ", regret of player 1 =", worst[1])


if __name__ == "__main__":
    args = sys.argv[1:]
    path = args.pop(0) if args and args[0].endswith(".json") else "rotation_game_table.json"
    cases = args or ["2:1", "3:1", "4:1/10", "6:1/10", "50:1/1000", "81:1/1000000"]
    R, table, xstar, wstar = part1(path)
    for c in cases:
        h, e = c.split(":")
        part2(R, table, xstar, wstar, int(h), F(e))
    part3()
