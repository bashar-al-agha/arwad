"""DEA scores in exact rational arithmetic: a two-phase simplex method with Bland's rule on fractions.Fraction.

Input (a text file), one block per program: "case <label> <rts> <in|out> <N> <m> <s>", then the unit's m inputs, its
s outputs, then N lines with a reference unit's inputs and outputs; all numbers as hexadecimal floats, so that nothing
is rounded on the way. Output, one line per program: "<label> <score>", the exact optimum rounded once to a double, or
"infeasible" or "unbounded". With --slacks, a third column holds the largest sum of the input and output slacks at that
score. Usage: python exact_lp.py <file> [--slacks]
"""
import sys
from fractions import Fraction


def simplex(tab, basis, usable):
    """Minimise the last row of the tableau; Bland's rule, so it always ends."""
    rows = len(tab) - 1
    while True:
        col = next((j for j, ok in enumerate(usable) if ok and tab[rows][j] < 0), None)
        if col is None:
            return "optimal"
        best = None
        for i in range(rows):
            if tab[i][col] > 0:
                key = (tab[i][-1] / tab[i][col], basis[i], i)
                if best is None or key < best:
                    best = key
        if best is None:
            return "unbounded"
        pivot(tab, basis, best[2], col)


def pivot(tab, basis, row, col):
    p = tab[row][col]
    tab[row] = [v / p for v in tab[row]]
    for i, r in enumerate(tab):
        if i != row and r[col] != 0:
            f = r[col]
            tab[i] = [a - f * b if b else a for a, b in zip(r, tab[row])]
    basis[row] = col


def score(rts, ori, xo, yo, X, Y, slacks_too=False):
    """theta (input) or phi (output) of one unit against the reference units; also the largest sum of slacks, if asked."""
    n, zero, one = len(X), Fraction(0), Fraction(1)
    rows = []  # coefficients of the n weights and the score, sign of the slack, right-hand side
    for i, x in enumerate(xo):
        rows.append(([X[j][i] for j in range(n)] + [-x if ori == "in" else zero], 1, zero if ori == "in" else x))
    for r, y in enumerate(yo):
        rows.append(([Y[j][r] for j in range(n)] + [zero if ori == "in" else -y], -1, y if ori == "in" else zero))
    if rts != "crs":
        rows.append(([one] * n + [zero], {"vrs": 0, "drs": 1, "irs": -1}[rts], one))
    k, slacks = len(rows), sum(1 for r in rows if r[1])
    first_art = n + 1 + slacks
    total = first_art + k
    tab, basis, at = [], [], n + 1
    for i, (coef, sign, rhs) in enumerate(rows):
        row = coef + [zero] * (slacks + k) + [rhs]
        if sign:
            row[at] = Fraction(sign)
            at += 1
        if rhs < 0:
            row = [-v for v in row]
        row[first_art + i] = one
        tab.append(row)
        basis.append(first_art + i)
    # Phase 1: the sum of the artificial variables.
    tab.append([-sum(tab[i][j] for i in range(k)) if j < first_art or j == total else zero for j in range(total + 1)])
    usable = [j < first_art for j in range(total)]
    simplex(tab, basis, usable)
    if tab[k][-1] != 0:
        return "infeasible"
    for i in range(k):
        if basis[i] >= first_art:
            col = next((j for j in range(first_art) if tab[i][j] != 0), None)
            if col is not None:
                pivot(tab, basis, i, col)
    # Phase 2: the score.
    cost = [zero] * (total + 1)
    cost[n] = one if ori == "in" else -one
    for i in range(k):
        if cost[basis[i]] != 0:
            f = cost[basis[i]]
            cost = [a - f * b for a, b in zip(cost, tab[i])]
    tab[k] = cost
    if simplex(tab, basis, usable) == "unbounded":
        return "unbounded"
    best = -tab[k][-1] if ori == "in" else tab[k][-1]
    if not slacks_too:
        return best
    # Second stage: only columns that leave the score as it is; the slacks of the inputs and outputs come first.
    usable = [ok and tab[k][j] == 0 for j, ok in enumerate(usable)]
    cost = [-one if n < j <= n + len(xo) + len(yo) else zero for j in range(total + 1)]
    for i in range(k):
        if cost[basis[i]] != 0:
            f = cost[basis[i]]
            cost = [a - f * b for a, b in zip(cost, tab[i])]
    tab[k] = cost
    return best, "unbounded" if simplex(tab, basis, usable) == "unbounded" else tab[k][-1]


def text(v):
    return v if isinstance(v, str) else repr(float(v))


def main(path, slacks_too=False):
    with open(path) as f:
        lines = f.read().split("\n")
    at = 0
    while at < len(lines) and lines[at].strip():
        _, label, rts, ori, n, m, _ = lines[at].split()
        n, m = int(n), int(m)
        num = [[Fraction(float.fromhex(v)) for v in line.split()] for line in lines[at + 1:at + 3 + n]]
        v = score(rts, ori, num[0], num[1], [r[:m] for r in num[2:]], [r[m:] for r in num[2:]], slacks_too)
        print(label, *([text(e) for e in v] if isinstance(v, tuple) else [text(v)]))
        at += 3 + n


if __name__ == "__main__":
    main(sys.argv[1], "--slacks" in sys.argv[2:])
