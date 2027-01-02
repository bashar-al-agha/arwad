"""Reference results for the specification of generalised linear models, with 60 digits.

    python certify.py

Uses only the definition in README.md and Python's own decimal arithmetic: no statistics
software, so the results are independent of GNU R and of every implementation of Arwad.
Reads cases/<name>.csv (columns: y, w, then the design) and writes cases/<name>.result.csv.
"""
import csv
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 80
ONE = Decimal(1)
HERE = Path(__file__).resolve().parent / "cases"


def solve(a, b):
    """Gauss elimination with the largest pivot."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(m[i][k]))
        m[k], m[p] = m[p], m[k]
        for i in range(k + 1, n):
            f = m[i][k] / m[k][k]
            for j in range(k, n + 1):
                m[i][j] -= f * m[k][j]
    x = [Decimal(0)] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][j] * x[j] for j in range(i + 1, n))) / m[i][i]
    return x


def mean(family, eta):
    if family == "binomial":
        return ONE / (ONE + (-eta).exp())
    return eta.exp() if family == "poisson" else eta


def slope(family, mu):
    if family == "binomial":
        return mu * (ONE - mu)
    return mu if family == "poisson" else ONE


def log_ratio(y, mu):
    return y * (y / mu).ln() if y > 0 else Decimal(0)


def deviance(family, y, mu):
    if family == "binomial":
        return 2 * (log_ratio(y, mu) + log_ratio(ONE - y, ONE - mu))
    if family == "poisson":
        return 2 * (log_ratio(y, mu) - (y - mu))
    return (y - mu) ** 2


def fit(family, y, w, x):
    n, p = len(y), len(x[0])
    beta = [Decimal(0)] * p
    if family == "poisson":
        beta[0] = (sum(a * b for a, b in zip(w, y)) / sum(w)).ln()
    for step in range(200):
        mu = [mean(family, sum(x[i][j] * beta[j] for j in range(p))) for i in range(n)]
        v = [w[i] * slope(family, mu[i]) for i in range(n)]
        info = [[sum(x[i][j] * v[i] * x[i][k] for i in range(n)) for k in range(p)] for j in range(p)]
        score = [sum(x[i][j] * w[i] * (y[i] - mu[i]) for i in range(n)) for j in range(p)]
        delta = solve(info, score)
        beta = [b + d for b, d in zip(beta, delta)]
        if max(abs(d) for d in delta) < Decimal(10) ** -65:
            break
    else:
        raise SystemExit("no maximum found")
    mu = [mean(family, sum(x[i][j] * beta[j] for j in range(p))) for i in range(n)]
    dev = sum(w[i] * deviance(family, y[i], mu[i]) for i in range(n))
    phi = dev / (n - p) if family == "gaussian" else ONE
    se = []
    for j in range(p):
        unit = [ONE if k == j else Decimal(0) for k in range(p)]
        se.append((phi * solve(info, unit)[j]).sqrt())
    return beta, se, dev


def show(value):
    return "0" if abs(value) < Decimal(10) ** -50 else f"{value:.24e}"


def main():
    with open(HERE / "cases.csv", newline="") as f:
        cases = list(csv.DictReader(f))
    for case in cases:
        if case["result"] != "maximum":
            continue
        with open(HERE / (case["case"] + ".csv"), newline="") as f:
            rows = list(csv.reader(f))
        names = rows[0][2:]
        data = [[Decimal(c.split("/")[0]) / Decimal(c.split("/")[1]) if "/" in c else Decimal(c) for c in r] for r in rows[1:]]
        beta, se, dev = fit(case["family"], [r[0] for r in data], [r[1] for r in data], [r[2:] for r in data])
        with open(HERE / (case["case"] + ".result.csv"), "w", newline="\n") as f:
            f.write("quantity,estimate,standard_error\n")
            for name, b, s in zip(names, beta, se):
                f.write(f"{name},{show(b)},{show(s)}\n")
            f.write(f"deviance,{show(dev)},\n")
        print(case["case"], [f"{b:.6g}" for b in beta], f"{dev:.6g}", file=sys.stderr)


if __name__ == "__main__":
    main()
