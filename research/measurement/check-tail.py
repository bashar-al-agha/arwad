"""Independent numerical reference for a Gaussian cross-loading example."""

from math import sqrt
from scipy.integrate import quad
from scipy.stats import chi2, nct

n = 1200
x = 0.66990489357427485
rho = 0.55158571770002207
t = x * sqrt((n - 2) / (1 - x**2))


def integrand(u):
    noncentrality = rho * sqrt(u / (1 - rho**2))
    return nct.sf(t, n - 2, noncentrality) * chi2.pdf(u, n - 1)


if __name__ == "__main__":
    value, err = quad(integrand, 400, 2200, epsabs=1e-17, epsrel=1e-10)
    omitted = chi2.cdf(400, n - 1) + chi2.sf(2200, n - 1)
    print(f"Tail {value:.16g}, estimated integration error {err:.3g}, omitted mass {omitted:.3g}")
    assert err + omitted < 1e-17
