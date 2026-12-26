"""Independent two-point collocation and aperture integration. Diagnostics only."""

import numpy as np
from scipy.integrate import solve_bvp, quad
from scipy.special import roots_legendre
from math import pi


def model(e):
    # Unknown first zero R as a BVP parameter on r=t/R.
    # The singular matrix provides the -2 U_r/r term.
    r = np.linspace(0, 1, 220)

    def rhs(r, y, p):
        R = p[0]
        u = np.maximum(y[0], 0)
        return np.vstack((y[1], -(R**2) * u**1.5 * (1 - e * R**2 * r**2 * u)))

    sol = solve_bvp(
        rhs,
        lambda a, b, p: np.array([a[0] - 1, a[1], b[0]]),
        r,
        np.vstack(((1 - r * r) / (1 + 1.5 * r * r), -5 * r / (1 + 1.5 * r * r) ** 2)),
        p=[3.7],
        S=np.diag([0, -2]),
        tol=2e-8,
        max_nodes=20000,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    R = sol.p[0]
    A = -1 / sol.sol(1.0)[1]
    D = A * R**2 / (4 * pi)

    def rho(x):
        y = np.maximum(sol.sol(x)[0], 0)
        return D * y**1.5 * (1 - e * R**2 * x * x * y)

    def mass(x):
        return -A * x * x * sol.sol(x)[1]

    return R, A, D, rho, mass


nodes, weights = roots_legendre(100)


def aperture(rho, b):
    # Subtract the excluded band in the variable z=sqrt(r^2-b^2).
    r = (nodes + 1) / 2
    total = 2 * pi * weights @ (r**2 * rho(r) ** 2)
    c = np.sqrt(1 - b * b)
    z = c * r
    return total - 2 * pi * c * (weights @ (z**2 * rho(np.sqrt(b * b + z * z)) ** 2))


def direct(rho, b):
    def integrand(x):
        return (
            4
            * pi
            * x
            * x
            * rho(x) ** 2
            * (1 if x <= b else 1 - np.sqrt(1 - b * b / x**2))
        )

    return quad(integrand, 0, 1, points=[b], epsabs=1e-12, epsrel=1e-12)[0]


if __name__ == "__main__":
    for e in [0, 0.02]:
        R, A, D, rho, mass = model(e)
        print("e R A D", e, *[round(v, 9) for v in [R, A, D]])
        if abs(quad(lambda x: 4 * pi * x * x * rho(x), 0, 1)[0] - 1) > 1e-8:
            raise ArithmeticError("mass mismatch")
        for b in [0.05, 0.2, 0.5, 0.9, 1.0]:
            j = aperture(rho, b)
            if abs(direct(rho, b) - j) > 5e-9:
                raise ArithmeticError("projection discrepancy")
            print("aperture", b, round(j, 9))
        if e == 0 and abs(j - 0.59459312135456) > 1e-9:
            raise ArithmeticError("reference mismatch")
