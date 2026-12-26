"""Interval ODE and adjoint inequalities for a unit Lane-Emden sphere."""

from flint import arb as A, arb_series as S, ctx

ctx.prec = 192
N = 26
ctx.cap = 2 * N + 3


def need(b, what):
    if not b:
        raise ArithmeticError(what)


def pm(v):
    return A(0, abs(v).upper())


def span(v):
    return A(0).union(A(v))


def center(e):
    # Analytic in |t|<=1/2. Use through degree 2N of the regular expansion.
    t = S([0, 1])
    y, v = [A(1), A(0)], [A(0), A(0)]
    for n in range(2, 2 * N + 2):
        Y, V = S(y), S(v)
        y.append(
            A(0)
            if n % 2
            else -(Y * Y.sqrt() * (1 - e * t * t * Y))[n - 2] / (n * (n + 1))
        )
        v.append(
            A(0)
            if n % 2
            else -A("1.5") * (Y.sqrt() * V + 2 * Y * Y)[n - 2] / (n * (n + 1))
        )
    Y, V = S(y), S(v)
    t = S([0, 1])
    return [Y, Y.derivative(), V, V.derivative()] + [
        (t * t * w).integral()
        for w in [Y**3, Y * Y.sqrt() * V, Y * Y.sqrt() * (4 * Y + t * Y.derivative())]
    ]


def evaluate(poly, x, n):
    val = poly[n]
    for j in range(n - 1, -1, -1):
        val = val * x + poly[j]
    return val


def rhs(t, y, e):
    U, Up, V, Vp = y[:4]
    Q = U.sqrt()
    return [
        Up,
        -2 * Up / t - U * Q * (1 - e * t * t * U),
        Vp,
        -2 * Vp / t - A("1.5") * (Q * V + 2 * U * U),
    ]


def jet(t, y, e):
    T = S([t, 1])
    vals = [[v] for v in y[:4]]
    for n in range(1, N + 1):
        deriv = rhs(T, [S(c) for c in vals], e)
        for v, f in zip(vals, deriv):
            v.append(f[n - 1] / n)
    U, Up, V, Vp = map(S, vals)
    Q = U.sqrt()
    basis = [U**3, U * Q * V, U * Q * (4 * U + T * Up)]
    return [U, Up, V, Vp] + [c + (T * T * b).integral() for c, b in zip(y[4:], basis)]


def step(t, y, h, e):
    need(h > 0, "positive step")
    dt = span(h)
    T = t + dt
    box = [
        v + pm(A("1.05") * h * (abs(f) + A("0.005"))) for v, f in zip(y, rhs(t, y, e))
    ]
    for _ in range(15):
        pred = [v + dt * f for v, f in zip(y, rhs(T, box, e))]
        if all(a.contains(b) for a, b in zip(box, pred)):
            break
        box = [
            b + pm(A("0.25") * h * (abs(f) + A("0.005")))
            for b, f in zip(pred, rhs(T, box, e))
        ]
    else:
        raise ArithmeticError("Picard box")
    need(box[0] > 0, "pre-root")
    U, Up, V, Vp = box
    extra = [
        v + dt * T * T * f
        for v, f in zip(
            y[4:], [U**3, U * U.sqrt() * V, U * U.sqrt() * (4 * U + T * Up)]
        )
    ]
    a, b = jet(t, y, e), jet(T, box + extra, e)
    result = [evaluate(v, h, N - 1) + w[N] * h**N for v, w in zip(a, b)]
    return result, (t, h, a, b)


def shoot(e=A(0)):
    ctx.cap = 2 * N + 3
    centerjet = center(e)
    t = A(1) / 32
    err = A(2) ** (-112)
    y = [evaluate(v, t, 2 * N) + pm(err) for v in centerjet]
    ctx.cap = N + 1
    cells = []
    stop = A("3.653753736218") if e.is_zero() else A("3.7167")
    cap = stop + (A("1e-12") if e.is_zero() else A(".00015"))
    while t < stop:
        h = min(A(".02"), t / 10, (cap - t) / 10)
        if not t + h < stop:
            h = stop - t
            y, cell = step(t, y, h, e)
            cells.append(cell)
            t = stop
            break
        y, cell = step(t, y, h, e)
        cells.append(cell)
        t = t + h
    print("cells", len(cells), "final t", t.str(13))
    print("state", *[v.str(25) for v in y])
    return centerjet, cells, t, y


def root(t, y):
    # Continue on the positive side until the first zero, using coarse bounds.
    U, Up, V, Vp, I, J, K = y
    d = span(A("2e-12"))
    T = t + d
    need(0 < U < A("3e-13"), "last positive value")
    # For 0<=u<=3e-13, |U''|<1 and |V''|<1 on the following box.
    a, b, c = Up + pm(A("2.1e-12")), V + pm(A("2e-12")), Vp + pm(A("2.1e-12"))
    need(T > 3 and -A(".21") < a < -A(".2") and abs(b) < 1 and abs(c) < 1, "terminal")
    width = -U / a
    need(0 < width < A("2e-12"), "root bracket")
    R = t + width
    der = Up + width * (-2 * a / T + pm(A("1e-18")))
    vr = V + width * c
    vpr = Vp + width * (-2 * c / T + pm(A("2e-6")))
    A0 = -1 / (R * der)
    D = R * R * A0 / (4 * A.pi())
    total = 4 * A.pi() * D * D / (R**3) * (I + pm(A("1e-45")))
    coeff = (2 * total / D + vr) * A0
    print("R,A,D,J", *[v.str(18) for v in (R, A0, D, total)])
    need(A(".5945931213") < total < A(".5945931214"), "J")
    need(A("3.653753736219") < R < A("3.653753736220"), "radius")
    return R, A0, D, coeff, vr, vpr


def tests(r2, g, h, weight):
    P = A("2.172") - A("1.26") * r2
    return [
        h + weight * (A(".095") - P),
        weight * (P + A(".095")) - h,
        4 * g - A("2.5") * h - weight * (A("1.75") + A(".50") * r2),
    ]


def require(vals, context):
    if not all(x > 0 for x in vals):
        raise ArithmeticError((context, vals))


def center_bounds(Y, constants):
    R, A0, D, c, _, _ = constants
    # Evaluate the central power series on [0,1/32]; the analytic tail is bounded as in shoot().
    x = span(A(1) / 32)
    U, Up, V, Vp = [evaluate(v, x, 2 * N) + pm(A(2) ** (-112)) for v in Y[:4]]
    Q = D * (2 * U * U.sqrt() + V + c * (4 * U + x * Up))
    # The integral mean of U^1.5 Q over smaller radii is also in this ball.
    g = A("2.5") * U * U.sqrt() * Q / (3 * A0 * U * U * U.sqrt())
    h = (Q / A0 - x * Up * g) / U
    require(tests(x * x / R**2, g, h, 1), "center")


def numerators(T, Y, constants):
    R, A0, D, c, _, _ = constants
    U, Up, V, Vp, I, J, K = Y
    Q = D / A0 * (2 * U * U.sqrt() + V + c * (4 * U + T * Up))
    z = T**3 * U * U * U.sqrt()
    g = A("2.5") * D / A0 * (2 * I + J + c * K)
    h = z * Q - T * Up * g
    return tests(T * T / R**2, g * U, h, z * U)


def interior(cells, constants):
    R = constants[0]
    count = 0
    for t, h, a, b in cells:
        if R - t < A(".00012"):
            return R - t, count
        A1 = numerators(S([t, 1]), a, constants)
        B1 = numerators(S([t + span(h), 1]), b, constants)

        def sub(l, r, depth):
            nonlocal count
            y = l + span(r - l)
            values = [evaluate(v, y, N - 1) + w[N] * y**N for v, w in zip(A1, B1)]
            if all(v > 0 for v in values):
                count += 1
                return
            if depth == 0:
                require(values, (t, h, l, r))
            sub(l, (l + r) / 2, depth - 1)
            sub((l + r) / 2, r, depth - 1)

        sub(A(0), h, 8)
    raise ArithmeticError("terminal segment missing")


def edge(dt, constants):
    R, A0, D, c, vr, vpr = constants
    # Bound r>=1-dt/R. On this interval 0<=U<=3e-5, |U'|<.21, |V|<1, |V'|<1.
    need(dt < A(".00012") and A0 < A("1.35") and R > 3, "edge geometry")
    r = 1 - span(dt / R)
    Up = -1 / (R * A0) + pm(dt)
    V = vr + pm(dt)
    Vp = vpr + pm(dt)
    need(
        abs(Up) < A(".21")
        and abs(V) < 1
        and abs(Vp) < 1
        and dt * A(".21") < A(".00003"),
        "edge",
    )
    # Work with sqrt(U) to avoid interval dependency at zero.
    q = span(A(".0055"))
    U = q * q
    M = -r * r * A0 * R * Up
    Mp = 4 * A.pi() * r * r * D * U * q
    Q = D * (2 * U * q + V + c * (4 * U + r * R * Up))
    Qp = D * R * (3 * q * Up + Vp + c * (3 * Up - r * R * U * q))
    Y = -(r**4) * Q / M
    Yp = r * r / M * (4 * r**3 * Q / M + r**4 * Qp / M - r**4 * Q * Mp / (M * M))
    g = Y / r**3
    h = -M / r**4 * Yp * 2 / 7
    require(tests(r * r, g, h, 1), "boundary")
    need(A("1.18") < g < A("1.20") and A(".84") < h < A(".86"), "surface bounds")
    print("endpoint g,H", g.str(8), h.str(8))


def scalar(k2=A(20), tol=A(".095"), gap=A(".03")):
    k = k2.sqrt()
    need(
        A.pi() < k < 2 * A.pi() and k.sin() - k * k.cos() > 0,
        "positive comparison function",
    )
    a, b = A("2.172"), A("1.26")
    const = (a - A(".875") + b * b / ((b + A(".25")) * A.pi() ** 2)) / k2 + tol / (
        A.pi() * k
    )
    need(4 * A.pi() * const < 1 - gap, "coercivity")
    return 4 * A.pi() * const


def negative_controls(coeff, dt):
    failures = 0

    def change(index, value):
        seq = list(coeff)
        seq[index] = value
        return tuple(seq)

    bad = [
        lambda: scalar(A(21)),
        lambda: scalar(tol=A(".15")),
        lambda: scalar(gap=A(".04")),
        lambda: edge(dt, change(3, -coeff[3])),
        lambda: edge(dt, change(4, -coeff[4])),
        lambda: edge(dt, change(5, -coeff[5])),
        lambda: edge(dt, change(2, coeff[2] / 2)),
    ]
    for test in bad:
        try:
            test()
        except ArithmeticError:
            failures += 1
        else:
            raise ArithmeticError("accepted invalid test")
    print("altered inputs rejected", failures)


def verify():
    print("quadratic factor", scalar().str(16))
    Y, cells, t, y = shoot()
    coeff = root(t, y)
    center_bounds(Y, coeff)
    dt, count = interior(cells, coeff)
    print("interior cells", count)
    edge(dt, coeff)
    negative_controls(coeff, dt)
    need(coeff[2] / (coeff[1] * coeff[1].sqrt()) < A(".92"), "surface coefficient")
    _, _, a, Y1 = shoot(A(".02"))
    need(
        A("3.71669") < a < A("3.71671")
        and 0 < Y1[0] < A(".00003")
        and -A(".21") < Y1[1] < -A(".18"),
        "second shot",
    )
    # While U>=0 for the next .0002, |U"|<1 by the radial equation.
    b = a + span(A(".0002"))
    d = Y1[1] + pm(A(".0002"))
    need(Y1[0] + A(".0002") * d < 0, "second zero")
    A1 = -1 / (b * d)
    C1 = b * b / (4 * A.pi() * A1.sqrt())
    print("anisotropic A,D,C", A1.str(6), (C1 * A1 * A1.sqrt()).str(6), C1.str(6))
    need(
        C1 > A(".93")
        and b < 4
        and C1 * A1 * A1.sqrt() > A("1.47")
        and coeff[2] < A("1.44"),
        "strict crossing",
    )


if __name__ == "__main__":
    verify()
