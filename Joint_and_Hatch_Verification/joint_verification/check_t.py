"""Independent forward solutions for the T joint in Section 4.2.

NumPy and SciPy are needed. Recompute the two-sided differences in ordinary
binary64 arithmetic and with 34-digit assembly and equilibrium solves. For
the latter, double precision supplies only initial guesses for quadrature
nodes and for the calibration eigenvectors. All geometry is in mm.
"""
import os
import argparse
import csv
import json
from decimal import Decimal, getcontext
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

# Make the small matrix factorizations single-threaded in each worker.
for variable in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parent
FIELDS = ("ks", "compliance", "volume")


def solve(a, rhs, extended):
    """Partial pivoting for decimal arrays."""
    if not extended:
        return np.linalg.solve(a, rhs)
    m, y = a.copy(), rhs.copy()
    for i in range(len(m)):
        r = i + np.argmax(abs(m[i:, i]))
        if i != r:
            m[[i, r]] = m[[r, i]]
            y[[i, r]] = y[[r, i]]
        y[i] /= m[i, i]
        m[i, i+1:] /= m[i, i]
        y[i+1:] -= m[i+1:, i, None] * y[i]
        m[i+1:, i+1:] -= m[i+1:, i, None] * m[i, i+1:]
    for i in reversed(range(len(m))):
        y[:i] -= m[:i, i, None] * y[i]
    return y


def quadrature(n, extended):
    t, w = leggauss(n)
    if not extended:
        return t, w
    x = np.array([Decimal(str(y)) for y in t])
    for _ in range(4):
        p, dp = 1, x
        for k in range(2, n+1):
            p, dp = dp, ((2*k-1)*x*dp-(k-1)*p)/k
        deriv = n*(p-x*dp)/(1-x*x)
        x -= dp/deriv
    return x, 2/((1-x*x)*deriv**2)


def basis(t, knots, degree, derivative=0):
    """Open knot vector. At knots use the right span except at the end."""
    if degree == 0:
        return np.column_stack([((a <= t) & (t < b)) | ((t == 1) & (b == 1) & (a < b))
                                for a, b in zip(knots, knots[1:])]).astype(int)
    lower = basis(t, knots, degree-1, max(0, derivative-1))
    r = np.zeros((len(t), len(knots)-degree-1), dtype=t.dtype)
    for j in range(r.shape[1]):
        a, b, c, d = knots[j], knots[j+1], knots[j+degree], knots[j+degree+1]
        if c > a:
            r[:, j] += lower[:, j] * (t*0+degree if derivative else t-a)/(c-a)
        if d > b:
            r[:, j] += lower[:, j+1] * (t*0-degree if derivative else d-t)/(d-b)
    return r


def tensor(a, b):
    return (a[:, :, None]*b[:, None, :]).reshape(len(a), -1)


def gram(a, b, weight, mat):
    r = a.reshape(-1, a.shape[-1])
    s = (mat @ b)*weight[:, None, None]
    return r.T @ s.reshape(-1, s.shape[-1])


def element(phi, membrane, bending, weights, dm, db, extended):
    m = gram(phi, phi, weights, dm)
    g = gram(phi, membrane, weights, dm)
    z = solve(m, g, extended)
    k = g.T @ z + gram(bending, bending, weights, db)
    return z, (k+k.T)/2


def penalty(j, k, weight, extended):
    a = j.reshape(-1, j.shape[-1])
    b = (weight[:, None, None]*j).reshape(a.shape)
    m = a.T @ b
    scale = 1/np.sqrt(np.diag(k).astype(float))
    def scaled(x):
        return scale[:, None]*x.astype(float)*scale[None, :]
    val, vec = eigh(scaled(m), scaled(k))
    if not extended:
        return 9*val[-1]
    # One inverse iteration and the Rayleigh quotient in decimal arithmetic.
    v = np.array([Decimal(str(x)) for x in scale*vec[:, -1]])
    v = solve(m-Decimal(str(val[-1]))*k, (k@v)[:, None], True)[:, 0]
    return 9*(v@m@v)/(v@k@v)


def model(beta, extended, inspect=False):
    getcontext().prec = 34
    cast = Decimal if extended else float
    dtype = object if extended else float
    zero, one = cast(0), cast(1)
    half = one/2
    def zeros(*shape):
        return np.full(shape, zero, dtype=dtype)
    def root(x):
        return np.sqrt(x)
    nu, t = cast("0.3"), 5
    c = np.array([[one, nu, zero], [nu, one, zero], [zero, zero, (1-nu)/2]]) * (210000/(1-nu**2))
    dm, db = t*c, c*t**3/12
    knots = [zero]*4+[one]*4
    split = [zero]*4+[half]+[one]*4
    control = np.array([cast(384)]+[cast(384)+cast(str(x)) for x in beta])
    def g(x, d=0):
        return basis(x, knots, 3, d)@control/768

    def web(q, r):
        def du(i, j):
            return tensor(basis(q, split, 3, i)[:, 2:], basis(r, knots, 3, j))/768**(i+j)
        u = basis(q, split[1:-1], 2)
        v = basis(r, knots[1:-1], 2)
        phi = zeros(len(q), 3, 43)
        phi[:, 0, :16] = tensor(u, basis(r, knots, 3))
        phi[:, 1, 16:31] = tensor(basis(q, split, 3), v)
        phi[:, 2, 31:] = tensor(u, v)
        bm = zeros(len(q), 3, 36)
        bm[:, 0, 0::3], bm[:, 1, 1::3] = du(1, 0), du(0, 1)
        bm[:, 2, 0::3], bm[:, 2, 1::3] = du(0, 1), du(1, 0)
        bb = zeros(len(q), 3, 36)
        bb[:, 0, 2::3], bb[:, 1, 2::3], bb[:, 2, 2::3] = du(2, 0), du(0, 2), 2*du(1, 1)
        return phi, bm, bb, du

    def panel(q, r):
        x, y = basis(q, knots, 3), basis(r, knots, 3)
        u, v = basis(q, knots[1:-1], 2), basis(r, knots[1:-1], 2)
        phi = zeros(len(q), 3, 33)
        phi[:, 0, :12], phi[:, 1, 12:24], phi[:, 2, 24:] = tensor(u, y), tensor(x, v), tensor(u, v)
        def du(i, j):
            return tensor(basis(q, knots, 3, i)[:, 2:], basis(r, knots, 3, j))
        slope = g(q, 1)
        dl = root(1+slope*slope)
        tau = np.stack((1/dl, slope/dl, 0*q), axis=1)
        z = zeros(len(q), 3)
        z[:, 2] = one
        normal = np.stack((slope/dl, -1/dl, 0*q), axis=1)
        ux = du(1, 0)/(768*dl[:, None])
        uz = du(0, 1)/96
        uxx = (du(2, 0)-du(1, 0)*(slope*g(q, 2)/dl**2)[:, None])/(768*dl[:, None])**2
        uzz, uxz = du(0, 2)/96**2, du(1, 1)/(768*dl[:, None]*96)
        bm = np.stack((tensor(ux, tau), tensor(uz, z), tensor(ux, z)+tensor(uz, tau)), axis=1)
        bb = np.stack((tensor(uxx, normal), tensor(uzz, normal), 2*tensor(uxz, normal)), axis=1)
        n = zeros(len(q), 4, 24)
        n[:, 3] = tensor(uz, normal)
        for i in range(3):
            n[:, i, i::3] = du(0, 0)
        return phi, bm, bb, n

    a, wa = quadrature(16, extended)
    b, wb = quadrature(8, extended)
    x = np.concatenate(((1+a)/4, (3+a)/4))
    wx = np.tile(wa/4, 2)
    weights = ((wx*g(x))[:, None]*wb/2).ravel()*768**2
    phi, bm, bb, _ = web(np.repeat(x, 8), (g(x)[:, None]*(1+b)/2).ravel())
    z, k = element(phi, bm, bb, weights, dm, db, extended)
    x1 = (1+a)/2
    w1 = (wa[:, None]*wb/4).ravel()*768*96*root(1+g(np.repeat(x1, 8), 1)**2)
    phi1, bm1, bb1, _ = panel(np.repeat(x1, 8), np.tile((1+b)/2, 16))
    z1, k1 = element(phi1, bm1, bb1, w1, dm, db, extended)

    # Edge operators on the web. Endpoint forces are distributed within
    # each half span by the cardinal polynomials of its 16 Gauss points.
    q = np.concatenate((x, [zero, half, half, one]))
    ph, _, bend, du = web(q, g(q))
    dl = root(1+g(q, 1)**2)
    tx, ty = 1/dl, g(q, 1)/dl
    mx, my = -ty, tx
    ww = wx*768*dl[:32]
    n = dm @ ph @ z
    moment = db @ bend
    j = zeros(len(q), 4, 36)
    j[:, 0] = mx[:, None]*n[:, 0]+my[:, None]*n[:, 2]
    j[:, 1] = my[:, None]*n[:, 1]+mx[:, None]*n[:, 2]

    def component(mat, ex, ey, fx, fy):
        return ((ex*fx)[:, None]*mat[:, 0]+(ey*fy)[:, None]*mat[:, 1]
                +(ex*fy+ey*fx)[:, None]*mat[:, 2])

    twist = component(moment, mx, my, tx, ty)
    j[:, 3] = component(moment, mx, my, mx, my)
    mtt = component(moment, tx, ty, tx, ty)
    a30, a21, a12, a03 = du(3, 0), du(2, 1), du(1, 2), du(0, 3)
    ds = db @ np.stack((tx[:, None]*a30+ty[:, None]*a21,
                        tx[:, None]*a12+ty[:, None]*a03,
                        2*(tx[:, None]*a21+ty[:, None]*a12)), axis=1)
    dt = component(ds, mx, my, tx, ty)
    dt += (g(q, 2)/768/dl**3)[:, None]*(j[:, 3, 2::3]-mtt[:, 2::3])
    j[:, 2, 2::3] = -dt-db[0, 0]*(mx[:, None]*(a30+a12)+my[:, None]*(a21+a03))
    n = zeros(len(q), 4, 36)
    for i in range(3):
        n[:, i, i::3] = du(0, 0)
    n[:, 3, 2::3] = mx[:, None]*du(1, 0)+my[:, None]*du(0, 1)
    jump = np.concatenate((n, -panel(q, q*0+half)[3]), axis=2)[:32]
    load = j[:32].copy()
    for i in range(2):
        span = slice(16*i, 16*i+16)
        nodes = q[span]
        for end, sign in enumerate((-1, 1)):
            idx = 32+2*i+end
            for pos, xi in enumerate(nodes):
                other = np.delete(nodes, pos)
                cardinal = np.prod((q[idx]-other)/(xi-other))
                row = 16*i+pos
                load[row, 2] += sign*cardinal*twist[idx]/ww[row]
    et = penalty(load[:, :3], k, ww, extended)
    er = penalty(load[:, 3:], k, ww, extended)
    matrix = zeros(60, 60)
    matrix[:36, :36], matrix[36:, 36:] = k, k1
    op = zeros(60, 60)
    op[:, :36] = jump.reshape(-1, 60).T @ (ww[:, None, None]*load).reshape(-1, 36)
    matrix -= op+op.T
    matrix += gram(jump, jump, ww, np.diag([et, et, et, er]))
    force = zeros(60, 1)
    force[-1, 0] = cast(1000)
    u = solve(matrix, force, extended).ravel()

    def stress(u):
        vm = []
        for bending, mem, disp in ((bb, phi@z, u[:36]), (bb1, phi1@z1, u[36:])):
            for h in (-t*half, t*half):
                sx, sy, xy = c @ ((mem-h*bending)@disp).T
                vm.extend(root(sx**2+sy**2-sx*sy+3*xy**2))
        assert len(vm) == 768
        peak = max(vm)
        if extended:
            return peak+sum((v-peak).exp() for v in vm).ln()
        return peak+np.log(np.exp(np.array(vm)-peak).sum())

    def values(disp):
        return stress(disp), 1000*disp[-1], t*(sum(weights)+sum(w1))
    if inspect:
        return matrix, force, u, values
    return values(u)


def evaluate(spec):
    # The same model and load are used throughout. Vary assembly and
    # equilibrium arithmetic independently at the same design.
    h, i, sign, alpha = spec
    beta = [Decimal(str(x)) for x in alpha]
    beta[i] += sign*Decimal(h)
    k, f, u, values = model(beta, True, inspect=True)
    k64, f64, u64, values64 = model(beta, False, inspect=True)
    kd = np.vectorize(Decimal.from_float, otypes=[object])(k64)
    rounded = solve(kd, f, True).ravel()
    kseed = k.astype(float)
    seed = np.linalg.solve(kseed, f64).ravel()

    def extended(x):
        return np.array([Decimal.from_float(float(v)) for v in x])

    # Diagnostic refinement on the 34-digit matrix. This is independent
    # of the two-component operator implementation used for the paper.
    start = extended(seed)
    correction = np.linalg.solve(kseed, (f[:, 0]-k@start).astype(float))
    fixed = start+extended(correction)
    # Hold stress recovery fixed in the two single-stage comparisons.
    return (h, i, sign), {
        "binary64": values64(u64),
        "binary64_matrix_decimal_solve": values(rounded),
        "decimal_matrix_binary64_solve": values(start),
        "decimal_matrix_refined": values(fixed),
        "decimal": values(u),
    }


def calculate(directory, workers):
    with (directory / "T_signed_responses.csv").open(encoding="utf8", newline="") as stream:
        inputs = list(csv.DictReader(stream))
    getcontext().prec = 34
    center = next(r for r in inputs if r["sign"] == "0")
    gradient = {f: [Decimal.from_float(float(center[f+"_g"+str(i)])) for i in (1, 2, 3)] for f in FIELDS}
    alpha = [center["beta"+str(i)+"_mm"] for i in (1, 2, 3)]
    rows = [r for r in inputs if r is not center]
    specs = [(r["step_mm"], int(r["component"])-1, int(r["sign"]), alpha) for r in rows]
    assert len({spec[:3] for spec in specs}) == len(specs) == 30
    for r, (h, i, s, _) in zip(rows, specs):
        for pos, value in enumerate(alpha):
            assert Decimal(r["beta"+str(pos+1)+"_mm"]) == Decimal(value)+(s if i == pos else 0)*Decimal(h)
    data = {}
    for row, spec in zip(rows, specs):
        data[spec[:3]] = {"original": tuple(Decimal.from_float(float(row[f])) for f in FIELDS)}
    if workers:
        if workers == 1:
            work = map(evaluate, specs)
            for key, values in work:
                data[key].update(values)
        else:
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for key, values in pool.map(evaluate, specs):
                    data[key].update(values)
    result = []
    for step in sorted(set(k[0] for k in data), key=Decimal, reverse=True):
        for method in data[(step, 0, 1)]:
            result_row = {"step_mm": step, "method": method}
            for col, name in enumerate(FIELDS):
                def val(i, s):
                    v = data[(step, i, s)][method][col]
                    return v if isinstance(v, Decimal) else Decimal.from_float(float(v))
                denominator = 2*(Decimal.from_float(float(step)) if method == "original" else Decimal(step))
                delta = [(val(i, 1)-val(i, -1))/denominator for i in range(3)]
                g = gradient[name]
                d = sum((x-y)**2 for x, y in zip(delta, g))
                result_row[name+"_relative_error"] = float((d/sum(x*x for x in g)).sqrt())
            result.append(result_row)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1,
                   help="0 to check archived values only, or a positive number for the independent solves")
    p.add_argument("--output", type=Path, help="optional new CSV file")
    args = p.parse_args()
    if args.workers < 0:
        p.error("workers must be nonnegative")
    rows = calculate(ROOT, args.workers)
    for r in rows:
        print(r["step_mm"], r["method"], *(f"{e:.7g}" for e in list(r.values())[2:]))
    if args.output is not None:
        with args.output.open("x", newline="", encoding="utf8") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
