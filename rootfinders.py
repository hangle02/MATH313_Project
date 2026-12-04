"""
Root-finding methods from Sauer, Numerical Analysis (3rd ed.), Chapter 1.

Every method returns (root, history, n_fevals), where `history` is the list
of iterates x_0, x_1, ... so that error / convergence-order analysis can be
done afterwards against a high-accuracy reference root.
"""
import math

EPS = 2.220446049250313e-16


def bisection(f, a, b, tol=1e-12, maxit=200):
    """Sauer Sec. 1.1. Stops when half the bracket width is < tol."""
    fa, fb = f(a), f(b)
    nf = 2
    if fa * fb > 0:
        raise ValueError("f(a) and f(b) must have opposite signs")
    hist = []
    for _ in range(maxit):
        c = 0.5 * (a + b)
        fc = f(c)
        nf += 1
        hist.append(c)
        if fc == 0 or 0.5 * (b - a) < tol:
            break
        if fa * fc < 0:
            b, fb = c, fc
        else:
            a, fa = c, fc
    return hist[-1], hist, nf


def fixed_point(g, x0, tol=1e-12, maxit=200):
    """Sauer Sec. 1.2. x_{k+1} = g(x_k); stops when |x_{k+1} - x_k| < tol."""
    hist = [x0]
    x = x0
    for _ in range(maxit):
        x_new = g(x)
        hist.append(x_new)
        if not math.isfinite(x_new):
            break
        if abs(x_new - x) < tol:
            x = x_new
            break
        x = x_new
    return x, hist, len(hist) - 1


def newton(f, df, x0, tol=1e-12, maxit=200, m=1):
    """Sauer Sec. 1.4. m > 1 gives the modified Newton method for a root of
    multiplicity m (Sauer Thm 1.13).  Stops when |step| < tol."""
    hist = [x0]
    x = x0
    nf = 0
    for _ in range(maxit):
        fx, dfx = f(x), df(x)
        nf += 2
        if dfx == 0 or not math.isfinite(fx) or not math.isfinite(dfx):
            break
        step = m * fx / dfx
        x = x - step
        hist.append(x)
        if not math.isfinite(x) or abs(step) < tol or fx == 0:
            break
    return x, hist, nf


def secant(f, x0, x1, tol=1e-12, maxit=200):
    """Sauer Sec. 1.5. Stops when |x_{k+1} - x_k| < tol."""
    hist = [x0, x1]
    f0, f1 = f(x0), f(x1)
    nf = 2
    for _ in range(maxit):
        if f1 == f0:
            break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        hist.append(x2)
        if abs(x2 - x1) < tol or not math.isfinite(x2):
            break
        x0, f0 = x1, f1
        x1, f1 = x2, f(x2)
        nf += 1
    return hist[-1], hist, nf


def brent(f, a, b, tol=1e-12, maxit=200):
    """Brent's method (Brent 1973; Sauer Sec. 1.5): inverse quadratic
    interpolation / secant steps, safeguarded by bisection.
    Also returns how many steps of each kind were taken."""
    fa, fb = f(a), f(b)
    nf = 2
    if fa * fb > 0:
        raise ValueError("f(a) and f(b) must have opposite signs")
    c, fc = a, fa
    d = e = b - a
    hist = [b]
    kinds = {"bisection": 0, "secant": 0, "IQI": 0}
    for _ in range(maxit):
        if fb * fc > 0:
            c, fc = a, fa
            d = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = 2 * EPS * abs(b) + 0.5 * tol
        xm = 0.5 * (c - b)
        if abs(xm) <= tol1 or fb == 0:
            break
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p, q, kind = 2 * xm * s, 1 - s, "secant"
            else:
                q, r = fa / fc, fb / fc
                p = s * (2 * xm * q * (q - r) - (b - a) * (r - 1))
                q = (q - 1) * (r - 1) * (s - 1)
                kind = "IQI"
            if p > 0:
                q = -q
            p = abs(p)
            if 2 * p < min(3 * xm * q - abs(tol1 * q), abs(e * q)):
                e, d = d, p / q
            else:
                d = e = xm
                kind = "bisection"
        else:
            d = e = xm
            kind = "bisection"
        kinds[kind] += 1
        a, fa = b, fb
        b += d if abs(d) > tol1 else math.copysign(tol1, xm)
        fb = f(b)
        nf += 1
        hist.append(b)
    return b, hist, nf, kinds


def newton_safe(f, df, a, b, x0=None, tol=1e-12, maxit=200):
    """Safeguarded Newton (our own variant, in the spirit of rtsafe).

    Keeps a sign-change bracket [a, b] at every step.  Takes the Newton step
    when it lands strictly inside the bracket, otherwise bisects.  Hence:
      * it always converges (the bracket never grows, and bisection alone
        halves it), and
      * once Newton steps are accepted near a simple root, convergence is
        quadratic (Sauer Thm 1.11).
    Returns (root, history, n_fevals, kinds)."""
    fa, fb = f(a), f(b)
    nf = 2
    if fa * fb > 0:
        raise ValueError("f(a) and f(b) must have opposite signs")
    x = 0.5 * (a + b) if x0 is None else min(max(x0, a), b)
    hist = [x]
    kinds = {"newton": 0, "bisection": 0}
    for _ in range(maxit):
        fx, dfx = f(x), df(x)
        nf += 2
        if fx == 0:
            break
        # shrink the bracket using the sign at x
        if fa * fx < 0:
            b, fb = x, fx
        else:
            a, fa = x, fx
        newt = x - fx / dfx if dfx != 0 and math.isfinite(dfx) else float("nan")
        if math.isfinite(newt) and a < newt < b:
            step, x, kind = newt - x, newt, "newton"
        else:
            x_new = 0.5 * (a + b)
            step, x, kind = x_new - x, x_new, "bisection"
        kinds[kind] += 1
        hist.append(x)
        if abs(step) < tol or (b - a) < tol:
            break
    return x, hist, nf, kinds


def golden_max(phi, a, b, tol=1e-10, maxit=200):
    """Golden-section search for the maximiser of a unimodal phi on [a, b]
    (Sauer Sec. 13.1).  Returns (x, phi(x))."""
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = phi(c), phi(d)
    for _ in range(maxit):
        if b - a < tol:
            break
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = phi(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = phi(d)
    x = 0.5 * (a + b)
    return x, phi(x)


def reference_root(f, a, b):
    """Bisect until the bracket cannot shrink further in double precision:
    the result is the correctly-bracketed root to ~1 ulp."""
    fa = f(a)
    while True:
        c = 0.5 * (a + b)
        if c == a or c == b:
            return c
        fc = f(c)
        if fc == 0:
            return c
        if fa * fc < 0:
            b = c
        else:
            a, fa = c, fc


def errors(hist, root):
    return [abs(x - root) for x in hist]


def iters_to_tol(hist, root, tol=1e-12):
    """First iteration index k with |x_k - root| < tol (None if never)."""
    for k, x in enumerate(hist):
        if abs(x - root) < tol:
            return k
    return None


def observed_order(errs):
    """p_k ~ ln(e_{k+1}/e_k) / ln(e_k/e_{k-1}) for the error sequence."""
    out = []
    for k in range(1, len(errs) - 1):
        e0, e1, e2 = errs[k - 1], errs[k], errs[k + 1]
        if min(e0, e1, e2) > 0 and e1 != e0:
            out.append(math.log(e2 / e1) / math.log(e1 / e0))
    return out
