"""
MATH313 group project — Numerical analysis of therapeutic dosing windows.

Runs every experiment of the project (Parts A-H) and writes
  results.txt               all numbers quoted in the report / poster
  figures/*.png, *.pdf      all plots (PNG 300 dpi for slides, PDF vector for the poster)

Usage (from this folder):
  python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
  .venv/bin/python pk_project.py

Data:
  data/theoph.csv       R dataset `Theoph` (Boeckmann, Sheiner & Beal 1994):
                        12 adults, single oral dose of theophylline, 11 samples each.
                        Dose mg/kg, concentration mg/L, time h.
  data/diacerein_vn.csv Mean (SD) rhein concentrations, ARTREIL (Davipharm, VN) vs
                        artrodar, 14 Vietnamese volunteers (Nguyen et al. 2017, Table 3).
                        Concentration ug/mL (= mg/L), time h.
"""
import math
import os
from decimal import Decimal, getcontext

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

import rootfinders as rf

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
OUT = open(os.path.join(HERE, "results.txt"), "w")

# One consistent, colour-blind-safe style for every figure (Okabe-Ito palette).
# Fonts are sized so that a 12-inch-wide figure printed ~35 cm wide on the
# poster gives ~18-20 pt text.
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]
plt.rcParams.update({
    "font.size": 15, "axes.titlesize": 16, "axes.labelsize": 15,
    "xtick.labelsize": 13, "ytick.labelsize": 13, "legend.fontsize": 12,
    "lines.linewidth": 2.0, "lines.markersize": 5,
    "axes.prop_cycle": matplotlib.cycler(color=OKABE_ITO),
    "axes.grid": True, "grid.alpha": 0.25,
    "axes.spines.top": False, "axes.spines.right": False,
    "savefig.bbox": "tight", "pdf.fonttype": 42,
})


def save(fig, name):
    """Save a figure as PNG (300 dpi) and as vector PDF for the poster."""
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=300)
    fig.savefig(os.path.join(FIG, name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def say(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    OUT.write(s + "\n")


def header(title):
    say("\n" + "=" * 78 + "\n" + title + "\n" + "=" * 78)


# --------------------------------------------------------------------------
# Clinical constants (theophylline)
# --------------------------------------------------------------------------
C_MIN = 5.0     # mg/L, bronchodilation begins (5-20 mg/L range; Hospira 2008 FDA label)
C_TOX = 20.0    # mg/L, adverse reactions increase above 20 mg/L (same label)
DOSE_MG = 320.0
WEIGHT = 70.0   # kg, reference patient
D_REF = DOSE_MG / WEIGHT  # mg/kg


# --------------------------------------------------------------------------
# One-compartment oral (Bateman) model
#   theta = (ka, ke, Vf) with Vf = V/F in L/kg, dose D in mg/kg
#   C(t) = D/Vf * ka/(ka-ke) * (exp(-ke t) - exp(-ka t))
# --------------------------------------------------------------------------
def conc_naive(t, D, ka, ke, Vf):
    return D / Vf * ka / (ka - ke) * (np.exp(-ke * t) - np.exp(-ka * t))


def conc(t, D, ka, ke, Vf):
    """Cancellation-free form: e^{-ke t}-e^{-ka t} = -e^{-ke t} expm1(-(ka-ke)t)."""
    dk = ka - ke
    if dk == 0:
        return D / Vf * ka * t * np.exp(-ke * t)
    return D / Vf * ka * np.exp(-ke * t) * (-np.expm1(-dk * t)) / dk


def dconc(t, D, ka, ke, Vf):
    return D / Vf * ka / (ka - ke) * (-ke * np.exp(-ke * t) + ka * np.exp(-ka * t))


def d2conc(t, D, ka, ke, Vf):
    return D / Vf * ka / (ka - ke) * (ke**2 * np.exp(-ke * t) - ka**2 * np.exp(-ka * t))


def tmax(ka, ke):
    return math.log(ka / ke) / (ka - ke)


def cmax(D, ka, ke, Vf):
    return conc(tmax(ka, ke), D, ka, ke, Vf)


def auc(D, ka, ke, Vf):
    return D / (Vf * ke)


def jacobian(t, D, ka, ke, Vf):
    """Columns dC/dka, dC/dke, dC/dVf (analytic)."""
    s = D / Vf
    E1, E2 = np.exp(-ke * t), np.exp(-ka * t)
    dk = ka - ke
    dka = s * (-ke / dk**2 * (E1 - E2) + ka / dk * t * E2)
    dke = s * (ka / dk**2 * (E1 - E2) - ka / dk * t * E1)
    dVf = -conc(t, D, ka, ke, Vf) / Vf
    return np.column_stack([dka, dke, dVf])


def _dpsi(x):
    """psi'(x) for psi(x) = (1 - e^{-x})/x, without cancellation.
    Direct formula (e^{-x}(1+x) - 1)/x^2 for |x| >= 0.5, Taylor series
    psi'(x) = sum_{n>=1} (-1)^n n x^{n-1}/(n+1)!  for |x| < 0.5."""
    x = np.asarray(x, float)
    out = np.empty_like(x)
    big = np.abs(x) >= 0.5
    xb = x[big]
    out[big] = (np.exp(-xb) * (1 + xb) - 1) / xb**2
    xs = x[~big]
    s, term = np.zeros_like(xs), np.ones_like(xs)   # term = x^{n-1}
    for n in range(1, 25):
        s += (-1) ** n * n * term / math.factorial(n + 1)
        term = term * xs
    out[~big] = s
    return out


def jacobian_stable(t, D, ka, ke, Vf):
    """Cancellation-free Jacobian, valid also at ka = ke.
    Write C = (D/Vf) ka e^{-ke t} phi,  phi = t psi(dk t),  dk = ka - ke.  Then
      dC/dka = (D/Vf) e^{-ke t} (phi + ka t^2 psi'(dk t))
      dC/dke = (D/Vf) ka e^{-ke t} (-t phi - t^2 psi'(dk t))
    The textbook form `jacobian` divides by (ka-ke)^2 and loses all accuracy
    as ka -> ke."""
    t = np.asarray(t, float)
    s, E1, dk = D / Vf, np.exp(-ke * t), ka - ke
    x = dk * t
    psi = np.where(np.abs(x) > 0, -np.expm1(-x) / np.where(x == 0, 1, x), 1.0)
    phi, dphi = t * psi, t**2 * _dpsi(x)
    dka = s * E1 * (phi + ka * dphi)
    dke = s * ka * E1 * (-t * phi - dphi)
    dVf = -conc(t, D, ka, ke, Vf) / Vf
    return np.column_stack([dka, dke, dVf])


# --------------------------------------------------------------------------
# Data
# --------------------------------------------------------------------------
raw = np.genfromtxt(os.path.join(HERE, "data", "theoph.csv"), delimiter=",", names=True)
SUBJ, DOSE, TIME, CONC = raw["Subject"].astype(int), raw["Dose"], raw["Time"], raw["conc"]


# ==========================================================================
# PART A — Nonlinear least squares: estimate (ka, ke, V/F) from real data
# ==========================================================================
def initial_guess(t, c, D):
    """Linear least squares (QR) on the log of the terminal phase (t >= 7 h):
    ln C = ln B - ke t  ->  ke, B.  Then V/F = D/B and ka = 1.5 /h (rough)."""
    idx = np.where((t >= 7.0) & (c > 0))[0]
    A = np.column_stack([np.ones(len(idx)), -t[idx]])
    Q, R = np.linalg.qr(A)
    lnB, ke = np.linalg.solve(R, Q.T @ np.log(c[idx]))
    return np.array([1.5, ke, D.mean() / math.exp(lnB)])


def residual(theta, t, c, D, model=None):
    return (model or conc)(t, D, *theta) - c


def gauss_newton(theta0, t, c, D, maxit=50, tol=1e-10, model=None, jac=None):
    """Sauer Sec. 4.5. Each step solves the linearised LS problem by QR.
    `model`/`jac` default to the Bateman model and its textbook Jacobian."""
    jac = jac or jacobian
    th = np.array(theta0, float)
    sse = [float(np.sum(residual(th, t, c, D, model) ** 2))]
    for _ in range(maxit):
        r = residual(th, t, c, D, model)
        J = jac(t, D, *th)
        Q, R = np.linalg.qr(J)
        try:
            step = np.linalg.solve(R, -Q.T @ r)
        except np.linalg.LinAlgError:          # R exactly singular
            sse.append(float("nan"))
            return th, sse, False
        th = th + step
        if not np.all(np.isfinite(th)) or np.any(th <= 0):
            sse.append(float("nan"))
            return th, sse, False
        sse.append(float(np.sum(residual(th, t, c, D, model) ** 2)))
        if np.linalg.norm(step) < tol * (1 + np.linalg.norm(th)):
            return th, sse, True
    return th, sse, False


def levenberg_marquardt(theta0, t, c, D, maxit=200, tol=1e-10, lam=1e-2, model=None, jac=None):
    """Sauer Sec. 4.5: (J^T J + lam diag(J^T J)) step = -J^T r, adaptive lam."""
    jac = jac or jacobian
    th = np.array(theta0, float)
    r = residual(th, t, c, D, model)
    sse = [float(r @ r)]
    for _ in range(maxit):
        J = jac(t, D, *th)
        JTJ, g = J.T @ J, J.T @ r
        while True:
            try:
                step = np.linalg.solve(JTJ + lam * np.diag(np.diag(JTJ)), -g)
            except np.linalg.LinAlgError:
                step = np.full_like(th, np.nan)
            trial = th + step
            if np.all(trial > 0) and np.all(np.isfinite(trial)):
                r_new = residual(trial, t, c, D, model)
                if r_new @ r_new < r @ r:
                    break
            lam *= 10
            if lam > 1e12:   # no descent step exists any more: at a stationary point
                return th, sse, bool(np.linalg.norm(g) < 1e-6 * (1 + r @ r))
        th, r, lam = trial, r_new, max(lam / 10, 1e-12)
        sse.append(float(r @ r))
        if np.linalg.norm(step) < tol * (1 + np.linalg.norm(th)):
            return th, sse, True
    return th, sse, False


header("PART A. Fitting the Bateman model to the Theoph data (nonlinear least squares)")
# Pooled fit = 'typical patient' parameters used as the REFERENCE product
th0 = initial_guess(TIME, CONC, DOSE)
th_gn, sse_gn, ok_gn = gauss_newton(th0, TIME, CONC, DOSE)
th_lm, sse_lm, ok_lm = levenberg_marquardt(th0, TIME, CONC, DOSE)
say(f"initial guess (log-linear LS on terminal phase): ka={th0[0]:.3f} ke={th0[1]:.4f} V/F={th0[2]:.4f}")
say(f"Gauss-Newton : converged={ok_gn} its={len(sse_gn)-1} ka={th_gn[0]:.4f} ke={th_gn[1]:.5f} V/F={th_gn[2]:.4f} SSE={sse_gn[-1]:.4f}")
say(f"Levenberg-M. : converged={ok_lm} its={len(sse_lm)-1} ka={th_lm[0]:.4f} ke={th_lm[1]:.5f} V/F={th_lm[2]:.4f} SSE={sse_lm[-1]:.4f}")
ref_scipy = None
try:
    from scipy.optimize import least_squares
    ref_scipy = least_squares(residual, th0, args=(TIME, CONC, DOSE), jac=lambda th, t, c, D: jacobian(t, D, *th),
                              xtol=1e-14, ftol=1e-14, gtol=1e-14).x
    say(f"scipy check  : ka={ref_scipy[0]:.4f} ke={ref_scipy[1]:.5f} V/F={ref_scipy[2]:.4f}")
except Exception as exc:  # pragma: no cover
    say("scipy check failed:", exc)

KA, KE, VF = th_lm
J = jacobian(TIME, DOSE, KA, KE, VF)
say(f"cond(J) at the solution = {np.linalg.cond(J):.3e}; cond(J^T J) = {np.linalg.cond(J.T @ J):.3e}")

# Gauss-Newton from a poor start vs LM from the same start
bad = np.array([5.0, 0.5, 1.0])
th_gn_bad, sse_gn_bad, ok_gn_bad = gauss_newton(bad, TIME, CONC, DOSE)
th_lm_bad, sse_lm_bad, ok_lm_bad = levenberg_marquardt(bad, TIME, CONC, DOSE)
say(f"poor start {bad}: GN converged={ok_gn_bad} (SSE path {['%.3g' % s for s in sse_gn_bad[:6]]}...)")
say(f"                 LM converged={ok_lm_bad} its={len(sse_lm_bad)-1} -> ka={th_lm_bad[0]:.4f} ke={th_lm_bad[1]:.5f}")

# Flip-flop: (ka, ke, Vf) and (ke, ka, Vf*ke/ka) give the SAME curve
flip = np.array([KE, KA, VF * KE / KA])
th_flip, sse_flip, ok_flip = levenberg_marquardt(flip * np.array([1.05, 0.95, 1.0]), TIME, CONC, DOSE)
say(f"flip-flop solution: ka={th_flip[0]:.5f} ke={th_flip[1]:.4f} V/F={th_flip[2]:.5f} SSE={sse_flip[-1]:.4f} "
    f"(same SSE -> LS problem has two global minimisers; physiology picks ka > ke)")

# Per-subject fits (between-patient variability)
say("\nPer-subject fits (LM):  subj  ka(1/h)  ke(1/h)  V/F(L/kg)  Tmax(h)  Cmax  t1(h)  t2(h)")
subj_rows = []
for s in np.unique(SUBJ):
    m = SUBJ == s
    t, c, D = TIME[m], CONC[m], DOSE[m]
    th, _, ok = levenberg_marquardt(initial_guess(t, c, D), t, c, D)
    ka, ke, vf = th
    if ka < ke:  # report the physiological branch
        ka, ke, vf = ke, ka, vf * ke / ka
    Dm = D[0]
    f = lambda tt: conc(tt, Dm, ka, ke, vf) - C_MIN
    T = tmax(ka, ke)
    t1 = rf.reference_root(f, 0.0, T) if cmax(Dm, ka, ke, vf) > C_MIN else float("nan")
    t2 = rf.reference_root(f, T, 200.0) if cmax(Dm, ka, ke, vf) > C_MIN else float("nan")
    subj_rows.append((s, ka, ke, vf, T, cmax(Dm, ka, ke, vf), t1, t2))
    say(f"  {s:4d}  {ka:7.3f}  {ke:7.4f}  {vf:8.4f}  {T:6.3f}  {cmax(Dm, ka, ke, vf):5.2f}  {t1:5.3f}  {t2:6.2f}")
arr = np.array(subj_rows)
say(f"  range t1 = {np.nanmin(arr[:,6])*60:.1f}-{np.nanmax(arr[:,6])*60:.1f} min, "
    f"t2 = {np.nanmin(arr[:,7]):.1f}-{np.nanmax(arr[:,7]):.1f} h  (between-patient variability)")

# Figure: data + pooled fit
tt = np.linspace(0, 25, 500)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for s in np.unique(SUBJ):
    m = SUBJ == s
    ax[0].plot(TIME[m], CONC[m], "o-", color="0.75", ms=3, lw=0.8)
ax[0].plot(tt, conc(tt, D_REF, KA, KE, VF), "C0", lw=2.5, label="pooled LS fit, 320 mg / 70 kg")
ax[0].axhline(C_MIN, color="C2", ls="--", label=f"$C_{{min}}$ = {C_MIN:g} mg/L")
ax[0].axhline(C_TOX, color="C3", ls="--", label=f"$C_{{tox}}$ = {C_TOX:g} mg/L")
ax[0].set(xlabel="time after dose (h)", ylabel="plasma concentration (mg/L)",
          title="Theophylline, 12 patients (grey) and fitted model", ylim=(0, 22))
ax[0].legend()
ax[1].semilogy(sse_gn, "o-", label="Gauss-Newton (good start)")
ax[1].semilogy(sse_lm, "s-", label="Levenberg-Marquardt (good start)")
ax[1].semilogy([s if np.isfinite(s) else np.nan for s in sse_gn_bad], "x--", label="Gauss-Newton (poor start)")
ax[1].semilogy(sse_lm_bad, "d--", label="Levenberg-Marquardt (poor start)")
ax[1].set(xlabel="iteration", ylabel="sum of squared residuals", title="Parameter estimation convergence")
ax[1].legend()
save(fig, "fig1_data_and_fit")


# ==========================================================================
# PART B — Onset time t1 and redosing time t2 by five root-finding methods
# ==========================================================================
header("PART B. Root-finding comparison for the reference product")
D = D_REF
A_coef = D / VF * KA / (KA - KE)
T_REF, CMAX_REF, AUC_REF = tmax(KA, KE), cmax(D, KA, KE, VF), auc(D, KA, KE, VF)
f = lambda t: conc(t, D, KA, KE, VF) - C_MIN
df = lambda t: dconc(t, D, KA, KE, VF)
T1 = rf.reference_root(f, 0.0, T_REF)
T2 = rf.reference_root(f, T_REF, 200.0)
say(f"Reference patient: D = {D:.4f} mg/kg, ka={KA:.4f}, ke={KE:.5f}, V/F={VF:.4f}")
say(f"Tmax={T_REF:.4f} h  Cmax={CMAX_REF:.4f} mg/L  AUC={AUC_REF:.2f} mg*h/L  half-life={math.log(2)/KE:.2f} h")
say(f"t1* = {T1:.15f} h ({T1*60:.2f} min),  t2* = {T2:.15f} h,  window = {T2-T1:.4f} h")
say(f"f'(t1*)={df(T1):.5f}  f'(t2*)={df(T2):.5f}  f''(t2*)={d2conc(T2, D, KA, KE, VF):.5f}")

g1 = lambda t: -math.log(math.exp(-KE * t) - C_MIN / A_coef) / KA   # contraction near t1
g2 = lambda t: -math.log(C_MIN / A_coef + math.exp(-KA * t)) / KE   # contraction near t2
dg1 = lambda t: (KE / KA) * math.exp((KA - KE) * t) * 1.0
dg2 = lambda t: (KA / KE) * math.exp(-(KA - KE) * t)
say(f"|g1'(t1*)| = {dg1(T1):.5f}  |g2'(t2*)| = {dg2(T2):.6f}   (both < 1 -> FPI converges)")
say(f"|g2'(t1*)| = {dg2(T1):.3f} > 1 -> using the t2-map for t1 diverges")

TOL = 1e-12


def run_all(which):
    if which == "t1":
        root, br, x0, xs, g = T1, (0.0, T_REF), 0.0, (0.0, 0.1), g1
    else:
        root, br, x0, xs, g = T2, (T_REF, 48.0), 12.0, (12.0, 16.0), g2
    res = {}
    r, h, n = rf.bisection(f, *br, tol=TOL); res["Bisection"] = (h, n)
    r, h, n = rf.fixed_point(g, x0 if which == "t2" else 0.0, tol=TOL); res["Fixed-point"] = (h, n)
    r, h, n = rf.secant(f, *xs, tol=TOL); res["Secant"] = (h, n)
    r, h, n, kinds = rf.brent(f, *br, tol=TOL); res["Brent"] = (h, n)
    r, h, n = rf.newton(f, df, x0, tol=TOL); res["Newton"] = (h, n)
    r, h, n, skinds = rf.newton_safe(f, df, *br, x0=x0, tol=TOL); res["Safe Newton"] = (h, n)
    say(f"\n[{which}] start: bracket {tuple(round(b, 4) for b in br)}, x0={x0}, secant {xs}; Brent steps {kinds}; "
        f"safeguarded-Newton steps {skinds}")
    say(f"  {'method':12s} {'iters to |e|<1e-12':>18s} {'f-evals':>8s} {'final |e|':>11s}  observed order p (last values)")
    for name, (h, n) in res.items():
        e = rf.errors(h, root)
        k = rf.iters_to_tol(h, root, TOL)
        p = rf.observed_order([x for x in e if x > 1e-14])
        say(f"  {name:12s} {str(k):>18s} {n:8d} {e[-1]:11.3e}  {['%.3f' % x for x in p[-3:]]}")
    return res, root


res_t1, _ = run_all("t1")
res_t2, _ = run_all("t2")

# Newton trajectory table for t2 (Sauer Thm 1.11 check)
M_theory = abs(d2conc(T2, D, KA, KE, VF) / (2 * df(T2)))
say(f"\nNewton trajectory for t2 from t0 = 12 h; theory M = |f''/(2f')| = {M_theory:.6f}")
h = res_t2["Newton"][0]
e = rf.errors(h, T2)
for k, x in enumerate(h):
    ratio = f"{e[k]/e[k-1]**2:.6f}" if k > 0 and e[k] > 1e-14 else "-"
    say(f"  k={k:2d}  t_k={x:.12f}  |f|={abs(f(x)):.3e}  |e_k|={e[k]:.3e}  |e_k|/|e_k-1|^2={ratio}")

# Figure: convergence histories
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for a, (res, root, ttl) in zip(ax, [(res_t1, T1, "onset time $t_1$"), (res_t2, T2, "redosing time $t_2$")]):
    for name, (h, n) in res.items():
        e = np.maximum(rf.errors(h, root), 1e-17)
        style = dict(ls="--", marker="s", ms=7, mfc="none", zorder=3) if name == "Safe Newton" else dict(marker="o", ms=4)
        a.semilogy(range(len(e)), e, label=name, **style)
    a.axhline(TOL, color="k", lw=0.6, ls=":")
    a.set(xlabel="iteration k", ylabel="$|t_k - t^*|$ (h)", title=f"Convergence history, {ttl}", ylim=(1e-17, 1e2))
    a.legend()
save(fig, "fig2_convergence")

# Newton 'basins' on the real line: which root does each start converge to?
t0s = np.linspace(0.0, 30.0, 3001)
outcome = []
for t0 in t0s:
    with np.errstate(all="ignore"):
        try:
            r, h, n = rf.newton(f, df, float(t0), tol=1e-12, maxit=100)
        except OverflowError:
            outcome.append(3); continue
    if not math.isfinite(r):
        outcome.append(3)
    elif abs(r - T1) < 1e-8:
        outcome.append(1)
    elif abs(r - T2) < 1e-8:
        outcome.append(2)
    else:
        outcome.append(3)
outcome = np.array(outcome)
for code, name in [(1, "t1"), (2, "t2"), (3, "fails (overflow / negative time / no convergence)")]:
    say(f"Newton from t0 in [0,30] h: {100*np.mean(outcome == code):5.1f}% -> {name}")
# interval of starts that reach t2
ok2 = t0s[outcome == 2]
say(f"  starts converging to t2 lie in [{ok2.min():.3f}, {ok2.max():.3f}] h (not necessarily contiguous)")
x = 1.05 * T_REF
with np.errstate(all="ignore"):
    x1 = x - f(x) / df(x)
say(f"  example: t0 = 1.05*Tmax = {x:.3f} h -> t1 = {x1:.2f} h (first step overshoots)")

# --- Our analysis: provable convergence regions for Newton ------------------
# C'' = 0  <=>  ka^2 e^{-ka t} = ke^2 e^{-ke t}  <=>  t = 2 ln(ka/ke)/(ka-ke) = 2 Tmax.
# So f is concave on (0, 2Tmax) and convex on (2Tmax, inf).  Fourier's condition
# f(t0) f''(t0) > 0 then gives monotone convergence of Newton
#   to t1 from every t0 in [0, t1]   (f < 0, f'' < 0, f increasing), and
#   to t2 from every t0 in [2Tmax, t2] (f > 0, f'' > 0, f decreasing).
# From t0 > t2 the first step lands left of t2.  If it lands in [2Tmax, t2]
# the iteration then converges to t2; if it lands left of Tmax it can never
# reach t2.  The basin boundary therefore lies between the solutions of
# N(t0) = 2Tmax and N(t0) = Tmax, where N(t) = t - f(t)/f'(t).
header("PART B2. Newton: provable convergence regions and a safeguarded variant (our analysis)")
T_INFL = 2 * T_REF
say(f"inflection point 2*Tmax = {T_INFL:.6f} h;  C''(2*Tmax) = {d2conc(T_INFL, D, KA, KE, VF):.2e} (should be 0)")


def newton_monotone_to(t0s_, root):
    ok = 0
    for t0 in t0s_:
        _, h, _ = rf.newton(f, df, float(t0), tol=1e-14, maxit=100)
        ok += bool(np.all(np.diff(h) >= -1e-13) and abs(h[-1] - root) < 1e-10)
    return ok


n_chk = 201
say(f"Newton from t0 in [0, t1]       : {newton_monotone_to(np.linspace(0, T1, n_chk), T1)}/{n_chk} starts "
    f"increase monotonically to t1")
say(f"Newton from t0 in [2Tmax, t2]   : {newton_monotone_to(np.linspace(T_INFL, T2, n_chk), T2)}/{n_chk} starts "
    f"increase monotonically to t2")
N_map = lambda t: t - f(t) / df(t)
tA, _, _, _ = rf.brent(lambda t: N_map(t) - T_INFL, T2 + 1e-6, 60.0, tol=1e-12)
tB, _, _, _ = rf.brent(lambda t: N_map(t) - T_REF, T2 + 1e-6, 60.0, tol=1e-12)
beyond = t0s[(t0s > T2) & (outcome != 2)]
say(f"starts t0 > t2: N(t0) = 2Tmax at t0 = {tA:.4f} h, N(t0) = Tmax at t0 = {tB:.4f} h")
say(f"  -> every t0 in (t2, {tA:.3f}] converges to t2; no t0 >= {tB:.3f} does.")
say(f"  observed boundary in the 3001-point scan: first failing start = {beyond.min():.3f} h "
    f"(inside [{tA:.3f}, {tB:.3f}])")

# Safeguarded Newton with brackets known in closed form:
#   [0, Tmax] for t1;  [Tmax, t_up] for t2, t_up = ln(A/Cmin)/ke, because
#   C(t) <= A e^{-ke t} gives f(t_up) < 0.
T_UP = math.log(A_coef / C_MIN) / KE
say(f"closed-form bracket for t2: [Tmax, ln(A/Cmin)/ke] = [{T_REF:.4f}, {T_UP:.6f}] h, f(t_up) = {f(T_UP):.2e} < 0")
say(f"  (t_up - t2 = {T_UP - T2:.2e} h: once e^(-ka t) is negligible, ln(A/Cmin)/ke is itself an excellent "
    f"approximation of t2)")
safe_out, safe_its = [], []
for t0 in t0s:
    br = (0.0, T_REF) if t0 < T_REF else (T_REF, T_UP)
    tgt = T1 if t0 < T_REF else T2
    r, h, n, _ = rf.newton_safe(f, df, *br, x0=float(t0), tol=1e-12)
    safe_out.append(abs(r - tgt) < 1e-10)
    safe_its.append(len(h) - 1)
say(f"safeguarded Newton from the same 3001 starts (bracket chosen by t0 < Tmax or not): "
    f"{100*np.mean(safe_out):.1f}% converge to the intended root, "
    f"iterations median {int(np.median(safe_its))}, max {max(safe_its)}")

fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(tt, conc(tt, D, KA, KE, VF) - C_MIN, "k", lw=2, label="$f(t) = C(t) - C_{min}$")
ax.axhline(0, color="0.5", lw=0.8)
cols = {1: "C2", 2: "C0", 3: "C3"}
labels = {1: "Newton converges to $t_1$", 2: "Newton converges to $t_2$", 3: "Newton fails"}
for code in (1, 2, 3):
    m = outcome == code
    ax.scatter(t0s[m], np.full(m.sum(), -6.5), c=cols[code], s=40, marker="|", label=labels[code])
for xv in (T_INFL, tA, tB):
    ax.axvline(xv, color="0.4", ls=":", lw=1.2)
ax.axvspan(tA, tB, color="0.85", zorder=0)
ax.text(T_INFL, -4.6, " $2T_{max}$", color="0.3")
ax.text(0.5 * (tA + tB), -4.6, "proven\nboundary", color="0.3", ha="center", fontsize=11)
ax.set(xlim=(0, 25), xlabel="initial guess $t_0$ (h)", ylabel="mg/L", title="Where Newton's method goes, by starting point")
ax.legend(loc="upper right")
save(fig, "fig3_newton_basins")


# ==========================================================================
# PART C — Generic formulations: sensitivity / conditioning of t1, t2
# ==========================================================================
header("PART C. Generic formulations within the bioequivalence window")


def roots_for(F_ratio, ka_ratio, thr=C_MIN):
    ka = KA * ka_ratio
    vf = VF / F_ratio          # V/F scales like 1/F
    T = tmax(ka, KE)
    if cmax(D, ka, KE, vf) <= thr:
        return float("nan"), float("nan")
    g = lambda t: conc(t, D, ka, KE, vf) - thr
    return brentq(g, 0.0, T, xtol=1e-14), brentq(g, T, 200.0, xtol=1e-14)


# Analytic sensitivity  dt*/dp = -(dC/dp)/(dC/dt)  vs finite differences
say("Root sensitivity: dt*/dp = -(dC/dp)/C'(t*)  [analytic vs central difference]")
Jt = {}
for name, root in [("t1", T1), ("t2", T2)]:
    Jr = jacobian(np.array([root]), D, KA, KE, VF)[0]
    slope = df(root)
    sF = -C_MIN / slope       # C is proportional to F, so dC/dF = C/F = Cmin at the root (F = 1)
    sk = -Jr[0] / slope       # dC/dka from the analytic Jacobian
    h_ = 1e-6
    fdF = (roots_for(1 + h_, 1)[0 if name == "t1" else 1] - roots_for(1 - h_, 1)[0 if name == "t1" else 1]) / (2 * h_)
    fdk = (roots_for(1, 1 + h_)[0 if name == "t1" else 1] - roots_for(1, 1 - h_)[0 if name == "t1" else 1]) / (2 * h_ * KA)
    kF = abs(sF * 1.0 / root)
    kk = abs(sk * KA / root)
    say(f"  {name}: dt/dF  = {sF:+.5f} h (FD {fdF:+.5f})   rel. condition number |F/t * dt/dF|  = {kF:.3f}")
    say(f"  {name}: dt/dka = {sk:+.5f} h^2 (FD {fdk:+.5f}) rel. condition number |ka/t * dt/dka| = {kk:.3f}")

# Grid over (F ratio, ka ratio); bioequivalence = point estimates of Cmax and AUC ratios in [0.80, 1.25]
Fr = np.linspace(0.70, 1.30, 121)
Kr = np.logspace(-1, 1, 241)
dT1 = np.full((len(Kr), len(Fr)), np.nan)
dT2 = np.full_like(dT1, np.nan)
cmr = np.zeros_like(dT1)
for i, kr in enumerate(Kr):
    for j, fr in enumerate(Fr):
        cmr[i, j] = cmax(D, KA * kr, KE, VF / fr) / CMAX_REF
        a, b = roots_for(fr, kr)
        dT1[i, j] = (a - T1) * 60
        dT2[i, j] = (b - T2) * 60
aucr = np.tile(Fr, (len(Kr), 1))
BE = (cmr >= 0.8) & (cmr <= 1.25) & (aucr >= 0.8) & (aucr <= 1.25)
NTI = (cmr >= 0.9) & (cmr <= 1.1111) & (aucr >= 0.9) & (aucr <= 1.1111)
say(f"\nAmong all (F, ka) whose Cmax and AUC ratios lie in [80%,125%]:")
say(f"  onset shift   t1 - t1_ref : {np.nanmin(dT1[BE]):+.1f} to {np.nanmax(dT1[BE]):+.1f} min")
say(f"  redosing shift t2 - t2_ref: {np.nanmin(dT2[BE]):+.1f} to {np.nanmax(dT2[BE]):+.1f} min")
say(f"  ka ratio range allowed    : {Kr[BE.any(axis=1)].min():.2f} to {Kr[BE.any(axis=1)].max():.2f} (grid edge 10)")
for frc in (0.8, 1.0):
    cm_inf = (D / (VF / frc)) / CMAX_REF   # ka -> infinity: instantaneous absorption, Cmax -> D/Vf
    say(f"  F ratio {frc:.2f}: Cmax ratio as ka -> infinity tends to {cm_inf:.3f} (< 1.25: no upper limit on ka)")
say(f"With the tighter NTI limits [90%,111.11%]:")
say(f"  onset shift : {np.nanmin(dT1[NTI]):+.1f} to {np.nanmax(dT1[NTI]):+.1f} min;  redosing shift: "
    f"{np.nanmin(dT2[NTI]):+.1f} to {np.nanmax(dT2[NTI]):+.1f} min")

# --- Our analysis: exact extremes over the BE region by 1-D root-finding ------
# Prop. 1  Cmax is strictly increasing in ka, from 0 (ka -> 0) to D/(V/F) (ka -> inf):
#          Cmax = (D/(V/F)) exp(-g(r)), r = ka/ke, g(r) = ln r/(r-1) strictly decreasing.
# Prop. 2  dt1/dF < 0 and dt2/dF > 0   (C is proportional to F; C' > 0 at t1, < 0 at t2).
# Prop. 3  dt1/dka < 0 for ka > ke:  dC/dka = (D/(V/F)) e^{-ke t} psi(t) with
#          psi(t) = int_0^t (1 - ka u) e^{-(ka-ke)u} du, psi' > 0 on (0,1/ka), < 0 after,
#          and psi(Tmax) = ke/(ka-ke) (Tmax - 1/ka) > 0 because ka*Tmax = r ln r/(r-1) > 1.
#          Hence dC/dka > 0 on (0, Tmax] and dt1/dka = -(dC/dka)/C'(t1) < 0.
# (t2 is decreasing in ka on the whole BE region: checked numerically below, no proof yet.)
# Consequence: in the (F, ka) plane the BE region is
#     lo <= F <= hi,   ka_low(F) <= ka <= ka_high(F),   ka_low(F) = h^{-1}(lo/F),
# where h = Cmax ratio at F = 1.  The largest t1 and t2 lie on the lower curve
# ka = ka_low(F); the smallest are reached as ka -> inf (allowed when F*h(inf) <= hi):
#     inf t1 = 0  (instant onset),   inf t2 = ln(lo D/((V/F) Cmin))/ke  (closed form).
# So a 2-D grid scan becomes a few 1-D root-finding / maximisation problems.
say("\nExact extremes over the BE region (our reduction to 1-D problems):")
h_ratio = lambda kr: cmax(D, KA * kr, KE, VF) / CMAX_REF
H_INF = (D / VF) / CMAX_REF
krs_chk = np.logspace(-3, 4, 400)
say(f"  Prop. 1 check: Cmax ratio strictly increasing on ka ratio in [1e-3, 1e4]: "
    f"{bool(np.all(np.diff([h_ratio(k) for k in krs_chk]) > 0))};  limit h(inf) = D/(V/F)/Cmax_ref = {H_INF:.4f}")


def kr_for_cmax_ratio(target):
    """Solve h(kr) = target for the ka ratio (root-finding in log kr, our Brent)."""
    r, _, _, _ = rf.brent(lambda u: h_ratio(math.exp(u)) - target, math.log(1e-4), math.log(1e4), tol=1e-13)
    return math.exp(r)


EXACT = {}
for lab, lo, hi in [("80-125%", 0.80, 1.25), ("90-111.11%", 0.90, 1 / 0.90)]:
    on_low = lambda F, i: roots_for(F, kr_for_cmax_ratio(lo / F))[i]
    F1, t1_sup = rf.golden_max(lambda F: on_low(F, 0), lo, hi, tol=1e-9)
    F2, t2_sup = rf.golden_max(lambda F: on_low(F, 1), lo, hi, tol=1e-9)
    for Fe in (lo, hi):          # golden section on [lo, hi] may sit at an end point
        if on_low(Fe, 0) > t1_sup: F1, t1_sup = Fe, on_low(Fe, 0)
        if on_low(Fe, 1) > t2_sup: F2, t2_sup = Fe, on_low(Fe, 1)
    t2_inf = math.log(lo * D / (VF * C_MIN)) / KE
    # numerical check of the (unproved) monotonicity of t2 in ka inside the region
    viol = 0
    for F in np.linspace(lo, hi, 41):
        k0 = kr_for_cmax_ratio(lo / F)
        ks = np.logspace(math.log10(k0), 3, 150)          # the whole ray kappa >= kappa_low(F)
        viol += int(np.any(np.diff([roots_for(F, k)[1] for k in ks]) > 1e-12))
    EXACT[lab] = ((-T1 * 60, (t1_sup - T1) * 60), ((t2_inf - T2) * 60, (t2_sup - T2) * 60))
    say(f"  [{lab}] onset shift   in ({-T1*60:+.1f}, {(t1_sup-T1)*60:+.1f}] min   "
        f"(max at F = {F1:.4f}, ka ratio = {kr_for_cmax_ratio(lo/F1):.4f}; the lower end = instant onset, ka -> inf)")
    say(f"  [{lab}] redosing shift in ({(t2_inf-T2)*60:+.1f}, {(t2_sup-T2)*60:+.1f}] min   "
        f"(max at F = {F2:.4f}; the lower end at F = {lo:.2f}, ka -> inf, closed form)")
    say(f"  [{lab}] F-slices where t2 is not decreasing in ka on [ka_low(F), 1000*ka_ref]: {viol}/41")
say("  (compare the grid scan above, which stops at ka ratio 10 and so misses the ka -> inf limits)")

# Three illustrative generics
say("\nIllustrative products (hypothetical generics built from the reference):")
say(f"  {'product':34s} {'F':>5s} {'ka':>6s} {'Tmax':>6s} {'Cmax':>6s} {'Cmax%':>6s} {'AUC%':>5s} {'t1(min)':>8s} {'t2(h)':>7s} {'window(h)':>9s}  BE?")
PRODUCTS = [("Reference (fitted typical patient)", 1.00, 1.00),
            ("Generic A: slower dissolution", 0.95, 0.60),
            ("Generic B: at the lower BE edge", 0.85, 0.67),
            ("Generic C: fast, high exposure", 1.15, 1.60),
            ("Product X: fails BE (Cmax < 80%)", 0.85, 0.50)]
for name, fr, kr in PRODUCTS:
    ka, vf = KA * kr, VF / fr
    a, b = roots_for(fr, kr)
    cm = cmax(D, ka, KE, vf)
    be = (0.8 <= cm / CMAX_REF <= 1.25) and (0.8 <= fr <= 1.25)
    say(f"  {name:34s} {fr:5.2f} {ka:6.3f} {tmax(ka, KE):6.3f} {cm:6.2f} {100*cm/CMAX_REF:6.1f} {100*fr:5.0f} "
        f"{a*60:8.2f} {b:7.3f} {b-a:9.3f}  {'yes' if be else 'NO'}")

fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
for a, Z, ttl in [(ax[0], dT1, "onset shift $t_1 - t_1^{ref}$ (min)"), (ax[1], dT2, "redosing shift $t_2 - t_2^{ref}$ (min)")]:
    lim = np.nanmax(np.abs(Z[BE]))
    im = a.pcolormesh(Fr, Kr, Z, cmap="RdBu_r", vmin=-lim, vmax=lim, shading="auto")
    a.contour(Fr, Kr, BE.astype(float), levels=[0.5], colors="k", linewidths=2)
    a.contour(Fr, Kr, NTI.astype(float), levels=[0.5], colors="k", linewidths=1, linestyles="--")
    for name, fr, kr in PRODUCTS:
        a.plot(fr, kr, "k*", ms=9)
    fig.colorbar(im, ax=a)
    a.set(xlabel="F ratio (generic / reference) = AUC ratio", ylabel="$k_a$ ratio (generic / reference)", title=ttl, yscale="log")
fig.suptitle("Solid: 80-125% bioequivalence region; dashed: 90-111% (NTI) region; stars: example products")
save(fig, "fig4_bioequivalence_map")


# ==========================================================================
# PART D — Double root: threshold equal to the peak (multiplicity m = 2)
# ==========================================================================
header("PART D. Degenerate case Cmax = Cmin (double root, Sauer Thm 1.12-1.13)")
F_crit = C_MIN / CMAX_REF
vf_c = VF / F_crit
fc = lambda t: conc(t, D, KA, KE, vf_c) - C_MIN
dfc = lambda t: dconc(t, D, KA, KE, vf_c)
say(f"Critical bioavailability F_c = Cmin/Cmax = {F_crit:.12f}; root t* = Tmax = {T_REF:.12f} h")
say(f"f''(Tmax) = {d2conc(T_REF, D, KA, KE, vf_c):.6f}  (closed form -ka*ke*Cmin = {-KA*KE*C_MIN:.6f})")
x0 = 0.5 * T_REF
_, h_std, _ = rf.newton(fc, dfc, x0, tol=0, maxit=60)
_, h_mod, _ = rf.newton(fc, dfc, x0, tol=0, maxit=12, m=2)
e_std, e_mod = rf.errors(h_std, T_REF), rf.errors(h_mod, T_REF)
say(f"start t0 = {x0:.4f} h")
say("  k   standard Newton |e_k|   ratio   | modified Newton (m=2) |e_k|")
for k in range(12):
    r_ = f"{e_std[k]/e_std[k-1]:.4f}" if k > 0 else "  -   "
    em = f"{e_mod[k]:.6e}" if k < len(e_mod) else "(stopped: f = 0 or f' = 0 in floating point)"
    say(f"  {k:2d}  {e_std[k]:.6e}   {r_}  | {em}")
k8 = next((k for k, e in enumerate(e_std) if e < 1e-8), None)
say(f"  standard Newton needs {k8} iterations to reach |e| < 1e-8" if k8 else
    f"  standard Newton never reaches |e| < 1e-8 (stalls at {min(e_std):.2e}, ratio -> 1/2 meanwhile)")
say(f"  best |e| reached: standard {min(e_std):.2e}, modified {min(e_mod):.2e};"
    f"  sqrt(eps*Cmin/(|f''|/2)) = {math.sqrt(rf.EPS*C_MIN/(KA*KE*C_MIN/2)):.2e}")
say(f"F slightly below F_c (F = F_c*(1-1e-6)): Cmax-Cmin = {cmax(D, KA, KE, vf_c/(1-1e-6))-C_MIN:.3e} -> no root at all")

# window width vs margin  (t2 - t1 ~ sqrt(Cmax - Cmin))
margins = np.logspace(-8, 0, 33)
widths = []
for mg in margins:
    vfm = VF / (F_crit * (1 + mg))
    gg = lambda t: conc(t, D, KA, KE, vfm) - C_MIN
    widths.append(brentq(gg, T_REF, 200, xtol=1e-15) - brentq(gg, 0, T_REF, xtol=1e-15))
slope = np.polyfit(np.log(margins[:20]), np.log(widths[:20]), 1)[0]
say(f"window width t2-t1 vs relative margin (Cmax-Cmin)/Cmin: log-log slope = {slope:.4f} (theory 0.5)")
say("  -> d(width)/d(margin) ~ margin^(-1/2) -> condition number unbounded as margin -> 0")
# Our asymptotic formula: C''(Tmax) = -ka ke Cmax, so with Cmax = Cmin (1 + mu)
#   t2 - t1 ~ 2 sqrt(2 (Cmax - Cmin) / (ka ke Cmax)) = 2 sqrt(2 mu / ((1 + mu) ka ke)).
for mg in (1e-8, 1e-4, 1e-2):
    i = int(np.argmin(abs(margins - mg)))
    pred = 2 * math.sqrt(2 * margins[i] / ((1 + margins[i]) * KA * KE))
    say(f"  margin {margins[i]:.0e}: window {widths[i]:.6e} h, asymptotic 2*sqrt(2 mu/((1+mu) ka ke)) = {pred:.6e} h, "
        f"ratio {widths[i]/pred:.8f}")

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].semilogy(np.maximum(e_std[:40], 1e-17), "o-", label="Newton, m = 1 (linear, ratio -> 1/2)")
ax[0].semilogy(np.maximum(e_mod[:12], 1e-17), "s-", label="modified Newton, m = 2")
ax[0].axhline(math.sqrt(rf.EPS), color="k", ls=":", lw=0.8, label=r"$\sqrt{\epsilon_{mach}}$")
ax[0].set(xlabel="iteration k", ylabel="$|t_k - T_{max}|$", title="Double root: Newton vs modified Newton")
ax[0].legend()
ax[1].loglog(margins, widths, "o-")
ax[1].set(xlabel="relative margin $(C_{max}-C_{min})/C_{min}$", ylabel="therapeutic window $t_2 - t_1$ (h)",
          title=f"Window collapses like (margin)$^{{1/2}}$ (fitted slope {slope:.3f})")
save(fig, "fig5_double_root")


# ==========================================================================
# PART E — Loss of significance when ka -> ke (sustained-release limit)
# ==========================================================================
header("PART E. Subtractive cancellation as ka -> ke")
getcontext().prec = 60


def conc_exact(t, D, ka, ke, Vf):
    """60-digit reference with Decimal arithmetic."""
    t, D, ka, ke, Vf = (Decimal(float(x)) for x in (t, D, ka, ke, Vf))
    dk = ka - ke
    return float(D / Vf * ka / dk * ((-ke * t).exp() - (-ka * t).exp()))


t_eval = 4.0
dks = np.logspace(-15, -1, 57)
err_naive, err_stable = [], []
for dk in dks:
    ka = KE + dk
    ex = conc_exact(t_eval, D, ka, KE, VF)
    err_naive.append(abs(conc_naive(t_eval, D, ka, KE, VF) - ex) / ex)
    err_stable.append(max(abs(conc(t_eval, D, ka, KE, VF) - ex) / ex, 1e-17))
for target in (1e-4, 1e-8, 1e-12, 1e-14):
    i = int(np.argmin(abs(dks - target)))
    say(f"  ka-ke = {dks[i]:.0e}: relative error naive = {err_naive[i]:.2e}, expm1 form = {err_stable[i]:.2e}")
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.loglog(dks, np.maximum(err_naive, 1e-17), "o-", label="naive Bateman formula")
ax.loglog(dks, err_stable, "s-", label="expm1 (cancellation-free) formula")
ax.loglog(dks, rf.EPS / (dks * t_eval), "k:", label=r"$\epsilon_{mach}/(\Delta k\, t)$")
ax.set(xlabel="$k_a - k_e$ (1/h)", ylabel="relative error of C(4 h)", title="Loss of significance near $k_a = k_e$")
ax.legend()
save(fig, "fig6_cancellation")


# ==========================================================================
# PART F — Repeated dosing: designing the dosing interval tau
# ==========================================================================
header("PART F. Steady state under repeated dosing: feasible dosing interval")


def css(t, tau, D, ka, ke, Vf):
    """Steady-state concentration, 0 <= t <= tau (superposition of infinitely many doses)."""
    return D / Vf * ka / (ka - ke) * (np.exp(-ke * t) / (-np.expm1(-ke * tau)) - np.exp(-ka * t) / (-np.expm1(-ka * tau)))


def css_trough(tau, D, ka, ke, Vf):
    return css(tau, tau, D, ka, ke, Vf)   # minimum is at the dosing time


def css_peak(tau, D, ka, ke, Vf):
    tp = math.log(ka * (-math.expm1(-ke * tau)) / (ke * (-math.expm1(-ka * tau)))) / (ka - ke)
    return css(tp, tau, D, ka, ke, Vf), tp


say("Maintenance dose 320 mg / 70 kg; find tau_min (peak = Ctox) and tau_max (trough = Cmin)")
for name, fr, kr in PRODUCTS:
    ka, vf = KA * kr, VF / fr
    hp = lambda tau: css_peak(tau, D, ka, KE, vf)[0] - C_TOX
    ht = lambda tau: css_trough(tau, D, ka, KE, vf) - C_MIN
    try:
        tau_min, hist_min, nf1, _ = rf.brent(hp, 0.5, 48.0, tol=1e-10)
    except ValueError:
        tau_min = float("nan")
    tau_max, hist_max, nf2, _ = rf.brent(ht, 0.5, 48.0, tol=1e-10)
    # secant on the same problem for comparison
    _, hs, nfs = rf.secant(ht, 6.0, 8.0, tol=1e-10)
    say(f"  {name:34s} tau in [{tau_min:6.3f}, {tau_max:6.3f}] h  "
        f"(Brent: {len(hist_max)-1} its, secant: {len(hs)-2} its)")
tau_demo = 8.0
say(f"At tau = {tau_demo:g} h (the reference schedule), steady state:")
for name, fr, kr in PRODUCTS:
    ka, vf = KA * kr, VF / fr
    pk, tp = css_peak(tau_demo, D, ka, KE, vf)
    tr = css_trough(tau_demo, D, ka, KE, vf)
    flag = "  > Ctox!" if pk > C_TOX else ("  < Cmin!" if tr < C_MIN else "")
    say(f"  {name:34s} peak {pk:5.2f} mg/L at {tp:.2f} h after dose, trough {tr:5.2f} mg/L{flag}")

fig, ax = plt.subplots(figsize=(10, 4.5))
tgrid = np.linspace(0, 72, 3000)
for (name, fr, kr), col in zip([PRODUCTS[0], PRODUCTS[1], PRODUCTS[3]], ["C0", "C1", "C4"]):
    ka, vf = KA * kr, VF / fr
    y = sum(np.where(tgrid >= n * tau_demo, conc(np.maximum(tgrid - n * tau_demo, 0), D, ka, KE, vf), 0)
            for n in range(int(72 / tau_demo) + 1))
    ax.plot(tgrid, y, color=col, label=name)
ax.axhline(C_MIN, color="C2", ls="--", label=f"$C_{{min}}$ = {C_MIN:g} mg/L")
ax.axhline(C_TOX, color="C3", ls="--", label=f"$C_{{tox}}$ = {C_TOX:g} mg/L")
ax.set_ylim(0, 23)
ax.set(xlabel="time (h)", ylabel="mg/L", title=f"Repeated dosing every {tau_demo:g} h: approach to steady state")
ax.legend(loc="lower right", ncol=2, fontsize=11)
save(fig, "fig7_multiple_dosing")

# ==========================================================================
# PART G — Vietnamese data: diacerein (rhein), ARTREIL (VN) vs artrodar
# ==========================================================================
# Our analysis.  In the parameters (B, ka, ke) with B = D ka/(V/F) the model
#     C = B (e^{-ke t} - e^{-ka t})/(ka - ke)
# is SYMMETRIC under ka <-> ke.  So the LS objective is symmetric, and its
# minimisers come either as a mirror pair (the flip-flop pair of Part A) or lie
# on the line ka = ke.  For the Vietnamese mean curves the pair MERGES on that line:
#   * the best one-compartment fit is the degenerate curve C = B t e^{-kt};
#   * along delta = (ka-ke)/2 the SSE grows like c delta^2 (a double minimum,
#     the LS analogue of the double root of Part D), so delta is only determined
#     to ~ sqrt(tolerance);
#   * at ka = ke the Jacobian is exactly rank-deficient:
#         J_ka - J_ke + (V/F)/ka J_{V/F} = 0,
#     so Gauss-Newton breaks down and the textbook Jacobian (divides by
#     (ka-ke)^2) is useless; LM with the cancellation-free Jacobian works.
header("PART G. Vietnamese data: diacerein 50 mg, ARTREIL (VN generic) vs artrodar (reference)")
rawG = np.genfromtxt(os.path.join(HERE, "data", "diacerein_vn.csv"), delimiter=",", names=True)
TG = rawG["time_h"]
DG = 50.0                       # mg; V/F below is an apparent volume for rhein (L)
DGv = np.full(len(TG), DG)
PUBLISHED = {"ARTREIL (VN)": dict(col="test", Cmax=5.36, Tmax=3.11, ke=0.1303),
             "artrodar (ref)": dict(col="ref", Cmax=5.47, Tmax=2.57, ke=0.1212)}


def tmax_stable(ka, ke):
    dk = ka - ke
    return 1.0 / ke if dk == 0 else math.log1p(dk / ke) / dk


def jac_fd(model, h=1e-7):
    """Central-difference Jacobian of model(t, D, *theta) (for small extra models)."""
    def J(t, D, *th):
        th = np.array(th, float)
        cols = []
        for i in range(len(th)):
            e = np.zeros_like(th); e[i] = h * max(1.0, abs(th[i]))
            cols.append((model(t, D, *(th + e)) - model(t, D, *(th - e))) / (2 * e[i]))
        return np.column_stack(cols)
    return J


def conc_lag(t, D, ka, ke, Vf, tlag):
    return conc(np.maximum(t - tlag, 0.0), D, ka, ke, Vf)


def degenerate(t, D, B, k):
    return B * t * np.exp(-k * t)


fitsG = {}
for name, pub in PUBLISHED.items():
    c = rawG[pub["col"] + "_mean"]
    th0 = initial_guess(TG, c, DGv)
    th_bad, sse_bad, ok_bad = levenberg_marquardt(th0, TG, c, DGv, jac=jacobian)
    th_g, sse_g, ok_g = levenberg_marquardt(th0, TG, c, DGv, jac=jacobian_stable)
    th_gn, sse_gn_, ok_gn_ = gauss_newton(th0, TG, c, DGv, jac=jacobian_stable)
    ka, ke, vf = th_g
    if ka < ke:
        ka, ke, vf = ke, ka, vf * ke / ka
    sse0 = sse_g[-1]
    Jg = jacobian_stable(TG, DG, ka, ke, vf)
    dep = np.linalg.norm(Jg[:, 0] - Jg[:, 1] + vf / ka * Jg[:, 2]) / np.linalg.norm(Jg[:, 2])
    # degenerate 2-parameter model and the symmetric SSE profile in delta
    thd, ssed, okd = levenberg_marquardt([DG * ka / vf, 0.5 * (ka + ke)], TG, c, DGv,
                                         model=degenerate, jac=jac_fd(degenerate))
    prof_d = np.logspace(-4, math.log10(0.3), 25)
    prof = []
    for dl in prof_d:
        mdl = lambda t, D, B, m, dl=dl: conc(t, D, m + dl, m - dl, D * (m + dl) / B)
        thp, ssep, _ = levenberg_marquardt([thd[0], max(thd[1], dl * 1.01)], TG, c, DGv, model=mdl, jac=jac_fd(mdl))
        prof.append(ssep[-1] - ssed[-1])
    curv = prof[int(np.argmin(abs(prof_d - 1e-2)))] / prof_d[int(np.argmin(abs(prof_d - 1e-2)))] ** 2
    # terminal-phase ke (linear LS by QR on ln C, t >= 6 h)
    m6 = TG >= 6
    A6 = np.column_stack([np.ones(m6.sum()), -TG[m6]])
    Q6, R6 = np.linalg.qr(A6)
    ke_term = np.linalg.solve(R6, Q6.T @ np.log(c[m6]))[1]
    # lag-time model
    # (the lag model is symmetric in ka <-> ke too, so try several starts, keep the best)
    lag_runs = [levenberg_marquardt(s0, TG, c, DGv, model=conc_lag, jac=jac_fd(conc_lag))
                for s0 in ([ka * 1.5, ke * 0.7, vf, 0.5], [1.0, ke_term, vf, 0.5],
                           [0.6, ke_term, vf, 0.7], [2.0, ke_term, vf, 0.7])]
    thl, ssel, okl = min(lag_runs, key=lambda run: run[1][-1])
    if thl[0] < thl[1]:
        thl = np.array([thl[1], thl[0], thl[2] * thl[1] / thl[0], thl[3]])
    # naive formula at the fitted parameters
    tt_ = np.linspace(0.1, 24, 500)
    with np.errstate(all="ignore"):
        rel_naive = np.nanmax(np.abs(conc_naive(tt_, DG, ka, ke, vf) - conc(tt_, DG, ka, ke, vf)) /
                              conc(tt_, DG, ka, ke, vf))
    fitsG[name] = dict(c=c, sd=rawG[pub["col"] + "_sd"], th=(ka, ke, vf), thl=thl, thd=thd,
                       prof=np.array(prof), sse0=sse0)
    say(f"\n{name}:")
    say(f"  LM, textbook Jacobian (divides by (ka-ke)^2): converged={ok_bad}, ka={th_bad[0]:.4f} ke={th_bad[1]:.4f}, "
        f"SSE={sse_bad[-1]:.4f}")
    say(f"  LM, cancellation-free Jacobian             : converged={ok_g}, its={len(sse_g)-1}, "
        f"ka={ka:.6f} ke={ke:.6f} |ka-ke|={abs(ka-ke):.2e} V/F={vf:.2f} L, SSE={sse0:.4f}, "
        f"RMSE={math.sqrt(sse0/len(TG)):.3f} ug/mL")
    say(f"  Gauss-Newton, same Jacobian                : converged={ok_gn_}, its={len(sse_gn_)-1}, "
        f"last SSE={sse_gn_[-1]:.4f}")
    say(f"  degenerate model B t e^(-kt)               : B={thd[0]:.4f} k={thd[1]:.6f} SSE={ssed[-1]:.4f} "
        f"(same SSE -> the optimum lies on ka = ke)")
    r_d = degenerate(TG, DG, *thd) - c
    crit = thd[0] / 3 * np.sum(r_d * TG**3 * np.exp(-thd[1] * TG))
    say(f"  merging criterion c = (B/3) sum r_i t_i^3 e^(-m t_i) at the diagonal fit = {crit:.2f} > 0 "
        f"-> the diagonal is a local minimum (pair merged)")
    say(f"  SSE(delta) - SSE(0) ~ c delta^2 with c = {curv:.2f};  "
        f"at delta = 1e-4, 1e-2, 0.1: {prof[0]:.2e}, {prof[int(np.argmin(abs(prof_d-1e-2)))]:.2e}, "
        f"{prof[int(np.argmin(abs(prof_d-0.1)))]:.2e}")
    say(f"  rank deficiency at the fit: |J_ka - J_ke + (V/F)/ka J_V/F| / |J_V/F| = {dep:.1e};  "
        f"cond(J) = {np.linalg.cond(Jg):.2e}")
    say(f"  ke: fitted {ke:.4f} vs terminal phase (QR on ln C, t >= 6 h) {ke_term:.4f} "
        f"vs published {pub['ke']:.4f} -> one-compartment model misspecified")
    say(f"  with absorption lag: ka={thl[0]:.4f} ke={thl[1]:.4f} t_lag={thl[3]:.3f} h, "
        f"RMSE={math.sqrt(ssel[-1]/len(TG)):.3f} ug/mL (converged={okl})")
    say(f"  peak of the MEAN curve {c.max():.2f} ug/mL vs published mean of individual Cmax {pub['Cmax']:.2f} "
        f"({100*(1-c.max()/pub['Cmax']):.0f}% lower: averaging flattens the peak); "
        f"model Tmax = {tmax_stable(ka, ke):.2f} h vs published mean Tmax {pub['Tmax']:.2f} h")
    say(f"  naive Bateman formula at the fitted parameters: max relative error {rel_naive:.1e}")

# Same criterion on the Theoph data (Part A): fit the diagonal model C = D b t e^{-mt}
diag_th = lambda t, D, b, m: D * b * t * np.exp(-m * t)
thdt, ssedt, _ = levenberg_marquardt([1.0, 0.3], TIME, CONC, DOSE, model=diag_th, jac=jac_fd(diag_th))
r_t = diag_th(TIME, DOSE, *thdt) - CONC
crit_t = np.sum(DOSE * thdt[0] / 3 * r_t * TIME**3 * np.exp(-thdt[1] * TIME))
say(f"\nTheoph (Part A) with the same criterion: best fit on ka = ke has SSE {ssedt[-1]:.2f} (> {sse_lm[-1]:.2f}), "
    f"c = {crit_t:.1f} < 0 -> the diagonal is a saddle, so the minimisers form the mirror (flip-flop) pair")

fig, ax = plt.subplots(1, 2, figsize=(13, 5))
tt_ = np.linspace(0, 24, 600)
for (name, fg), col in zip(fitsG.items(), ["C3", "C0"]):
    ka, ke, vf = fg["th"]
    ax[0].errorbar(TG, fg["c"], yerr=fg["sd"] / math.sqrt(14), fmt="o", color=col, capsize=3, label=f"{name}, mean ± SE")
    ax[0].plot(tt_, conc(tt_, DG, ka, ke, vf), "-", color=col, label=f"Bateman fit ($k_a = k_e$ = {ka:.3f})")
    ax[0].plot(tt_, conc_lag(tt_, DG, *fg["thl"]), ":", color=col, label="with absorption lag")
    ax[1].loglog(prof_d, np.maximum(fg["prof"], 1e-16), "o-", color=col, label=name)
ax[1].loglog(prof_d, 15 * prof_d**2, "k:", label=r"slope 2 ($\propto \delta^2$)")
ax[0].set(xlabel="time after dose (h)", ylabel="rhein (µg/mL)", title="Vietnamese BE data and one-compartment fits")
ax[0].legend(fontsize=10)
ax[1].set(xlabel=r"$\delta = (k_a - k_e)/2$", ylabel=r"SSE$(\delta)$ − SSE(0)",
          title="Flip-flop pair merges: double minimum")
ax[1].legend()
save(fig, "fig8_vietnam_diacerein")


# ==========================================================================
# PART H — 'Calibrated' generic: real T/R ratios applied to the reference
# ==========================================================================
# Instead of choosing (F, ka) by hand, take the published geometric-mean
# ratios of the Vietnamese study (AUC0-t 101.28 %, Cmax 98.00 %) and solve
#   F = AUC ratio,   h(ka) = Cmax ratio / F   (root-finding, Prop. 1 => unique)
# then predict Tmax, t1, t2 for a theophylline generic with the same ratios.
header("PART H. Generic calibrated to the published Vietnamese T/R ratios")
F_H, CM_H = 1.0128, 0.9800
kr_H = kr_for_cmax_ratio(CM_H / F_H)
t1H, t2H = roots_for(F_H, kr_H)
tmax_ratio_pred = tmax(KA * kr_H, KE) / T_REF
say(f"F = {F_H:.4f}, solve Cmax ratio = {CM_H:.4f}: ka ratio = {kr_H:.4f} (ka = {KA*kr_H:.4f} /h)")
say(f"theophylline generic with these ratios: Tmax ratio {tmax_ratio_pred:.3f}, "
    f"onset t1 = {t1H*60:.1f} min ({(t1H-T1)*60:+.1f} min vs reference), "
    f"redosing t2 = {t2H:.3f} h ({(t2H-T2)*60:+.1f} min vs reference)")
# The Tmax ratio implied by (AUC, Cmax) ratios depends on r0 = ka0/ke of the
# reference.  Using diacerein's OWN reference fits (Part G), what Tmax ratio do
# the published AUC/Cmax ratios imply?  (Not a validation: a consistency check.)
def g_fn(r):
    return 1.0 if abs(r - 1) < 1e-12 else math.log(r) / (r - 1)


def implied_tmax_ratio(ka0, ke0):
    r0, target = ka0 / ke0, CM_H / F_H
    u, _, _, _ = rf.brent(lambda u: math.exp(g_fn(r0) - g_fn(math.exp(u) * r0)) - target, -20.0, 20.0, tol=1e-13)
    k = math.exp(u)
    return k, tmax_stable(k * ka0, ke0) / tmax_stable(ka0, ke0)


ref_fit = fitsG["artrodar (ref)"]
for lab, (ka0, ke0) in [("artrodar, Bateman fit (ka = ke)", ref_fit["th"][:2]),
                        ("artrodar, lag-model fit", ref_fit["thl"][:2])]:
    kH, trH = implied_tmax_ratio(ka0, ke0)
    say(f"diacerein reference = {lab}: ka ratio {kH:.4f}, implied Tmax ratio {trH:.3f}")
say(f"published mean Tmax ratio 3.11/2.57 = {3.11/2.57:.3f}: the AUC and Cmax ratios explain only a few percent of "
    f"the observed ~21% Tmax difference -> BE metrics carry little information about timing "
    f"(caveats: misspecified model, mean of individual Tmax on a 0.5 h sampling grid)")

say("\nDone. Figures in figures/ (PNG + PDF)")
OUT.close()
