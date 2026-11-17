"""
MATH313 group project — Numerical analysis of therapeutic dosing windows.

Runs every experiment of the project and writes
  results.txt          all numbers quoted in the report / poster
  figures/*.png        all plots

Usage (from this folder):
  python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib
  .venv/bin/python pk_project.py

Data: data/theoph.csv = R dataset `Theoph` (Boeckmann, Sheiner & Beal 1994):
12 adults, single oral 320 mg dose of theophylline, 11 blood samples each.
Dose column is mg/kg, concentration mg/L, time hours.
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


def say(*args):
    s = " ".join(str(a) for a in args)
    print(s)
    OUT.write(s + "\n")


def header(title):
    say("\n" + "=" * 78 + "\n" + title + "\n" + "=" * 78)


# --------------------------------------------------------------------------
# Clinical constants (theophylline)
# --------------------------------------------------------------------------
C_MIN = 5.0     # mg/L, lower end of the 5-15 mg/L target range
C_TOX = 20.0    # mg/L, toxicity becomes common above ~20 mg/L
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


def residual(theta, t, c, D):
    return conc(t, D, *theta) - c


def gauss_newton(theta0, t, c, D, maxit=50, tol=1e-10):
    """Sauer Sec. 4.5. Each step solves the linearised LS problem by QR."""
    th = np.array(theta0, float)
    sse = [float(np.sum(residual(th, t, c, D) ** 2))]
    for _ in range(maxit):
        r = residual(th, t, c, D)
        J = jacobian(t, D, *th)
        Q, R = np.linalg.qr(J)
        step = np.linalg.solve(R, -Q.T @ r)
        th = th + step
        if not np.all(np.isfinite(th)) or np.any(th <= 0):
            sse.append(float("nan"))
            return th, sse, False
        sse.append(float(np.sum(residual(th, t, c, D) ** 2)))
        if np.linalg.norm(step) < tol * (1 + np.linalg.norm(th)):
            return th, sse, True
    return th, sse, False


def levenberg_marquardt(theta0, t, c, D, maxit=200, tol=1e-10, lam=1e-2):
    """Sauer Sec. 4.5: (J^T J + lam diag(J^T J)) step = -J^T r, adaptive lam."""
    th = np.array(theta0, float)
    r = residual(th, t, c, D)
    sse = [float(r @ r)]
    for _ in range(maxit):
        J = jacobian(t, D, *th)
        JTJ, g = J.T @ J, J.T @ r
        while True:
            step = np.linalg.solve(JTJ + lam * np.diag(np.diag(JTJ)), -g)
            trial = th + step
            if np.all(trial > 0) and np.all(np.isfinite(trial)):
                r_new = residual(trial, t, c, D)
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
ax[0].legend(fontsize=8)
ax[1].semilogy(sse_gn, "o-", label="Gauss-Newton (good start)")
ax[1].semilogy(sse_lm, "s-", label="Levenberg-Marquardt (good start)")
ax[1].semilogy([s if np.isfinite(s) else np.nan for s in sse_gn_bad], "x--", label="Gauss-Newton (poor start)")
ax[1].semilogy(sse_lm_bad, "d--", label="Levenberg-Marquardt (poor start)")
ax[1].set(xlabel="iteration", ylabel="sum of squared residuals", title="Parameter estimation convergence")
ax[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig1_data_and_fit.png"), dpi=200)
plt.close(fig)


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
    say(f"\n[{which}] start: bracket {tuple(round(b, 4) for b in br)}, x0={x0}, secant {xs}; Brent steps {kinds}")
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
        a.semilogy(range(len(e)), e, "o-", ms=3, label=name)
    a.axhline(TOL, color="k", lw=0.6, ls=":")
    a.set(xlabel="iteration k", ylabel="$|t_k - t^*|$ (h)", title=f"Convergence history, {ttl}", ylim=(1e-17, 1e2))
    a.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig2_convergence.png"), dpi=200)
plt.close(fig)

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

fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(tt, conc(tt, D, KA, KE, VF) - C_MIN, "k", lw=2, label="$f(t) = C(t) - C_{min}$")
ax.axhline(0, color="0.5", lw=0.8)
cols = {1: "C2", 2: "C0", 3: "C3"}
labels = {1: "Newton converges to $t_1$", 2: "Newton converges to $t_2$", 3: "Newton fails"}
for code in (1, 2, 3):
    m = outcome == code
    ax.scatter(t0s[m], np.full(m.sum(), -6.5), c=cols[code], s=6, marker="|", label=labels[code])
ax.set(xlim=(0, 25), xlabel="initial guess $t_0$ (h)", ylabel="mg/L", title="Where Newton's method goes, by starting point")
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig3_newton_basins.png"), dpi=200)
plt.close(fig)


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
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig4_bioequivalence_map.png"), dpi=200)
plt.close(fig)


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

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].semilogy(np.maximum(e_std[:40], 1e-17), "o-", label="Newton, m = 1 (linear, ratio -> 1/2)")
ax[0].semilogy(np.maximum(e_mod[:12], 1e-17), "s-", label="modified Newton, m = 2")
ax[0].axhline(math.sqrt(rf.EPS), color="k", ls=":", lw=0.8, label=r"$\sqrt{\epsilon_{mach}}$")
ax[0].set(xlabel="iteration k", ylabel="$|t_k - T_{max}|$", title="Double root: Newton vs modified Newton")
ax[0].legend(fontsize=8)
ax[1].loglog(margins, widths, "o-")
ax[1].set(xlabel="relative margin $(C_{max}-C_{min})/C_{min}$", ylabel="therapeutic window $t_2 - t_1$ (h)",
          title=f"Window collapses like (margin)$^{{1/2}}$ (fitted slope {slope:.3f})")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig5_double_root.png"), dpi=200)
plt.close(fig)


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
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig6_cancellation.png"), dpi=200)
plt.close(fig)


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
pk, tp = css_peak(tau_demo, D, KA, KE, VF)
say(f"Reference at tau = {tau_demo} h: steady-state peak {pk:.2f} mg/L at {tp:.2f} h after dose, "
    f"trough {css_trough(tau_demo, D, KA, KE, VF):.2f} mg/L")

fig, ax = plt.subplots(figsize=(10, 4.5))
tgrid = np.linspace(0, 72, 3000)
for name, fr, kr in PRODUCTS[:3]:
    ka, vf = KA * kr, VF / fr
    y = sum(np.where(tgrid >= n * tau_demo, conc(np.maximum(tgrid - n * tau_demo, 0), D, ka, KE, vf), 0)
            for n in range(int(72 / tau_demo) + 1))
    ax.plot(tgrid, y, label=name)
ax.axhline(C_MIN, color="C2", ls="--")
ax.axhline(C_TOX, color="C3", ls="--")
ax.set(xlabel="time (h)", ylabel="mg/L", title=f"Repeated dosing every {tau_demo:g} h: approach to steady state")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig7_multiple_dosing.png"), dpi=200)
plt.close(fig)

say("\nDone. Figures in", FIG)
OUT.close()
