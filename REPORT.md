# Numerical Analysis of Therapeutic Dosing Windows
### Root-finding, nonlinear least squares and conditioning for brand-name versus generic theophylline

*MATH313 Numerical Analysis, group project (revised version). All numbers below are produced by `pk_project.py`. See `results.txt`.*

---

## 1. Motivation

A drug taken by mouth only helps while its concentration in the blood, C(t), stays inside the **therapeutic window**:
- above the **minimum effective concentration** C_min, where the drug starts to work;
- below the **toxic concentration** C_tox, where side effects become common.

When a brand-name drug's patent expires, other manufacturers sell **generic** versions. A generic contains the same active molecule at the same dose. However, it uses different inactive ingredients (binders, coatings, tablet hardness), and these change two numbers:
- **k_a**, how fast the drug is absorbed from the gut;
- **F**, the fraction of the dose that actually reaches the blood (the bioavailability).

Regulators approve a generic as **bioequivalent** if, in a crossover study on healthy volunteers, the 90% confidence intervals of the generic/brand ratios of
- **AUC** (total exposure), and
- **C_max** (peak concentration)

both lie in **80.00%–125.00%**. These criteria do not directly check *when* the drug starts working or *when* the next dose is due. For **narrow-therapeutic-index (NTI)** drugs, where C_min and C_tox are close together, those timing questions matter.

Two times describe a single dose:
- **t₁ (onset time):** C(t) first rises through C_min;
- **t₂ (redosing time):** C(t) falls back below C_min.

Neither time has a closed form. Computing them, and understanding how reliable the computation is, is a root-finding problem.

**Drug used.** Theophylline is an asthma/COPD drug and a textbook NTI drug.
- Commonly cited target range: 5–15 mg/L (older sources: 10–20 mg/L).
- Toxicity becomes frequent above about 20 mg/L.

We use C_min = 5 mg/L and C_tox = 20 mg/L.

**Data.** We use the classic `Theoph` dataset (Boeckmann, Sheiner & Beal, 1994):
- 12 adults, each given one oral dose of about 4 mg/kg (268–321 mg);
- 11 blood samples per person over 25 h.

## 2. History (short)
- **Bateman (1910)** solved the equations of a two-step radioactive decay chain.
- **Teorell (1937)** modelled the body as connected compartments.
- **Dost (1953)**, in *Der Blutspiegel*, coined the word "pharmacokinetics". He recognised that absorption (gut → blood) followed by elimination (blood → urine) is mathematically the same two-step chain, so the Bateman function describes oral dosing.
- The **U.S. Hatch–Waxman Act (1984)** created the modern generic-drug pathway, built on AUC and C_max comparisons.
- **Davit et al. (2009)** reviewed 2,070 FDA bioequivalence studies. The average generic/brand difference was 4.35% in C_max and 3.56% in AUC.

## 3. Model

**One-compartment oral model.** Let X_g(t) be the drug mass in the gut and X_b(t) the mass in the blood:

  dX_g/dt = −k_a X_g,  X_g(0) = F·D
  dX_b/dt = k_a X_g − k_e X_b,  X_b(0) = 0

Here C(t) = X_b/V, where V is the volume of distribution and k_e is the elimination rate. For k_a ≠ k_e the solution is the Bateman function:

  **C(t) = (D/(V/F)) · k_a/(k_a − k_e) · (e^(−k_e t) − e^(−k_a t))**

Only V/F, not V and F separately, can be identified from oral data.

**Closed-form peak and exposure:**
- T_max = ln(k_a/k_e)/(k_a − k_e)
- C_max = C(T_max)
- AUC = D/((V/F)·k_e)

**Equation to solve:** f(t) = C(t) − C_min = 0.

**Number of roots.** C(0) = 0. C is strictly increasing on (0, T_max), strictly decreasing on (T_max, ∞), and tends to 0 as t → ∞. Therefore:
- if C_max > C_min, there are exactly two roots, t₁ ∈ (0, T_max) and t₂ ∈ (T_max, ∞), by the intermediate value theorem plus monotonicity on each piece;
- if C_max = C_min, there is one double root at T_max;
- if C_max < C_min, there is no root (the dose never works).

Note: C is *not* globally concave. It has an inflection point at 2·T_max.

## 4. Numerical methods (Sauer, *Numerical Analysis*, 3rd ed.)

| Purpose | Method | Sauer | Theory |
|---|---|---|---|
| Estimate k_a, k_e, V/F from data | Linear LS (QR) on log terminal phase → starting guess | 4.1, 4.3 | — |
| | Gauss–Newton, Levenberg–Marquardt | 4.5 | local quadratic-like / robustified |
| Find t₁, t₂ | Bisection | 1.1 | e_k ≤ (b−a)/2^(k+1) |
| | Fixed-point iteration | 1.2 | linear, S = \|g′(t\*)\| |
| | Newton; modified Newton for double roots | 1.4 | p = 2 (Thm 1.11); p = 1, S = (m−1)/m (Thm 1.12); quadratic again with step ×m (Thm 1.13) |
| | Secant, Brent | 1.5 | p ≈ 1.618; bracketed superlinear |
| Accuracy and sensitivity | Forward/backward error, root sensitivity | 1.3 | Δt\* ≈ −ΔC(t\*)/C′(t\*) |
| Evaluating C safely | Loss of significance, `expm1` rewrite | 0.4 | — |

**Fixed-point maps.** Each root needs its own map:
- For t₂: g₂(t) = −(1/k_e)·ln(C_min/A + e^(−k_a t)), with |g₂′(t₂)| = (k_a/k_e)·e^(−(k_a−k_e)t₂).
- For t₁: g₁(t) = −(1/k_a)·ln(e^(−k_e t) − C_min/A), with |g₁′(t₁)| = (k_e/k_a)·e^((k_a−k_e)t₁).

## 5. Results

### A. Estimating the model from real data (nonlinear least squares), Fig. 1
- Starting guess from linear LS on ln C for t ≥ 7 h: k_e ≈ 0.087 h⁻¹, V/F ≈ 0.435 L/kg.
- Fitted pooled parameters ("typical patient", our **reference product**): **k_a = 1.491 h⁻¹, k_e = 0.0801 h⁻¹, V/F = 0.485 L/kg**, giving a half-life of 8.65 h.
- These are physiologically realistic (theophylline V ≈ 0.5 L/kg). They agree with `scipy.optimize.least_squares` to every printed digit.
- From a good start, Gauss–Newton converges in 9 iterations and LM in 8.
- From a poor start (k_a = 5, k_e = 0.5, V/F = 1), **Gauss–Newton blows up after one step (NaN)**, while **LM converges** in 13 iterations.
- **Non-uniqueness ("flip-flop").** (k_a, k_e, V/F) and (k_e, k_a, V/F·k_e/k_a) give *identical* curves. The LS problem therefore has two global minimisers with the same SSE (274.45). Data alone cannot tell absorption from elimination; physiology (k_a > k_e) chooses.
- **Conditioning of the fit:** cond(J) = 38.6 and cond(JᵀJ) = 1486 = cond(J)². This shows concretely why Sauer recommends QR over the normal equations.
- **Between-patient variability** (12 individual fits): t₁ ranges from 6 to 69 min and t₂ from 5.3 to 15.0 h.

### B. Computing t₁ and t₂ for the reference product, Fig. 2
For a 320 mg dose in a 70 kg patient:
- T_max = 2.073 h, C_max = 7.99 mg/L, AUC = 117.7 mg·h/L;
- **t₁\* = 0.52525 h (31.5 min)**, **t₂\* = 8.60781 h**, effective window 8.08 h.

Iterations needed to reach |e_k| < 10⁻¹²:

| Method | t₁: iterations (f-evals) | t₂: iterations (f-evals) | Observed order p |
|---|---|---|---|
| Bisection, brackets [0,T_max] / [T_max,48] | 37 (43) | 43 (48) | 1, S = 1/2 |
| Fixed point, g₁ / g₂ | 13 (14) | 3 (4) | 1 (S = 0.113 / 0.0001) |
| Secant | 8 (9) | 8 (9) | ≈ 1.6 |
| Brent | 8 (10) | 7 (11) | superlinear |
| Newton, t₀ = 0 / 12 h | 5 (12) | 4 (10) | → 2.000 |

- **Fixed-point detail.** For t₂ the map is extremely contractive (|g₂′| ≈ 10⁻⁴), so it is fastest. Using the *t₂-map for t₁* fails, because |g₂′(t₁)| = 8.87 > 1.
- **Check of Thm 1.11.** For t₂ from t₀ = 12 h, the ratio |e_k|/|e_{k−1}|² = 0.0439, 0.0394, 0.03998, 0.0401. Theory gives M = |f″/(2f′)| = 0.03999.

**Where Newton goes (Fig. 3).** We ran Newton from 3,001 starting points t₀ ∈ [0, 30] h:
- 42% converge to t₁;
- 57% converge to t₂;
- about 1% fail: starts near T_max, where f′ ≈ 0, produce huge steps. For example, t₀ = 1.05·T_max jumps to 34.9 h.
- Starts later than about 19.5 h converge to **t₁, the wrong root** for a "when to redose" question. Bracketing methods (bisection, Brent) cannot do this.

### C. Generic formulations: sensitivity and conditioning, Fig. 4

**Root sensitivity.** Differentiating C(t\*; p) = C_min gives dt\*/dp = −(∂C/∂p)/C′(t\*). We verified this analytically and with finite differences, which agree to 5 digits:

| | dt/dF | relative condition number (F) | dt/dk_a | relative condition number (k_a) |
|---|---|---|---|---|
| t₁ | −0.83 h | 1.58 | −0.366 h² | 1.04 |
| t₂ | +12.48 h | 1.45 | −0.475 h² | 0.08 |

- t₂ is very sensitive in absolute terms, because the curve crosses C_min slowly there (C′(t₂) = −0.40 versus C′(t₁) = +6.0).
- **Onset depends on absorption speed; redosing depends on bioavailability.**

**Products tested.** Each generic is the reference with F and k_a scaled.

| Product | F ratio | k_a | C_max (% ref) | AUC (% ref) | t₁ (min) | t₂ (h) | window (h) | 80–125%? |
|---|---|---|---|---|---|---|---|---|
| Reference | 1.00 | 1.491 | 7.99 (100) | 100 | 31.5 | 8.61 | 8.08 | — |
| Generic A (slower dissolution) | 0.95 | 0.894 | 7.07 (88.5) | 95 | 58.8 | 8.44 | 7.46 | yes |
| Generic B (lower edge) | 0.85 | 0.999 | 6.43 (80.5) | 85 | 64.1 | 6.91 | 5.84 | yes |
| Generic C (fast, high exposure) | 1.15 | 2.385 | 9.64 (120.7) | 115 | 15.8 | 10.09 | 9.83 | yes |
| Product X | 0.85 | 0.745 | 6.13 (76.7) | 85 | 88.9 | 7.21 | 5.72 | **no** |

**Map of the bioequivalent region.** Scanning all (F, k_a) whose C_max and AUC ratios lie in 80–125%:
- **onset time can shift from −29 to +170 min**;
- **redosing time can shift from −3.3 h to +6.1 h**.
- With the tighter 90–111.11% limits used for NTI drugs (e.g. by the EMA), the shifts are still −28…+64 min and −1.9…+2.9 h.
- **The criteria place no upper limit on k_a.** As k_a → ∞, C_max → D/(V/F), which is only 1.18× the reference value. So an arbitrarily fast-absorbing generic still passes.

*Caveat:* real bioequivalence is judged on confidence intervals from volunteer studies. Our scan uses point values for one typical patient, so it shows what the criteria *permit*, not what real generics *do*.

### D. Double root: when the peak only just touches C_min, Fig. 5
- At the critical bioavailability F_c = C_min/C_max = 0.626028700…, the two roots merge at T_max. There f = f′ = 0 and f″ = −k_a·k_e·C_min = −0.597 ≠ 0, so the multiplicity is m = 2.
- **Standard Newton** becomes linear, with ratio 0.627, 0.582, 0.549, 0.527, 0.514, 0.507, … → 1/2 (Thm 1.12). It stalls near 1.7·10⁻⁸.
- **Modified Newton** (step × 2) reaches 1.8·10⁻⁹ in 4 iterations (Thm 1.13).
- **Accuracy is limited to about √ε_mach.** Near a double root f(t) ≈ ½f″(t − T_max)², and f is computed with error ≈ ε·C_min. So any t with |t − T_max| ≲ √(2ε·C_min/|f″|) ≈ 6·10⁻⁸ looks like a root.
- **Extreme ill-conditioning.**
  - Lowering F by one part in a million (F = F_c(1 − 10⁻⁶)) makes the root **disappear**.
  - The window width behaves as t₂ − t₁ ∝ (C_max − C_min)^(1/2); the fitted log–log slope is 0.5000.
  - So the sensitivity of the window grows without bound as the margin → 0. Clinically: when a dose barely reaches the effective level, tiny formulation differences decide whether it works at all.

### E. Loss of significance when k_a → k_e (slow-release products), Fig. 6
The naive formula subtracts two almost equal exponentials. Its relative error at t = 4 h:

| k_a − k_e | 10⁻⁴ | 10⁻⁸ | 10⁻¹² | 10⁻¹⁴ |
|---|---|---|---|---|
| naive formula | 1.8·10⁻¹³ | 3.4·10⁻¹⁰ | 2.2·10⁻⁶ | 2.5·10⁻³ |
| `expm1` form | 2·10⁻¹⁶ | 2·10⁻¹⁶ | 1·10⁻¹⁷ | 1·10⁻¹⁷ |

The error grows like ε/(Δk·t), measured against a 60-digit `Decimal` reference. The stable rewrite is

  e^(−k_e t) − e^(−k_a t) = −e^(−k_e t)·expm1(−(k_a − k_e)t),

and its limit at Δk = 0 is the degenerate model C = (D/(V/F))·k·t·e^(−kt).

### F. Repeated dosing: choosing the dosing interval τ, Fig. 7
With a dose every τ hours, the concentration approaches a steady state with closed form

  C_ss(t) = (D/(V/F))·k_a/(k_a−k_e)·[e^(−k_e t)/(1−e^(−k_e τ)) − e^(−k_a t)/(1−e^(−k_a τ))],  0 ≤ t ≤ τ.

The steady-state peak time also has a closed form. Choosing τ means solving two more root-finding problems in τ:
- peak_ss(τ) = C_tox gives τ_min (dose more often than this → toxic peaks);
- trough_ss(τ) = C_min gives τ_max (dose less often → sub-therapeutic troughs).

| Product | feasible τ (h) | at τ = 8 h: peak / trough (mg/L) |
|---|---|---|
| Reference | 6.79 – 13.68 | 17.6 / 11.1 |
| Generic A | 6.12 – 13.58 | 16.1 / 11.0 |
| Generic B | 5.42 – 12.59 | 14.5 / 9.7 |
| Generic C | 8.50 – 14.69 | **20.9** / 12.5 |

A patient stable on the reference every 8 h who is switched to the (bioequivalent) Generic C would have steady-state peaks above 20 mg/L. Brent solves each τ-equation in 9–10 iterations and secant in 8–9.

## 6. Discussion
- **Method choice.** Newton is fastest near a simple root but must be started on the correct side of T_max. Brent gives near-Newton speed with a guarantee, so it is the right default for an automated dosing tool. Fixed-point iteration is excellent for t₂ but useless for t₁ unless the map is changed.
- **The numerical difficulty is in the problem, not the algorithm.**
  - t₂ is poorly conditioned in absolute terms because the curve is flat there.
  - The window is unboundedly ill-conditioned when C_max ≈ C_min.
  - The fit has two minimisers.
  - The formula cancels catastrophically when k_a ≈ k_e.
- **Clinical message.** AUC and C_max bioequivalence do not constrain onset time, and only loosely constrain redosing time. Root-finding on the full concentration curve exposes this.
- **Limitations.** One-compartment model; a single typical patient; point estimates instead of the statistical bioequivalence test; illustrative C_min and C_tox thresholds. This is not clinical advice.

## 7. References
1. Sauer, T. (2018). *Numerical analysis* (3rd ed.). Pearson. Sections 0.4, 1.1–1.5, 4.1, 4.3, 4.5.
2. Bateman, H. (1910). The solution of a system of differential equations occurring in the theory of radioactive transformations. *Proceedings of the Cambridge Philosophical Society, 15*, 423–427.
3. Dost, F. H. (1953). *Der Blutspiegel: Kinetik der Konzentrationsabläufe in der Kreislaufflüssigkeit*. Thieme.
4. Boeckmann, A. J., Sheiner, L. B., & Beal, S. L. (1994). *NONMEM users guide: Part V*. University of California, San Francisco. (Source of the `Theoph` data, R package `datasets`.)
5. Davit, B. M., et al. (2009). Comparing generic and innovator drugs: A review of 12 years of bioequivalence data from the United States Food and Drug Administration. *Annals of Pharmacotherapy, 43*(10), 1583–1597.
6. Chow, S.-C. (2014). Bioavailability and bioequivalence in drug development. *WIREs Computational Statistics, 6*(4), 304–312.
7. U.S. Food and Drug Administration. Generic drugs and bioequivalence (presentation). fda.gov.
8. European Medicines Agency (2010). *Guideline on the investigation of bioequivalence* (CPMP/EWP/QWP/1401/98 Rev. 1). (90.00–111.11% for NTI drugs.)
9. Brent, R. P. (1973). *Algorithms for minimization without derivatives*. Prentice-Hall.

*(Before submission, check every reference against the original source, and check the theorem numbers against your edition of Sauer.)*
