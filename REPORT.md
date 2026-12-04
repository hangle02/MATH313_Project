# Numerical Analysis of Therapeutic Dosing Windows
### Root-finding, nonlinear least squares and conditioning for brand-name versus generic drugs, with a Vietnamese case study

*MATH313 Numerical Analysis, group project. All numbers below are produced by `pk_project.py` (see `results.txt`). Statements and proofs of our mathematical results are in `report/proofs_body.tex`; "Thm/Prop n" below refers to that file. The LaTeX version `report/report.tex` is the one to submit.*

---

## Main conclusion

**Two products that are "bioequivalent" (AUC and C_max ratios within 80–125%) can still differ a great deal in *when* the drug starts working and *when* the next dose is due.** The reason is that the rule has no statistical test on the absorption rate. The ASEAN guideline used in Vietnam states that *"a statistical evaluation of t_max is not required"* (ASEAN, 2015, p. 20); it asks only for "no apparent difference in median t_max" when rapid release is claimed to be clinically relevant. Computing these two times is a root-finding problem. Its hardest numerical cases are exactly where the clinical risk is largest.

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

both lie in **80.00%–125.00%** (Chow, 2014; European Medicines Agency, 2010). These criteria do not directly check *when* the drug starts working or *when* the next dose is due.

Two times describe a single dose:
- **t₁ (onset time):** C(t) first rises through C_min;
- **t₂ (redosing time):** C(t) falls back below C_min.

Neither time has a closed form. Computing them, and understanding how reliable the computation is, is a root-finding problem.

**Why this matters in Vietnam.**
- About 80% of drugs used in public health facilities are generics (Tùng Dương, 2025).
- In public tenders, drugs compete in technical groups (Group 3 = proven bioequivalent; Bộ Y tế, 2025), so the product a hospital supplies can change from one tender to the next. In 2019, for example, children with thalassemia at the HCMC Blood Transfusion and Hematology Hospital were moved from Exjade (originator) to Duritex (a domestic generic), which caused alarm among families (Vân Sơn, 2019).
- Circular 07/2022/TT-BYT requires BE studies to follow the ASEAN guideline (Bộ Y tế, 2022), which sets 80.00–125.00% and, for narrow-therapeutic-index (NTI) drugs, tightens the AUC limits to 90.00–111.11% (ASEAN, 2015). The Pharmacy Law defines bioavailability as the *rate and extent* of absorption (Quốc hội, 2016, Art. 2(38)). In our model these are **k_a** and **F**, but only the extent (AUC) and the peak (C_max) are tested.
- At Military Hospital 103, switching kidney-transplant patients' tacrolimus (an NTI drug) from the originator to a generic, mostly at the same dose, lowered median trough levels from 6.4 to 5.4 ng/mL (p = 0.0012; Nguyễn, 2023).

**Drugs and data.**
- **Theophylline** (core). An asthma/COPD drug and a textbook NTI drug. Bronchodilation occurs over 5–20 mg/L; clinically important improvement usually needs more than 10 mg/L; above 20 mg/L adverse reactions become more frequent and severe (Hospira, 2008). We use C_min = 5 mg/L (where bronchodilation begins, a permissive choice) and C_tox = 20 mg/L.
  - Data: the classic `Theoph` dataset (Boeckmann et al., 1994; R Core Team, 2024): 12 adults, one oral dose of 3.1–5.9 mg/kg, and 11 samples each (including t = 0) over about 25 h.
- **Diacerein, Vietnam** (case study). Mean (± SD) plasma concentrations of its active metabolite rhein, for **ARTREIL** (Davipharm, Vietnam) and the reference **artrodar** (TRB Pharma, Argentina). The data come from a crossover BE study in 14 healthy Vietnamese volunteers (Nguyen et al., 2017, Table 3).
  - Diacerein has no onset threshold in hours. We use it for model fitting and to test the claims about T_max, not to compute t₁ and t₂.

## 2. History (short)
- **Bateman (1910)** solved the equations of a two-step radioactive decay chain.
- **Teorell (1937a, 1937b)** modelled the body as connected compartments.
- **Dost (1953)**, in *Der Blutspiegel*, is generally credited with introducing the term "pharmacokinetics". He recognised that absorption (gut → blood) followed by elimination (blood → urine) is mathematically the same two-step chain, so the Bateman function describes oral dosing.
- The **U.S. Hatch–Waxman Act** (Drug Price Competition and Patent Term Restoration Act, 1984) created the modern generic-drug pathway, built on AUC and C_max comparisons.
- **Davit et al. (2009)** reviewed 2,070 single-dose FDA bioequivalence studies of oral generics approved in 1996–2007. The average generic/brand difference was 4.35% in C_max and 3.56% in AUC.

## 3. Model

**One-compartment oral model.** Let X_g(t) be the drug mass in the gut and X_b(t) the mass in the blood:

  dX_g/dt = −k_a X_g,  X_g(0) = F·D
  dX_b/dt = k_a X_g − k_e X_b,  X_b(0) = 0

Here C(t) = X_b/V, where V is the volume of distribution and k_e is the elimination rate. For k_a ≠ k_e the solution is the Bateman function:

  **C(t) = (D/(V/F)) · k_a/(k_a − k_e) · (e^(−k_e t) − e^(−k_a t))**

Only V/F, not V and F separately, can be identified from oral data.

**Shape (Lemma 1).**
- T_max = ln(k_a/k_e)/(k_a − k_e).
- C_max = (D/(V/F))·e^(−k_e T_max).
- C″(T_max) = −k_a k_e C_max.
- AUC = D/((V/F)·k_e).
- C is concave on (0, 2T_max) and convex on (2T_max, ∞): **the inflection point is exactly 2·T_max.**

**Equation to solve:** f(t) = C(t) − C_min = 0.

**Number of roots (Thm 2).** C(0) = 0. C is strictly increasing on (0, T_max), strictly decreasing on (T_max, ∞), and tends to 0 as t → ∞. Therefore:
- if C_max > C_min, there are exactly two simple roots, t₁ ∈ (0, T_max) and t₂ ∈ (T_max, ∞);
- if C_max = C_min, there is one double root at T_max;
- if C_max < C_min, there is no root.

**A hidden symmetry (Prop 14).** With B = D·k_a/(V/F), m = (k_a + k_e)/2 and δ = (k_a − k_e)/2,

  C(t) = B·e^(−mt)·sinh(δt)/δ,

which is **even in δ**. The swap δ ↔ −δ is the flip-flop map (k_a, k_e) ↔ (k_e, k_a). At δ = 0 the model becomes C = B·t·e^(−mt).

## 4. Numerical methods (Sauer, 2018; Brent, 1973)

| Purpose | Method | Sauer | Theory |
|---|---|---|---|
| Estimate k_a, k_e, V/F from data | Linear LS (QR) on log terminal phase → starting guess | 4.1, 4.3 | — |
| | Gauss–Newton, Levenberg–Marquardt | 4.5 | local quadratic-like / robustified |
| Find t₁, t₂ | Bisection | 1.1 | e_k ≤ (b−a)/2^(k+1) |
| | Fixed-point iteration | 1.2 | linear, S = \|g′(t\*)\| |
| | Newton; modified Newton for double roots | 1.4 | p = 2 (Thm 1.11); p = 1, S = (m−1)/m (Thm 1.12); quadratic again with step ×m (Thm 1.13) |
| | Secant, Brent | 1.5 | p ≈ 1.618; bracketed superlinear |
| | **Safeguarded Newton (ours)** | 1.4 + 1.1 | always converges, eventually quadratic (Thm 6) |
| Extremes over the BE region | Brent in ln k_a + golden-section search | 1.5, 13.1 | reduction to 1-D (Thm 12) |
| Accuracy and sensitivity | Forward/backward error, root sensitivity | 1.3 | Δt\* ≈ −ΔC(t\*)/C′(t\*) |
| Evaluating C and its Jacobian safely | Loss of significance, `expm1` and series rewrite | 0.4 | — |

All methods are implemented by us. SciPy is used only to cross-check.

**Fixed-point maps.** Each root needs its own map:
- For t₂: g₂(t) = −(1/k_e)·ln(C_min/A + e^(−k_a t)), with |g₂′(t₂)| = (k_a/k_e)·e^(−(k_a−k_e)t₂).
- For t₁: g₁(t) = −(1/k_a)·ln(e^(−k_e t) − C_min/A), with |g₁′(t₁)| = (k_e/k_a)·e^((k_a−k_e)t₁).

**Our own contributions** (beyond applying textbook methods):
1. Exact regions where Newton converges, and where it converges to the *wrong* root (Thms 3–4).
2. A safeguarded Newton with closed-form brackets that provably always converges (Prop 5, Thm 6).
3. Monotonicity propositions that turn the 2-D bioequivalence scan into 1-D root-finding and give exact extremes (Props 7–9, Thm 12).
4. An asymptotic formula for how the therapeutic window closes near the double root (Prop 13).
5. A criterion for when the two flip-flop least-squares minimisers merge, an exact rank deficiency, and a cancellation-free Jacobian (Thm 15, Props 16–17).
6. An inverse problem: recover a generic's (F, k_a) from published ratios (Prop 18), and use it to show that the published AUC/C_max ratios explain only a few percent of the observed T_max difference.

## 5. Results

### A. Estimating the model from real data (nonlinear least squares), Fig. 1
- Starting guess from linear LS on ln C for t ≥ 7 h: k_e ≈ 0.087 h⁻¹, V/F ≈ 0.435 L/kg.
- Fitted pooled parameters ("typical patient", our **reference product**): **k_a = 1.491 h⁻¹, k_e = 0.0801 h⁻¹, V/F = 0.485 L/kg**, giving a half-life of 8.65 h.
- These are physiologically realistic (theophylline V ≈ 0.5 L/kg). They agree with `scipy.optimize.least_squares` to every printed digit.
- From a good start, Gauss–Newton converges in 9 iterations and LM in 8.
- From a poor start (k_a = 5, k_e = 0.5, V/F = 1), **Gauss–Newton blows up after one step (NaN)**, while **LM converges** in 13 iterations.
- **Non-uniqueness ("flip-flop").** (k_a, k_e, V/F) and (k_e, k_a, V/F·k_e/k_a) give *identical* curves. The LS problem therefore has two global minimisers with the same SSE (274.45). Data alone cannot tell absorption from elimination; physiology (k_a > k_e) chooses. Section G explains *when* this pair exists.
- **Conditioning of the fit:** cond(J) = 38.6 and cond(JᵀJ) = 1486 = cond(J)². This shows concretely why Sauer recommends QR over the normal equations.
- **Between-patient variability** (12 individual fits): t₁ ranges from 6 to 69 min and t₂ from 5.3 to 15.0 h.

### B. Computing t₁ and t₂ for the reference product, Figs. 2–3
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
| Safeguarded Newton (ours), same brackets | 5 (14) | 4 (12) | → 2.000 |

- **Fixed-point detail.** For t₂ the map is extremely contractive (|g₂′| ≈ 10⁻⁴), so it is fastest. Using the *t₂-map for t₁* fails, because |g₂′(t₁)| = 8.87 > 1.
- **Check of Thm 1.11.** For t₂ from t₀ = 12 h, the ratio |e_k|/|e_{k−1}|² = 0.0439, 0.0394, 0.03998, 0.0401. Theory gives M = |f″/(2f′)| = 0.03999.

**Where Newton goes (Fig. 3).** We ran Newton from 3,001 starting points t₀ ∈ [0, 30] h:
- 42% converge to t₁ and 57% to t₂;
- about 1% fail: starts near T_max, where f′ ≈ 0, produce huge steps. For example, t₀ = 1.05·T_max jumps to 34.9 h;
- starts later than about 19.4 h converge to **t₁, the wrong root** for a "when to redose" question.

**Why, exactly (our analysis, Thms 3–4).**
- Because f is concave before 2T_max and convex after, Newton converges **monotonically** to t₁ from every t₀ ≤ t₁, and to t₂ from every t₀ ∈ [2T_max, t₂] = [4.15, 8.61] h. Checked: 201/201 starts in each interval.
- For t₀ > t₂ the Newton map is decreasing. Every start up to t_A = 17.86 h (where N(t_A) = 2T_max) reaches t₂, and no start beyond t_B = 19.53 h (where N(t_B) = T_max) does. The observed boundary, 19.38 h, lies inside this proven interval (shaded in Fig. 3).

**A safe default (Prop 5, Thm 6).**
- The brackets [0, T_max] and [T_max, ln(A/C_min)/k_e] are known in closed form. The upper end is within 7·10⁻⁵ h of t₂, so it is itself an excellent approximation.
- Our safeguarded Newton takes the Newton step when it stays inside the bracket and bisects otherwise. From the same 3,001 starts it reaches the **intended root 100% of the time**, with a median of 3 and a maximum of 8 iterations.

### C. Generic formulations: sensitivity and conditioning, Fig. 4

**Root sensitivity.** Differentiating C(t\*; p) = C_min gives dt\*/dp = −(∂C/∂p)/C′(t\*). We verified this analytically and with finite differences, which agree to 5 digits:

| | dt/dF | relative condition number (F) | dt/dk_a | relative condition number (k_a) |
|---|---|---|---|---|
| t₁ | −0.83 h | 1.58 | −0.366 h² | 1.04 |
| t₂ | +12.48 h | 1.45 | −0.475 h² | 0.08 |

- t₂ is very sensitive in absolute terms, because the curve crosses C_min slowly there (C′(t₂) = −0.40 versus C′(t₁) = +6.0).
- **Onset depends on absorption speed; redosing depends on bioavailability.**

**Products tested.** Each generic is the reference with F and k_a scaled (hypothetical products):

| Product | F ratio | k_a | C_max (% ref) | AUC (% ref) | t₁ (min) | t₂ (h) | window (h) | 80–125%? |
|---|---|---|---|---|---|---|---|---|
| Reference | 1.00 | 1.491 | 7.99 (100) | 100 | 31.5 | 8.61 | 8.08 | — |
| Generic A (slower dissolution) | 0.95 | 0.894 | 7.07 (88.5) | 95 | 58.8 | 8.44 | 7.46 | yes |
| Generic B (lower edge) | 0.85 | 0.999 | 6.43 (80.5) | 85 | 64.1 | 6.91 | 5.84 | yes |
| Generic C (fast, high exposure) | 1.15 | 2.385 | 9.64 (120.7) | 115 | 15.8 | 10.09 | 9.83 | yes |
| Product X | 0.85 | 0.745 | 6.13 (76.7) | 85 | 88.9 | 7.21 | 5.72 | **no** |

**The rule places no upper limit on absorption speed (Prop 7).** C_max = (D/(V/F))·exp(−g(k_a/k_e)) with g(r) = ln r/(r−1) strictly decreasing. So C_max increases with k_a, but only up to D/(V/F), which is **1.18×** the reference value. So a generic with F ≤ u/1.18 (≈ 1.06 for the 80–125% rule, e.g. F = 1) passes however fast it absorbs.

**Exact extremes over the bioequivalence region (Props 8–9, Thm 12).**
- We prove that t₁ decreases with F and with k_a, and that t₂ increases with F. So the largest t₁ lies on the boundary curve where C_max ratio = lower limit, and the smallest is approached as k_a → ∞.
- This reduces the problem to a one-dimensional search, with each evaluation a root-finding problem (Brent in ln k_a).
- The lower end of the t₂ range is proved without further assumptions (it is approached, not attained). The upper end also needs t₂ to decrease with k_a; this is verified numerically (0 violations on 41 slices) but not proved (Conjecture 11), so only the t₂ maximum is conditional.

| Limits | Onset shift t₁ − t₁^ref | Redosing shift t₂ − t₂^ref |
|---|---|---|
| 80–125% (standard) | **(−31.5, +172.2] min** | **(−3.5 h, +6.2 h]** (−208.5 to +369.3 min) |
| 90–111.11% (NTI; European Medicines Agency, 2010; ASEAN, 2015)† | (−31.5, +65.5] min | (−2.0 h, +2.9 h] (−120.3 to +175.1 min) |

† The guidelines tighten AUC to 90.00–111.11% and C_max only "where C_max is of particular importance"; we apply the tight limits to both, the strictest case.

- The lower ends are **not attained**: they are limits as k_a → ∞. In particular, **onset can become practically instantaneous** while the product still passes.
- Both maxima occur at the corner where AUC = upper limit and C_max = lower limit.
- A grid scan up to 10× the reference k_a gave −28.8…+169.7 min and −199.8…+368.2 min. It misses the k_a → ∞ limits.

*Caveat:* real bioequivalence is judged on confidence intervals from volunteer studies. Our analysis uses point values for one typical patient, so it shows what the criteria *permit*, not what real generics *do*.

### D. Double root: when the peak only just touches C_min, Fig. 5
- At the critical bioavailability F_c = C_min/C_max = 0.626028700…, the two roots merge at T_max. There f = f′ = 0 and f″ = −k_a·k_e·C_min = −0.597 ≠ 0, so the multiplicity is m = 2.
- **Standard Newton** becomes linear, with ratio 0.627, 0.582, 0.549, 0.527, 0.514, 0.507, … → 1/2 (Thm 1.12). It stalls near 1.7·10⁻⁸.
- **Modified Newton** (step × 2) reaches 1.8·10⁻⁹ in 4 iterations (Thm 1.13).
- **Accuracy is limited to about √ε_mach.** Near a double root f(t) ≈ ½f″(t − T_max)², and f is computed with error ≈ ε·C_min. So any t with |t − T_max| ≲ √(2ε·C_min/|f″|) ≈ 6·10⁻⁸ looks like a root.
- **Extreme ill-conditioning.**
  - Lowering F by one part in a million (F = F_c(1 − 10⁻⁶)) makes the root **disappear**.
  - **Window asymptotics (Prop 13).** With C_max = C_min(1 + μ),

      t₂ − t₁ ≈ 2·√(2μ / ((1 + μ)·k_a·k_e)).

    The ratio of the computed width to this formula is 1.00000002, 1.00012 and 1.012 for μ = 10⁻⁸, 10⁻⁴, 10⁻², and the fitted log–log slope is 0.5000.
  - So d(t₂ − t₁)/dμ ≈ √(2/(k_a k_e μ)) → ∞. Clinically: when a dose barely reaches the effective level, tiny formulation differences decide whether it works at all.

### E. Loss of significance when k_a → k_e (slow-release products), Fig. 6
The naive formula subtracts two almost equal exponentials. Its relative error at t = 4 h:

| k_a − k_e | 10⁻⁴ | 10⁻⁸ | 10⁻¹² | 10⁻¹⁴ |
|---|---|---|---|---|
| naive formula | 1.8·10⁻¹³ | 3.4·10⁻¹⁰ | 2.2·10⁻⁶ | 2.5·10⁻³ |
| `expm1` form | 2·10⁻¹⁶ | 2·10⁻¹⁶ | 1·10⁻¹⁷ | 1·10⁻¹⁷ |

The error grows like ε/(Δk·t), measured against a 60-digit `Decimal` reference. The stable rewrite is

  e^(−k_e t) − e^(−k_a t) = −e^(−k_e t)·expm1(−(k_a − k_e)t),

and its limit at Δk = 0 is the degenerate model C = (D/(V/F))·k·t·e^(−kt). Section G shows that real data land exactly in this regime.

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

A patient stable on the reference every 8 h who is switched to the (bioequivalent) Generic C would have steady-state peaks above 20 mg/L (Fig. 7). Brent solves each τ-equation in 9–10 iterations and secant in 8–9. The trough condition is the same quantity the tacrolimus switch study at Military Hospital 103 found to drop after switching.

### G. Vietnamese data: diacerein, ARTREIL (VN generic) vs artrodar, Fig. 8
The published study (Nguyen et al., 2017) found the two products bioequivalent: C_max ratio 98.0% (90% CI 93.4–102.8) and AUC₀₋t ratio 101.3% (90.2–113.8). But **mean T_max was 3.11 h for the generic versus 2.57 h for the reference**. This is exactly the kind of difference the rule does not test.

Fitting the one-compartment model to the mean curves:

| | ARTREIL (VN) | artrodar (ref) |
|---|---|---|
| Best Bateman fit | k_a = k_e = 0.2951, \|k_a − k_e\| ≈ 10⁻⁸ | k_a = k_e = 0.3291, \|k_a − k_e\| ≈ 10⁻⁸ |
| RMSE (µg/mL) | 0.51 | 0.45 |
| k_e from terminal phase (QR on ln C, t ≥ 6 h) | 0.1305 h⁻¹ (published 0.1303) | 0.1290 h⁻¹ (published 0.1212) |
| Model T_max | 3.39 h | 3.04 h |
| With absorption lag | k_a = k_e = 0.41, t_lag 0.74 h, RMSE 0.36 | k_a = 0.66, k_e = 0.32, t_lag 0.73 h, RMSE 0.30 |

**The flip-flop pair merges (Thm 15).**
- Because the model is even in δ = (k_a − k_e)/2, the diagonal k_a = k_e is always a stationary point of the least-squares objective. It is a local minimum exactly when

  c = (B/3)·Σᵢ rᵢ tᵢ³ e^(−m tᵢ) > 0,

  where rᵢ are the residuals of the degenerate fit B·t·e^(−mt). In that case the profile is SSE(δ) − SSE(0) ≈ c·δ².
- Vietnamese data: **c = 19.53 and 13.99 > 0**. The two flip-flop minimisers have merged into one "double minimum" on k_a = k_e (Fig. 8, right; direct profiles give 19.54 and 14.00). This is the least-squares analogue of the double root of Part D.
- Theoph data (Part A): **c = −2257.5 < 0**. There the diagonal is a saddle (SSE 470.85 against 274.45), so the minimisers form the separate flip-flop pair.
- **One criterion explains both datasets.** Note that c lives entirely in the residual term Σ rᵢ ∂²Cᵢ, which is exactly the term Gauss–Newton drops.

**Numerical consequences.**
- At k_a = k_e the Jacobian is **exactly rank-deficient**: J_ka − J_ke + (V/F)/k_a · J_V/F = 0 (Prop 16). At the fits, cond(J) ≈ 3·10⁹.
- The textbook Jacobian divides by (k_a − k_e)², so it is useless there; with it, LM fails to converge for artrodar. We derived a cancellation-free Jacobian (series for ψ′, Prop 17). With it, LM converges in 13–16 iterations. Gauss–Newton fails.

**Interpretation.**
- The fitted k_e (0.30–0.33 h⁻¹) is about **2.5×** the terminal-phase k_e (0.13 h⁻¹). So k_a ≈ k_e here is not a slow-release product; it signals that the **one-compartment model is misspecified** for these data.
- Mean curves also distort the peak: the peak of the mean curve (4.0 µg/mL) is about 25% below the published mean of individual C_max (5.4 µg/mL), because averaging subjects with different T_max flattens it.

### H. A generic calibrated to published Vietnamese ratios
Instead of choosing (F, k_a) by hand, we solved the inverse problem (Prop 18):
- F = AUC ratio = 1.0128;
- k_a from C_max ratio(k_a) = 0.98/1.0128, which is unique because C_max ratio is increasing in k_a. Solved by Brent: k_a ratio = 0.7744.

The implied T_max ratio depends on the reference's r₀ = k_a/k_e, so we computed it for both drugs:

| Reference used for r₀ | k_a ratio | Implied T_max ratio |
|---|---|---|
| Theophylline (Part A fit) | 0.7744 | 1.198 |
| artrodar, Bateman fit (k_a = k_e) | 0.9369 | 1.033 |
| artrodar, lag-model fit | 0.9189 | 1.048 |
| *Published (mean of individual T_max)* | — | *3.11/2.57 = 1.210* |

**This is not a validation.** The theophylline number happens to land near 1.210, but it uses another drug's r₀. With diacerein's own parameters, the AUC and C_max ratios imply only a **3–5%** T_max difference, against the **21%** observed. Under this model the BE metrics carry little information about timing: two products can match AUC and C_max closely and still differ substantially in T_max. Caveats: the one-compartment model fits diacerein poorly (Part G), and the published T_max values are means of individual T_max on a 0.5 h sampling grid, so the 21% itself is uncertain.

For a theophylline generic with the same AUC and C_max ratios, onset would be 8.8 min later and redosing 22 min later. That is a small shift, but from a product with near-perfect AUC and C_max ratios.

## 6. Conclusions

1. **Bioequivalent does not mean interchangeable in time.**
   - Within the 80–125% rule, the onset time of a typical theophylline patient (31.5 min) can range from practically instantaneous to almost 3.5 h, and the redosing time (8.6 h) can shift by −3.5 h to +6.2 h.
   - The tighter NTI limits narrow but do not remove this: onset up to +66 min, redosing −2.0 to +2.9 h.
   - The cause is structural. C_max saturates at 1.18× the reference as absorption speeds up, so the AUC and C_max limits never bound k_a from above.
2. **Timing differences turn into safety problems under repeated dosing.** A bioequivalent fast generic taken on the reference schedule (every 8 h) reaches 20.9 mg/L, above the toxic threshold.
3. **Real Vietnamese data show the gap.** ARTREIL and artrodar pass on AUC and C_max, yet differ in T_max (3.11 vs 2.57 h). Using diacerein's own fitted parameters, the published AUC and C_max ratios imply only a 3–5% T_max difference, against 21% observed. The BE metrics say little about timing. (A theophylline-based calculation gives 1.198, close to 1.210, but that is a coincidence from using another drug's parameters, not a validation.)
4. **The numerical difficulty is in the problem, not the algorithm.**
   - t₂ is poorly conditioned in absolute terms because the curve is flat there.
   - The window is unboundedly ill-conditioned when C_max ≈ C_min (width ∝ √μ).
   - The fit has two minimisers, or one degenerate double minimum.
   - The formula and its Jacobian cancel catastrophically when k_a ≈ k_e.
   - These hard cases coincide with the clinically risky ones: doses that barely work, and products whose absorption is unusual.
5. **Method choice.**
   - Newton is fastest near a simple root, but it can silently return the *wrong* root; we characterised exactly when.
   - Brent, or our safeguarded Newton with closed-form brackets, gives near-Newton speed with a guarantee. That is the right default for an automated dosing tool.
   - Fixed-point iteration is excellent for t₂ but useless for t₁ unless the map is changed.
   - For fitting, use LM with a cancellation-free Jacobian. Gauss–Newton is unreliable from poor starts and breaks down when k_a ≈ k_e.
6. **Theory beats scanning.** Monotonicity propositions turned a 2-D grid scan into a few 1-D root-finding problems. This gave exact extremes and exposed the instantaneous-onset limit that the grid missed.

**Limitations.**
- One-compartment model, for a single typical patient.
- Point estimates instead of the statistical (90% CI) bioequivalence test.
- Theophylline generics are hypothetical: they show what the rule *permits*, not what marketed generics *do*.
- Illustrative C_min and C_tox.
- The Vietnamese data are mean curves, and the analyte is a metabolite.
- Monotonicity of t₂ in k_a is verified numerically but not proved.
- This is not clinical advice.

## 7. References

ASEAN. (2015). *ASEAN guideline for the conduct of bioequivalence studies* (Rev. 1). https://nmrr.gov.my/documents/1891f844-265f-432e-909b-a5cf1a6b687b/download

Bateman, H. (1910). The solution of a system of differential equations occurring in the theory of radioactive transformations. *Proceedings of the Cambridge Philosophical Society, 15*, 423–427.

Boeckmann, A. J., Sheiner, L. B., & Beal, S. L. (1994). *NONMEM users guide: Part V*. NONMEM Project Group, University of California, San Francisco.

Bộ Y tế. (2022). *Thông tư 07/2022/TT-BYT quy định thuốc phải thử tương đương sinh học và các yêu cầu đối với hồ sơ báo cáo số liệu nghiên cứu tương đương sinh học trong đăng ký lưu hành thuốc tại Việt Nam* [Circular 07/2022/TT-BYT]. https://caselaw.vn/van-ban-phap-luat/413131-thong-tu-so-07-2022-tt-byt-ngay-05-09-2022-cua-bo-truong-bo-y-te-quy-dinh-thuoc-phai-thu-tuong-duong-sinh-hoc-va-cac-yeu-cau-doi-voi-ho-so-bao-cao-so-lieu-nghien-cuu-tuong-duong-sinh-hoc-trong-dang-ky-luu-hanh-thuoc-tai-viet-nam

Bộ Y tế. (2025). *Thông tư 40/2025/TT-BYT quy định về đấu thầu thuốc tại cơ sở y tế công lập* [Circular 40/2025/TT-BYT]. https://vnras.com/wp-content/uploads/2025/10/40-2025-TT-BYT.pdf

Brent, R. P. (1973). *Algorithms for minimization without derivatives*. Prentice-Hall.

Chow, S.-C. (2014). Bioavailability and bioequivalence in drug development. *WIREs Computational Statistics, 6*(4), 304–312. https://doi.org/10.1002/wics.1310

Davit, B. M., Nwakama, P. E., Buehler, G. J., Conner, D. P., Haidar, S. H., Patel, D. T., Yang, Y., Yu, L. X., & Woodcock, J. (2009). Comparing generic and innovator drugs: A review of 12 years of bioequivalence data from the United States Food and Drug Administration. *Annals of Pharmacotherapy, 43*(10), 1583–1597. https://doi.org/10.1345/aph.1M141

Dost, F. H. (1953). *Der Blutspiegel: Kinetik der Konzentrationsabläufe in der Kreislaufflüssigkeit*. Thieme.

Drug Price Competition and Patent Term Restoration Act of 1984, Pub. L. No. 98-417, 98 Stat. 1585 (1984).

European Medicines Agency. (2010). *Guideline on the investigation of bioequivalence* (CPMP/EWP/QWP/1401/98 Rev. 1/Corr**). https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-investigation-bioequivalence-rev1_en.pdf

Hospira, Inc. (2008). *Theophylline in 5% dextrose injection, USP* [Package insert]. U.S. Food and Drug Administration. https://www.accessdata.fda.gov/drugsatfda_docs/label/2009/019211s042lbl.pdf

Nguyen, G. T. H., Le, N. T. A., Tran, H. T. T., & Nguyen, V. N. (2017). Bioequivalence study of diacerein 50 mg capsules in healthy Vietnamese volunteers. *Mahidol University Journal of Pharmaceutical Sciences, 44*(1), 32–39. https://pharmacy.mahidol.ac.th/journal/_files/2017-44-1_3.pdf

Nguyễn, H. D. (2023). Đánh giá ảnh hưởng của việc chuyển đổi giữa biệt dược gốc và generic tới nồng độ đáy tacrolimus trên bệnh nhân ghép thận tại Bệnh viện Quân y 103. *Tạp chí Y Dược lâm sàng 108, 18*(ĐB). https://doi.org/10.52389/ydls.v18idbv.1956

Quốc hội. (2016). *Luật Dược số 105/2016/QH13* [Pharmacy Law]. https://datafiles.chinhphu.vn/cpp/files/vbpq/2026/3/76-vbhn-vpqh.pdf

R Core Team. (2024). *R: A language and environment for statistical computing* (`datasets` package, `Theoph`). R Foundation for Statistical Computing. https://www.R-project.org/

Sauer, T. (2018). *Numerical analysis* (3rd ed.). Pearson.

Teorell, T. (1937a). Kinetics of distribution of substances administered to the body. I. The extravascular modes of administration. *Archives Internationales de Pharmacodynamie et de Thérapie, 57*, 205–225.

Teorell, T. (1937b). Kinetics of distribution of substances administered to the body. II. The intravascular modes of administration. *Archives Internationales de Pharmacodynamie et de Thérapie, 57*, 226–240.

Tùng Dương. (2025, November 5). Chính sách thông thoáng để phát triển thuốc generic. *Đại biểu Nhân dân*. https://daibieunhandan.vn/chinh-sach-thong-thoang-de-phat-trien-thuoc-generic-10394502.html

Vân Sơn. (2019, April 4). Bệnh nhân bất ngờ bị đổi thuốc, nhiều thân nhân "sốc". *Dân trí*. https://dantri.com.vn/suc-khoe/benh-nhan-bat-ngo-bi-doi-thuoc-nhieu-than-nhan-soc-20190403223143587.htm

*Sauer section numbers used in §4 (0.4, 1.1–1.5, 4.1, 4.3, 4.5, 13.1) still need to be checked against the team's edition. Still unverified: tacrolimus pages and co-authors, Teorell page numbers, Group 3 definition in Circular 40/2025 (cite the Điều).*
