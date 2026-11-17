# MATH313 Project Proposal: Therapeutic Dosing Windows

**Working title:** Numerical Analysis of Therapeutic Dosing Windows: Root-Finding and Sensitivity Comparison of Brand-Name versus Generic Drug Formulations

---

## 1. Summary
We propose to compute **when an oral drug starts working and when the next dose is due**, and to study how reliable those computations are. Both times are roots of a nonlinear equation with no closed-form solution.

- **Question.** How do five root-finding methods (Sauer Ch. 1) perform on this problem? And how sensitive are the onset and redosing times to the small formulation differences that regulators allow between a brand-name drug and its generics?
- **Real data.** We use the classic `Theoph` dataset: blood levels of the asthma drug theophylline in 12 patients, 11 samples each over 25 h. We fit the model with nonlinear least squares (Sauer Ch. 4), so the parameters come from real measurements, not invented values.
- **Status.** A working Python prototype (about 600 lines) already produces all results below.

## 2. Medical background in plain words
1. A tablet dissolves in the stomach and gut. The drug passes into the blood, and the liver and kidneys slowly remove it.
2. The drug level in the blood therefore rises, peaks, and falls.
3. The drug only helps while its level is **above a minimum effective level**, and it becomes harmful **above a toxic level**. The band between them is the **therapeutic window**.
4. When a patent expires, other companies sell **generics**: same active ingredient, same dose, but different "filler" ingredients. Fillers change *how fast* and *how much* of the drug gets into the blood.
5. Regulators approve a generic if its **total exposure (AUC)** and **peak level (C_max)** are within 80–125% of the brand. Nobody checks directly *when* the drug starts working or *when* it wears off. Those are the two numbers we compute.
6. This matters most for **narrow-therapeutic-index drugs**, where the effective and toxic levels are close. Theophylline is a standard example.

## 3. Glossary of biomedical terms

| Term | Vietnamese | Plain meaning | Role in our math |
|---|---|---|---|
| Pharmacokinetics (PK) | Dược động học | How the body absorbs, distributes and removes a drug over time | The ODE model |
| Plasma concentration C(t) | Nồng độ thuốc trong huyết tương | Amount of drug per litre of blood plasma at time t (mg/L) | The function whose level crossings we find |
| Oral dose D | Liều uống | Amount swallowed (mg, or mg per kg of body weight) | Model constant |
| Absorption rate constant k_a | Hằng số tốc độ hấp thu | How fast the drug moves from gut to blood (per hour). Larger means faster | Parameter; generics change it |
| Elimination rate constant k_e | Hằng số tốc độ thải trừ | How fast liver and kidneys remove the drug (per hour). Belongs to the molecule, so it is the same for brand and generic | Parameter |
| Half-life t½ | Thời gian bán thải | Time for the blood level to halve during the falling phase; t½ = ln 2 / k_e | Derived quantity |
| Bioavailability F | Sinh khả dụng | Fraction of the swallowed dose that actually reaches the blood (0 to 1) | Parameter; generics change it |
| Volume of distribution V | Thể tích phân bố | A "virtual" volume that relates amount of drug in the body to blood concentration (L or L/kg) | Scale constant; only V/F can be estimated from oral data |
| One-compartment model | Mô hình một ngăn | Treats the body as one well-mixed tank fed by the gut | Gives 2 linear ODEs |
| Bateman function | Hàm Bateman | The rise-then-fall curve that solves those ODEs | C(t), our f(t) + C_min |
| C_max, T_max | Nồng độ đỉnh, thời điểm đạt đỉnh | Highest blood level and when it occurs | Closed form, used for brackets |
| AUC (area under the curve) | Diện tích dưới đường cong | Total exposure to the drug = integral of C(t) | Closed form D/(V/F·k_e) |
| Minimum effective concentration C_min | Nồng độ hiệu quả tối thiểu | Level above which the drug works | The threshold in f(t) = C(t) − C_min |
| Minimum toxic concentration C_tox | Nồng độ gây độc tối thiểu | Level above which side effects become common | Second threshold, used for dosing design |
| Therapeutic window | Cửa sổ điều trị | The band C_min < C < C_tox | What we keep the curve inside |
| Onset time t₁ | Thời điểm khởi phát tác dụng | When C(t) first rises through C_min | Root 1 |
| Redosing time t₂ | Thời điểm cần uống liều tiếp | When C(t) falls back below C_min | Root 2 |
| Brand-name (innovator) drug | Thuốc biệt dược gốc | The original product from the company that invented the drug | Reference parameters |
| Generic drug | Thuốc generic | A later copy with the same active ingredient and dose but different fillers | Perturbed parameters |
| Excipients | Tá dược | Inactive ingredients (binders, coatings) that make the tablet | Why k_a and F differ |
| Bioequivalence (BE) | Tương đương sinh học | Regulatory test: the 90% confidence intervals of the generic/brand ratios of AUC and C_max must lie within 80–125% | Defines the region of (F, k_a) we scan |
| Narrow therapeutic index (NTI) drug | Thuốc có chỉ số điều trị hẹp | Drug whose effective and toxic levels are close (e.g. theophylline, warfarin, tacrolimus). Some regulators tighten BE to 90–111% | Why small root shifts matter |
| Steady state | Trạng thái ổn định | After many regular doses, every dosing cycle looks the same | Closed-form sum of a geometric series |
| Dosing interval τ | Khoảng cách giữa các liều | Hours between doses (e.g. every 8 h or 12 h) | Unknown in the dosing-design root problem |
| Peak / trough | Nồng độ đỉnh / đáy | Highest and lowest level in one dosing cycle at steady state | Must stay below C_tox / above C_min |
| Flip-flop kinetics | Động học "lật" (flip-flop) | Absorption and elimination rates can swap roles and give the same curve | Two global minimisers of the least-squares fit |

## 4. The mathematical problem
- Model: dX_g/dt = −k_a X_g and dX_b/dt = k_a X_g − k_e X_b.
- Solution (Bateman function): **C(t) = (D/(V/F)) · k_a/(k_a − k_e) · (e^(−k_e t) − e^(−k_a t))**
- Equation to solve: **f(t) = C(t) − C_min = 0**.
- Number of roots. C rises strictly up to T_max = ln(k_a/k_e)/(k_a − k_e) and then falls strictly to 0. So:
  - if C_max > C_min, there are exactly two roots, t₁ < T_max < t₂;
  - if C_max = C_min, there is one double root at T_max;
  - otherwise there is no root.
- Neither root has a closed form.

## 5. Numerical methods and link to the course
| Task | Methods | Sauer |
|---|---|---|
| Fit k_a, k_e, V/F to patient data | Linear LS with QR for a starting guess; Gauss–Newton; Levenberg–Marquardt | 4.1, 4.3, 4.5 |
| Find t₁, t₂ | Bisection, fixed-point iteration, Newton (and modified Newton), secant, Brent | 1.1–1.5 |
| Convergence theory to verify | Linear rate S = 1/2 and S = \|g′(r)\|; Newton quadratic (Thm 1.11); linear at a double root (Thm 1.12); modified Newton (Thm 1.13) | 1.2, 1.4 |
| Reliability | Forward/backward error; root sensitivity dt\*/dp = −(∂C/∂p)/C′(t\*); condition numbers | 1.3 |
| Floating point | Loss of significance when k_a ≈ k_e, fixed with `expm1` | 0.4 |

All methods are implemented by us. SciPy is used only to cross-check.

## 6. Experiments and preliminary results
| | Experiment | Preliminary result |
|---|---|---|
| A | Fit the model to the 12 patients | k_a = 1.49 h⁻¹, k_e = 0.080 h⁻¹ (half-life 8.7 h), V/F = 0.48 L/kg. Gauss–Newton fails from a poor start; Levenberg–Marquardt converges. The fit has two equally good solutions (flip-flop). |
| B | Compare 5 methods on t₁, t₂ | t₁ = 31.5 min, t₂ = 8.61 h. To reach 10⁻¹²: Newton 4–5 iterations, secant/Brent 7–8, bisection 37–43. Observed Newton constant 0.0400 vs theory 0.03999. About 1% of Newton starts fail, and late starts converge to the *wrong* root. |
| C | Sensitivity of t₁, t₂ for generics | Every generic passing 80–125% can still shift onset by −29 to +170 min and redosing by −3.3 to +6.1 h. The rule puts no upper limit on absorption speed. |
| D | Double root (peak just touches C_min) | Newton slows to ratio 1/2; modified Newton recovers. Accuracy is capped near √ε_mach. A 10⁻⁶ change in F makes the root vanish. |
| E | Cancellation when k_a ≈ k_e | Naive formula error grows to 10⁻³ at k_a − k_e = 10⁻¹⁴; the `expm1` form stays at machine precision. |
| F | Repeated dosing: choose τ | Feasible interval for the reference is 6.8–13.7 h. A bioequivalent fast generic taken every 8 h gives a 20.9 mg/L peak, above the toxic level. |

## 7. Scope, deliverables and timeline
- **Core (must have):** Parts B, C, D. This is root-finding and conditioning (Ch. 1).
- **Extensions (already prototyped):** A (nonlinear least squares, Ch. 4), E (Ch. 0), F (dosing design).
- **Deliverables:** an 80 × 120 cm portrait poster, plus Python code with run instructions. A short report is optional.

| Date | Milestone |
|---|---|
| 17 Nov | Topic approved; scope agreed |
| 24 Nov | Code frozen; all figures final |
| 1 Dec | Poster draft; internal review |
| 10 Dec | Poster and code submitted |
| 14 Dec | Final digital poster for free printing |
| 18 Dec | Poster presentation |

## 8. Questions for the instructor
1. Is the scope right? Should we keep all six parts, or focus on B–D plus one extension?
2. Is it acceptable that the generic formulations are *hypothetical* (reference parameters scaled within the legal 80–125% limits), since real generic PK data per product is not public?
3. Which deadline applies to the poster and code: 10 Dec or 14 Dec? The project sheet lists both.

## 9. Key references
- Sauer, T. (2018). *Numerical analysis* (3rd ed.). Pearson.
- Boeckmann, A. J., Sheiner, L. B., & Beal, S. L. (1994). *NONMEM users guide: Part V*. University of California, San Francisco. (`Theoph` data, R package `datasets`.)
- Bateman, H. (1910). The solution of a system of differential equations occurring in the theory of radioactive transformations. *Proceedings of the Cambridge Philosophical Society, 15*, 423–427.
- Dost, F. H. (1953). *Der Blutspiegel*. Thieme.
- Davit, B. M., et al. (2009). Comparing generic and innovator drugs: A review of 12 years of bioequivalence data from the United States Food and Drug Administration. *Annals of Pharmacotherapy, 43*(10), 1583–1597.
- European Medicines Agency (2010). *Guideline on the investigation of bioequivalence* (CPMP/EWP/QWP/1401/98 Rev. 1).
