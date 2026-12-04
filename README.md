# MATH313 Project: Therapeutic Dosing Windows

**Question.** Two drugs that are "bioequivalent" (AUC and C_max within 80–125%) can still differ in
- **t₁**, when the drug starts working, and
- **t₂**, when the next dose is due.

How large can those differences be, and how reliably can we compute t₁ and t₂? Both are roots of f(t) = C(t) − C_min with no closed form (Sauer Ch. 1). The model parameters come from real data through nonlinear least squares (Sauer Ch. 4).

See [PROPOSAL.md](PROPOSAL.md) for the full plan and [REPORT.md](REPORT.md) for current results.

---

## 1. How to run
```bash
cd MATH313_Project
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python pk_project.py
```
Tested with Python 3.15, numpy 2.5, scipy 1.18, matplotlib 3.11. The run takes about 15 seconds and writes:
- `results.txt`: every number quoted in the report and poster;
- `figures/fig1 ... fig8`: all plots, as PNG (300 dpi, for slides) and PDF (vector, **use these on the poster**). Fonts are sized for a figure about 35 cm wide on the poster; one colour-blind-safe palette (Okabe–Ito) throughout.

## 2. Files
| File | Contents |
|---|---|
| `rootfinders.py` | Our own bisection, fixed-point iteration, Newton (and modified Newton), **safeguarded Newton**, secant, Brent and golden-section search, plus error and order-of-convergence helpers |
| `pk_project.py` | Model, data fitting and experiments A–H (see §4) |
| `requirements.txt` | Pinned package versions |
| `report/report.tex` → `report/report.pdf` | **Final written report** (LaTeX), with all statements and proofs in the appendix. Compile with XeLaTeX (`tectonic -X compile report.tex`, or Overleaf with the XeLaTeX compiler) |
| `report/proofs.tex` → `report/proofs.pdf` | The proofs on their own (same text as the report appendix, from `report/proofs_body.tex`) |
| `data/theoph.csv` | Core dataset (see §3.1) |
| `data/diacerein_vn.csv` | Vietnamese bioequivalence data, mean curves (see §3.2) |
| `PROPOSAL.md`, `PROPOSAL_MATH313.tex/.docx` | Proposal (the `.md` is the current version) |
| `REPORT.md` | Markdown version of the report, for quick reading; `report/report.tex` is the version to submit |

SciPy is used only to cross-check our own code (`least_squares`, `brentq`). All the methods we compare are implemented by hand.

---

## 3. Data

### 3.1 Core dataset: `Theoph` (theophylline). Used for Parts A–F
| | |
|---|---|
| What | Plasma concentrations of theophylline (asthma/COPD drug, narrow therapeutic index) after one oral dose |
| Subjects | 12 adults, dose about 4 mg/kg (268–321 mg), 11 samples each over about 25 h → 132 rows |
| Columns | `Subject`, `Wt` (kg), `Dose` (mg/kg), `Time` (h), `conc` (mg/L) |
| Source | Boeckmann, Sheiner & Beal (1994), *NONMEM Users Guide Part V*, UCSF. Distributed with R as `datasets::Theoph`. Also analysed in Pinheiro & Bates (2000) |
| How obtained | `Rscript -e 'write.csv(datasets::Theoph, "data/theoph.csv", row.names=FALSE)'` |
| Why we use it | Individual-level real data, plus a drug with published thresholds (C_min = 5 mg/L where bronchodilation begins, C_tox = 20 mg/L; FDA theophylline label, Hospira 2008). That makes t₁ and t₂ clinically meaningful |
| Caveats | Brand-name product only, with no generic arm. Some subjects have C(0) > 0 (e.g. subject 1: 0.74 mg/L), while the model assumes C(0) = 0. Old data (1994) |

**Generics in Parts C and F are hypothetical.** They are the fitted reference with F and k_a scaled within the legal 80–125% limits. Real per-product generic data are not public, in Vietnam or elsewhere: bioequivalence (BE) dossiers are submitted to the regulator, and journal papers usually report only summary statistics.

### 3.2 Vietnamese dataset: diacerein (ARTREIL vs artrodar). Used for Parts G and H
| | |
|---|---|
| What | Mean (± SD) plasma concentration of **rhein**, the active metabolite of diacerein. Two products, diacerein 50 mg capsules |
| Products | Test: **ARTREIL** (Davipharm, Vietnam). Reference: **artrodar** |
| Study | Randomised 2-period crossover, 14 healthy Vietnamese volunteers (10 M, 4 F), Institute of Drug Quality Control HCMC |
| Source | Nguyen G. T. H. et al. (2017). Bioequivalence study of diacerein 50 mg capsules in healthy Vietnamese volunteers. *Mahidol University Journal of Pharmaceutical Sciences, 44*(1). https://pharmacy.mahidol.ac.th/journal/_files/2017-44-1_3.pdf |
| How obtained | Typed from **Table 3** of the paper (15 time points, 0–24 h). Checked against the PDF on 2026-12-01 |
| Columns | `time_h`, `test_mean`, `test_sd`, `ref_mean`, `ref_sd` (µg/mL) |
| Published summary (Table 4) | C_max 5.36 vs 5.47 µg/mL (ratio 98.0%, 90% CI 93.4–102.8). AUC₀₋t 30.00 vs 29.62 (101.3%, 90% CI 90.2–113.8). **T_max 3.11 vs 2.57 h**. k_e 0.130 vs 0.121 h⁻¹ |
| Why we use it | Real Vietnamese generic vs reference data. The one-compartment fit collapses into the k_a ≈ k_e degenerate case analysed in Part E (see §4) |
| Caveats | **Mean** curves, not individual data: averaging subjects with different T_max flattens the peak. The analyte is rhein, not diacerein itself. Diacerein has no "onset" in hours (its effect builds over weeks) and no published C_min, so **we do not compute t₁/t₂ for it**. We have not confirmed that artrodar is the originator product |

**Fit results** (Part G of `pk_project.py`, our LM with a cancellation-free Jacobian):

| Product | Bateman fit | RMSE (µg/mL) | k_e from terminal phase (t ≥ 6 h) | with absorption lag |
|---|---|---|---|---|
| ARTREIL | k_a = k_e = 0.2951, \|k_a − k_e\| ≈ 10⁻⁸ | 0.51 | 0.1305 | k_a = k_e = 0.41, t_lag 0.74 h, RMSE 0.36 |
| artrodar | k_a = k_e = 0.3291, \|k_a − k_e\| ≈ 10⁻⁸ | 0.45 | 0.1290 | k_a = 0.66, k_e = 0.32, t_lag 0.73 h, RMSE 0.30 |

How to read this:
- The fitted k_e is about 2.5 times the true terminal k_e. So k_a ≈ k_e here signals **model misspecification** (lag, flat averaged peak), not a slow-release product.
- The peak of the mean curve (4.0 µg/mL) is about 25% below the published mean of individual C_max (5.4 µg/mL). Averaging subjects flattens the peak.
- The model reproduces the published T_max ordering: 3.39 vs 3.04 h (published 3.11 vs 2.57 h).

### 3.3 Candidate sources (summary statistics only, not yet opened by us)
Use these only if a group needs real T/R ratios, for example for direction H in §4.
- **Glucofine** (Đồng Tháp) vs **Glucophage** (Merck), metformin, 18 subjects. Phan Quỳnh Lan, PhD thesis, Hanoi University of Pharmacy, 2010. https://dulieu.itrithuc.vn:443/media/dataset/2020_08/la10.0784.3.pdf
- **Augclamox** (Hataphar) vs **Augmentin** (GSK), amoxicillin/clavulanate, 36 subjects. Vũ Xuân Hải et al., *Tạp chí Nghiên cứu Y học*, 2026. https://tapchinghiencuuyhoc.vn/index.php/tcncyh/article/download/4746/3405/73206

### 3.4 Considered and not used
- **Ibuprofen BE data (Germany, BMC paper).** It has a clear analgesic threshold, but switching the core drug would mean redoing Parts B–D with 9 days left.
- **Efavirenz complete BE dataset** (*Data in Brief*, 2016, Uruguay). Individual test/reference data, but not Vietnamese, not an NTI drug, and 96 h sampling.
- **VN Pharma / H-Capita case.** These were *counterfeit* drugs, not generics, so using them would blur the message.

---

## 4. Project directions
| | Direction | Data | Status | Owner |
|---|---|---|---|---|
| **Core** | B: five root-finders for t₁, t₂. C: sensitivity of t₁, t₂ over the BE region. D: double root | Theoph | Done | M1 (code), all (Q&A) |
| Extension | A: nonlinear least squares, flip-flop non-uniqueness | Theoph | Done | M1 |
| Extension | E: cancellation when k_a ≈ k_e, `expm1` fix | synthetic | Done | M1 |
| Extension | F: dosing interval τ at steady state (peak ≤ C_tox, trough ≥ C_min) | Theoph | Done | M1 |
| **New** | **B2: Newton convergence regions** (proved), plus a safeguarded Newton with closed-form brackets | Theoph | Done (code). Proof write-up: M2 | M1 / M2 |
| **New** | **C (exact): BE-region extremes** by reduction to 1-D root-finding, replacing the grid scan | Theoph | Done | M1 |
| **New** | **G: Vietnamese data.** Fit Bateman to ARTREIL and artrodar. The flip-flop pair merges on k_a = k_e. Rank-deficient Jacobian, so a cancellation-free Jacobian is needed. Lag model; terminal k_e. Output: fig8 | diacerein_vn | Done | M1 |
| **New** | **H: "calibrated generic".** Real T/R ratios (AUC 101.28%, C_max 98.00%) → solve for F and k_a → implied T_max ratio (diacerein's own fits vs theophylline), t₁, t₂ | Theoph + §3.2 ratios | Done | M1 |
| **New** | **Vietnamese context block on the poster.** Exjade → Duritex switch (2019), cost and procurement, Circular 07/2022 and ASEAN BE rules (*"statistical evaluation of t_max is not required"*), tacrolimus trough data from Military Hospital 103 (links to Part F) | literature | Collected, needs checking | M3 |
| Out of scope | New core drug, population (mixed-effects) PK, two-compartment model, statistical BE test with CIs | | | |

### 4.1 Our own contributions (beyond reusing textbook methods)
All numbers below come from `results.txt`. Full statements and proofs: [report/proofs_body.tex](report/proofs_body.tex) (PDF: `report/proofs.pdf`).

1. **Newton convergence regions (Part B2).**
   - C has its inflection point exactly at **2·T_max**.
   - By Fourier's condition, Newton converges monotonically to t₁ from every t₀ ∈ [0, t₁], and to t₂ from every t₀ ∈ [2T_max, t₂]. Checked: 201/201 starts in each interval.
   - For t₀ > t₂, N(t) = t − f/f′ is decreasing. Every t₀ ≤ 17.86 h (where N = 2T_max) reaches t₂, and no t₀ ≥ 19.53 h (where N = T_max) does. The scan's observed boundary, 19.38 h, lies inside this proven interval (fig3).
2. **Safeguarded Newton with closed-form brackets (Part B2).**
   - The brackets [0, T_max] and [T_max, ln(A/C_min)/k_e] are known exactly. The upper end is within 7·10⁻⁵ h of t₂.
   - From all 3001 starts: 100% reach the intended root, with a median of 3 and a maximum of 8 iterations. Plain Newton: 1% fail and some go to the wrong root.
3. **Exact BE-region extremes (Part C).** We prove three propositions:
   - C_max is increasing in k_a, from 0 to D/(V/F);
   - t₁ decreases in F, and t₂ increases in F;
   - t₁ decreases in k_a (when k_a > k_e).
   
   The extremes then sit on the boundary or at k_a → ∞, which reduces the problem to 1-D root-finding plus golden-section search.
   - 80–125%: **onset shift ∈ (−31.5, +172.2] min, redosing shift ∈ (−208.5, +369.3] min**. The grid had −28.8…+169.7 and −199.8…+368.2. The grid missed that **onset can become instantaneous** (k_a → ∞ is allowed).
   - 90–111.11%: onset (−31.5, +65.5] min, redosing (−120.3, +175.1] min.
   - Monotonicity of t₂ in k_a is only checked numerically (0/41 violations), not proved.
4. **Merging flip-flop minimisers on Vietnamese data (Part G).**
   - With B = D·k_a/(V/F), the model is symmetric in k_a ↔ k_e. For both Vietnamese products, the two flip-flop minimisers merge on k_a = k_e: SSE(δ) − SSE(0) ≈ c·δ², with c = 19.5 and 14.0 (fig8). This is the least-squares analogue of the double root in Part D.
   - At k_a = k_e the Jacobian is exactly rank-deficient: J_ka − J_ke + (V/F)/k_a·J_V/F = 0, and cond(J) ≈ 3·10⁹.
   - We derived a cancellation-free Jacobian. The textbook Jacobian, which divides by (k_a − k_e)², stalls LM on artrodar.
5. **When do the flip-flop minimisers merge? (Part G).** Write C = B·e^(−mt)·sinh(δt)/δ, with δ = (k_a − k_e)/2.
   - C is even in δ, so the diagonal k_a = k_e is always a stationary point.
   - It is a minimum exactly when **c = (B/3)·Σ rᵢ tᵢ³ e^(−m tᵢ) > 0**.
   - Vietnamese data: c = 19.53 and 13.99, so the pair has merged. Theoph: c = −2257.5, so the diagonal is a saddle and the flip-flop pair stays separate. One criterion explains both datasets.
6. **Window asymptotics (Part D).** t₂ − t₁ ≈ 2√(2μ/((1+μ) k_a k_e)), where μ = (C_max − C_min)/C_min. The ratio to the computed width is 1.00000002 at μ = 10⁻⁸.
7. **Calibrated generic (Part H).**
   - From the published ratios we get F = 1.0128 and k_a ratio = 0.7744.
   - Implied T_max ratio with diacerein's own fits: **1.033** (Bateman) / **1.048** (lag), against the published 3.11/2.57 = **1.210**. The AUC/C_max ratios explain only 3–5% of a 21% T_max gap.
   - The theophylline-based value 1.198 is close to 1.210 by coincidence (another drug's r₀). It is **not** a validation.
   - For a theophylline generic with the same ratios: onset +8.8 min, redosing +22 min.

---

## 5. Team split (3 members)
Every member must be able to explain **all** parts for about 1 minute, because the examiners may ask anyone. Each member owns deeper Q&A for the parts listed.

### Member 1: Code, figures, reproducibility
- [x] Add **Part G** to `pk_project.py`, plus fig8. Append its numbers to `results.txt`.
- [x] Part H (calibrated generic).
- [x] Contributions 1–3 in §4.1: Newton regions, safeguarded Newton, exact BE extremes.
- [x] Re-export all figures for print: PNG + vector PDF, larger fonts, Okabe–Ito palette. fig7 now shows Generic C crossing C_tox.
- [x] Clean the repo: `.gitignore`, untrack `__pycache__/`, `requirements.txt`, no absolute path in `results.txt`.
- Code freeze: **4 Dec**. After that, bug fixes only.
- Q&A owner: **A** (least squares, flip-flop, cond(J)²), **E** (cancellation), **G** (Vietnamese fit).

### Member 2: Poster
- Template: LaTeX `tikzposter`/`baposter`, or PowerPoint/Figma. 80 × 120 cm portrait.
- Layout:
  - title;
  - Vietnamese context (about 1/6 of the area);
  - model;
  - B;
  - C (largest block, fig4);
  - D;
  - small boxes for A/E/G and F;
  - conclusion and references.
- One headline sentence per block, in large type.
- Print-check at A3 for readability.
- Proofs are written in `report/proofs_body.tex` (PDF: `report/proofs.pdf`). Check each proof yourself, then turn the key statements (Theorem 3 Newton regions, Theorem 6 safeguarded Newton, Theorem 12 exact extremes, Theorem 15 merging criterion) into short boxed statements on the poster.
- Q&A owner: **B** (convergence orders, Newton basins, Brent), **D** (double root, √ε limit).

### Member 3: Content, sources, presentation
- **Verify every Vietnamese-context claim** against the original source, using the checklist in §7.
- Email the instructor the questions in PROPOSAL §10.
- Cut REPORT.md into poster text: at most 3–4 bullets per block.
- Check all references and the Sauer theorem numbers (1.11–1.13) against our edition.
- Write the talk script: 3-minute and 5-minute versions, plus a list of hard questions with answers.
- Q&A owner: **C** (sensitivity, BE region, no upper limit on k_a), **F** (dosing interval, Generic C toxic peak), Vietnamese context.

## 6. Timeline
| Date | Milestone | Who |
|---|---|---|
| 1–2 Dec | Email the instructor. Start Part G. Choose the poster template. Start source checks | M3, M1, M2, M3 |
| **4 Dec** | Code freeze v2 (Part G and print-ready figures) | M1 |
| 5 Dec | Poster v1 with all text and figures in place | M2 (+ M3 text) |
| 6–7 Dec | Internal review: every number on the poster matches `results.txt`, plus spelling and readability | all |
| 8 Dec | Poster v2. Optional: send to the instructor or a classmate for feedback | M2 |
| **10 Dec** | Submit poster and code | M2 / M1 |
| **14 Dec** | Final digital poster for free printing | M2 |
| 15–17 Dec | Two or three talk rehearsals, mock Q&A | all |
| **18 Dec** | Poster presentation | all |

## 7. Source-verification checklist (M3)
Tick each item only after opening the original source.
- [x] Diacerein Table 3/4 numbers (checked 2026-12-01)
- [ ] Exjade → Duritex switch, HCMC Blood Transfusion & Hematology Hospital, 2019 (Dân trí, Thanh Niên)
- [ ] "30% cap on originator drugs" (Vietnam Social Security, HCMC)
- [ ] About 80% of drugs in public facilities are generics (Deputy Director, Drug Administration of Vietnam, Đại biểu Nhân dân 2025)
- [ ] Originator price up to about 8× a Group 1 generic (VietNamNet)
- [ ] About 45% / about 350 billion VND per year savings estimate (Vietnam Social Security 2025)
- [ ] 5 procurement groups, with Group 3 = proven BE (Circular 40/2025/TT-BYT)
- [ ] Circular 07/2022/TT-BYT: 80–125%, and 90–111.11% for NTI drugs; 26 active ingredients require BE
- [ ] ASEAN BE guideline: "A statistical evaluation of tmax is not required"
- [ ] 2026 amendment: BE disclosure required from 01/11/2028
- [ ] Pharmacist survey: 47.3% agree generics are therapeutically equivalent; 60.2% against substituting NTI drugs
- [ ] Tacrolimus, Military Hospital 103: trough 6.4 → 5.4 ng/mL (p = 0.0012), OR = 0.35. **So far read only from the abstract**
- [ ] Glucofine vs Glucophage: diarrhoea 31.3% vs 15.5%
- [ ] Recalls: Ibucine 400 mg (2019) and meloxicam (2023) for failed dissolution
