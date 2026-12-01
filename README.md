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
.venv/bin/pip install numpy scipy matplotlib
.venv/bin/python pk_project.py
```
The run takes about 5 seconds and writes:
- `results.txt`: every number quoted in the report and poster;
- `figures/fig1 ... fig7`: all plots.

## 2. Files
| File | Contents |
|---|---|
| `rootfinders.py` | Our own bisection, fixed-point iteration, Newton (and modified Newton), secant and Brent, plus error and order-of-convergence helpers |
| `pk_project.py` | Model, data fitting and experiments A–F (Part G planned, see §4) |
| `data/theoph.csv` | Core dataset (see §3.1) |
| `data/diacerein_vn.csv` | Vietnamese bioequivalence data, mean curves (see §3.2) |
| `PROPOSAL.md`, `PROPOSAL_MATH313.tex/.docx` | Proposal (the `.md` is the current version) |
| `REPORT.md` | Written results for Parts A–F |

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
| Why we use it | Individual-level real data, plus a drug with published thresholds (C_min = 5 mg/L, C_tox = 20 mg/L). That makes t₁ and t₂ clinically meaningful |
| Caveats | Brand-name product only, with no generic arm. Some subjects have C(0) > 0 (e.g. subject 1: 0.74 mg/L), while the model assumes C(0) = 0. Old data (1994) |

**Generics in Parts C and F are hypothetical.** They are the fitted reference with F and k_a scaled within the legal 80–125% limits. Real per-product generic data are not public, in Vietnam or elsewhere: bioequivalence (BE) dossiers are submitted to the regulator, and journal papers usually report only summary statistics.

### 3.2 Vietnamese dataset: diacerein (ARTREIL vs artrodar). Used for Part G (planned)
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

**Preliminary fit** (scratch script, not yet in `pk_project.py`):

| Product | Bateman fit | RMSE (µg/mL) | k_e from terminal phase (t ≥ 6 h) | with absorption lag |
|---|---|---|---|---|
| ARTREIL | k_a = k_e = 0.295, \|k_a − k_e\| ≈ 5·10⁻⁶ | 0.51 | 0.130 | t_lag ≈ 0.74 h, RMSE 0.36 |
| artrodar | k_a = k_e = 0.329, \|k_a − k_e\| ≈ 2·10⁻⁶ | 0.45 | 0.129 | t_lag ≈ 0.73 h, RMSE 0.30 |

How to read this: the fitted k_e is about 2.5 times the true terminal k_e. So k_a ≈ k_e here signals **model misspecification** (lag, flat peak), not a slow-release product.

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
| **New** | **G: Vietnamese data.** Fit Bateman to ARTREIL and artrodar. Show collapse to k_a ≈ k_e. Compare naive vs `expm1` evaluation at the fitted parameters. Add a lag-time model. Compare terminal k_e. Output: fig8 | diacerein_vn | Preliminary | M1 |
| **New** | **Vietnamese context block on the poster.** Exjade → Duritex switch (2019), cost and procurement, Circular 07/2022 and ASEAN BE rules (*"statistical evaluation of t_max is not required"*), tacrolimus trough data from Military Hospital 103 (links to Part F) | literature | Collected, needs checking | M3 |
| Stretch | **H: "calibrated generic".** Take real T/R ratios (e.g. AUC 101.3%, C_max 98.0% from §3.2). Solve for F from AUC, and for k_a from C_max(k_a) = target, which is one more root-finding problem. Check the predicted T_max ratio against the published one (3.11/2.57 = 1.21). Then compute t₁, t₂ for this generic on the Theoph reference | Theoph + §3.2 ratios | Only if done by 5 Dec | M1 |
| Out of scope | New core drug, population (mixed-effects) PK, two-compartment model, statistical BE test with CIs | | | |

---

## 5. Team split (3 members)
Every member must be able to explain **all** parts for about 1 minute, because the examiners may ask anyone. Each member owns deeper Q&A for the parts listed.

### Member 1: Code, figures, reproducibility
- Add **Part G** to `pk_project.py`, plus fig8. Append its numbers to `results.txt`.
- Stretch: Part H, only if it is done by 5 Dec.
- Re-export all figures for print: vector PDF, fonts ≥ 24 pt at poster size, one consistent colour scheme.
- Clean the repo: add `__pycache__/` to `.gitignore`, add `requirements.txt`, remove the absolute path from `results.txt`.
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
