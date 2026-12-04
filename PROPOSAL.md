# MATH313 Project Proposal: Therapeutic Dosing Windows

**Working title:** Numerical Analysis of Therapeutic Dosing Windows: Root-Finding and Sensitivity Comparison of Brand-Name versus Generic Drug Formulations

---

## 1. Summary
We propose to compute **when an oral drug starts working and when the next dose is due**, and to study how reliable those computations are. Both times are roots of a nonlinear equation with no closed-form solution.

- **Question.** How do five root-finding methods (Sauer Ch. 1) perform on this problem? And how sensitive are the onset and redosing times to the small formulation differences that regulators allow between a brand-name drug and its generics?
- **Real data.**
  - *Core:* the classic `Theoph` dataset, with blood levels of the asthma drug theophylline in 12 patients, 11 samples each over 25 h. We fit the model with nonlinear least squares (Sauer Ch. 4), so the parameters come from real measurements, not invented values.
  - *Vietnamese case:* published mean concentration curves of a Vietnamese generic (ARTREIL, Davipharm) and its reference (artrodar) from a bioequivalence (BE) study in Vietnamese volunteers (Section 4).
- **Vietnamese context.** About 80% of drugs used in Vietnamese public facilities are generics, and hospitals switch products after each tender. Vietnamese law (Circular 07/2022/TT-BYT, following the ASEAN BE guideline) checks AUC and C_max, but states that *t_max needs no statistical evaluation*. So nobody checks when a generic starts working. This is the gap we study (Section 3).
- **Status.** A working Python implementation (about 900 lines) produces Parts A–H. Our own analyses are listed in Section 8.1.

## 2. Medical background in plain words
1. A tablet dissolves in the stomach and gut. The drug passes into the blood, and the liver and kidneys slowly remove it.
2. The drug level in the blood therefore rises, peaks, and falls.
3. The drug only helps while its level is **above a minimum effective level**, and it becomes harmful **above a toxic level**. The band between them is the **therapeutic window**.
4. When a patent expires, other companies sell **generics**: same active ingredient, same dose, but different "filler" ingredients. Fillers change *how fast* and *how much* of the drug gets into the blood.
5. Regulators approve a generic if its **total exposure (AUC)** and **peak level (C_max)** are within 80–125% of the brand. Nobody checks directly *when* the drug starts working or *when* it wears off. Those are the two numbers we compute.
6. This matters most for **narrow-therapeutic-index drugs**, where the effective and toxic levels are close. Theophylline is a standard example.

## 3. Why this matters in Vietnam
1. **A real switch (2019).** After a tender, the HCMC Blood Transfusion and Hematology Hospital moved children with thalassemia from **Exjade** (Novartis, the originator) to **Duritex** (a domestic generic with the same active ingredient, deferasirox).
   - Parents panicked, and some stopped the drug.
   - The hospital explained that health-insurance funds do not cover originator-only treatment.
   - HCMC Social Security stated that hospitals may use at most 30% originator drugs.
2. **Money.**
   - About 80% of drugs in public facilities are generics (Drug Administration of Vietnam).
   - Originator tender prices can reach about 8× a Group 1 generic.
   - Vietnam Social Security (2025) estimated that switching off-patent originators to generics saves about 45%, roughly 350 billion VND per year.
   - In tenders, generics are split into 5 groups. **Group 3 means "proven bioequivalent"**, and the lowest price wins within each group (Circular 40/2025/TT-BYT).
3. **What the rules check.**
   - The Pharmacy Law defines bioavailability as the *rate and extent* of absorption. In our model, **rate ↔ k_a** and **extent ↔ F (AUC)**.
   - Circular 07/2022/TT-BYT applies the ASEAN BE guideline: 90% CIs of AUC and C_max within 80–125%, tightened to 90–111.11% for narrow-therapeutic-index (NTI) drugs.
   - **The gap:** the ASEAN guideline says *"A statistical evaluation of tmax is not required."*
   - Only 26 active ingredients currently require BE. From 01/11/2028, generics on the required list must declare proven BE to stay on the market (2026 amendment).
4. **Trust and clinical evidence.**
   - In a survey of Vietnamese pharmacists, only 47.3% agreed that generics are therapeutically equivalent, and 60.2% opposed substituting NTI drugs.
   - At Military Hospital 103 (241 kidney-transplant patients), switching tacrolimus from originator to generic at the same dose lowered trough levels from 6.4 to 5.4 ng/mL (p = 0.0012). Patients were also less likely to stay in the target range (OR = 0.35). This is exactly the trough condition of our Part F.
   - Dissolution controls absorption rate. The Drug Administration recalled Ibucine 400 mg (2019) and a meloxicam product (2023) for failed dissolution.
5. **We do not use** the VN Pharma / H-Capita case. Those were counterfeit drugs, not generics.

*All claims in this section are being checked against the original sources (README §7). Sources are listed in Section 11.*

## 4. Data
| | `Theoph` (core) | Diacerein, Vietnam (Part G) |
|---|---|---|
| Drug | Theophylline, oral, NTI drug | Diacerein 50 mg capsules (measured as its metabolite rhein) |
| Products | One product (no generic arm) | Test **ARTREIL** (Davipharm, VN) vs reference **artrodar** |
| Subjects | 12 adults, about 4 mg/kg | 14 healthy Vietnamese volunteers, 2-period crossover |
| Data level | **Individual**: 11 samples per person, 0–25 h | **Mean ± SD** at 15 time points, 0–24 h (Table 3 of the paper) |
| Source | Boeckmann, Sheiner & Beal (1994); R `datasets::Theoph` | Nguyen et al. (2017), *Mahidol Univ. J. Pharm. Sci.* 44(1) |
| Thresholds | C_min = 5, C_tox = 20 mg/L (FDA theophylline label, Hospira 2008) | None published, and the effect builds over weeks |
| Used for | A–F: fitting, t₁/t₂, sensitivity, dosing design | G: fitting and numerical degeneracy only (no t₁/t₂) |
| File | `data/theoph.csv` | `data/diacerein_vn.csv` |

- **Generics in Parts C and F remain hypothetical:** the reference with F and k_a scaled within 80–125%. Individual-level data for Vietnamese generics are not public, because BE dossiers go to the regulator and papers report only summaries.
- **Optional Part H** would replace the hypothetical scaling with a *real* T/R ratio pair (from the diacerein study, or from metformin/amoxicillin studies listed in README §3.3).

## 5. Glossary of biomedical terms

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
| Absorption lag time t_lag | Thời gian tiềm tàng hấp thu | Delay before any drug appears in the blood (capsule must open first) | Shifts the Bateman curve: C(t − t_lag); used in Part G |
| Metabolite | Chất chuyển hóa | Substance the body converts the drug into; sometimes the active form (rhein for diacerein) | What is actually measured in the Vietnamese dataset |

## 6. The mathematical problem
- Model: dX_g/dt = −k_a X_g and dX_b/dt = k_a X_g − k_e X_b.
- Solution (Bateman function): **C(t) = (D/(V/F)) · k_a/(k_a − k_e) · (e^(−k_e t) − e^(−k_a t))**
- Equation to solve: **f(t) = C(t) − C_min = 0**.
- Number of roots. C rises strictly up to T_max = ln(k_a/k_e)/(k_a − k_e) and then falls strictly to 0. So:
  - if C_max > C_min, there are exactly two roots, t₁ < T_max < t₂;
  - if C_max = C_min, there is one double root at T_max;
  - otherwise there is no root.
- Neither root has a closed form.

## 7. Numerical methods and link to the course
| Task | Methods | Sauer |
|---|---|---|
| Fit k_a, k_e, V/F to patient data | Linear LS with QR for a starting guess; Gauss–Newton; Levenberg–Marquardt | 4.1, 4.3, 4.5 |
| Find t₁, t₂ | Bisection, fixed-point iteration, Newton (and modified Newton), secant, Brent | 1.1–1.5 |
| Convergence theory to verify | Linear rate S = 1/2 and S = \|g′(r)\|; Newton quadratic (Thm 1.11); linear at a double root (Thm 1.12); modified Newton (Thm 1.13) | 1.2, 1.4 |
| Reliability | Forward/backward error; root sensitivity dt\*/dp = −(∂C/∂p)/C′(t\*); condition numbers | 1.3 |
| Floating point | Loss of significance when k_a ≈ k_e, fixed with `expm1` | 0.4 |

All methods are implemented by us. SciPy is used only to cross-check.

## 8. Experiments and preliminary results
| | Experiment | Preliminary result |
|---|---|---|
| A | Fit the model to the 12 patients | k_a = 1.49 h⁻¹, k_e = 0.080 h⁻¹ (half-life 8.7 h), V/F = 0.48 L/kg. Gauss–Newton fails from a poor start; Levenberg–Marquardt converges. The fit has two equally good solutions (flip-flop). |
| B | Compare 6 methods on t₁, t₂ | t₁ = 31.5 min, t₂ = 8.61 h. To reach 10⁻¹²: Newton 4–5 iterations, secant/Brent 7–8, bisection 37–43. Observed Newton constant 0.0400 vs theory 0.03999. About 1% of plain Newton starts fail, and late starts converge to the *wrong* root. **Our safeguarded Newton** (closed-form brackets) reaches the intended root from 100% of 3001 starts (median 3, max 8 iterations). **Proved convergence regions:** monotone convergence from [0, t₁] and [2T_max, t₂]; the wrong-root boundary lies in [17.86, 19.53] h (observed 19.38 h). |
| C | Sensitivity of t₁, t₂ for generics | **Exact** extremes over the 80–125% region (our reduction to 1-D root-finding): onset shift (−31.5, +172.2] min, redosing shift (−208.5, +369.3] min. Onset can become instantaneous: the rule puts no upper limit on absorption speed, since C_max ratio → 1.18 < 1.25 as k_a → ∞. NTI limits 90–111.11%: (−31.5, +65.5] min and (−120.3, +175.1] min. |
| D | Double root (peak just touches C_min) | Newton slows to ratio 1/2; modified Newton recovers. Accuracy is capped near √ε_mach. A 10⁻⁶ change in F makes the root vanish. |
| E | Cancellation when k_a ≈ k_e | Naive formula error grows to 10⁻³ at k_a − k_e = 10⁻¹⁴; the `expm1` form stays at machine precision. |
| F | Repeated dosing: choose τ | Feasible interval for the reference is 6.8–13.7 h. A bioequivalent fast generic taken every 8 h gives a 20.9 mg/L peak, above the toxic level. |
| G | **Vietnamese data:** fit ARTREIL and artrodar mean curves | The model is symmetric in k_a ↔ k_e, and for both products the two flip-flop minimisers **merge on k_a = k_e** (SSE − SSE₀ ≈ c·δ²): a "double minimum", the least-squares analogue of Part D. There the Jacobian is exactly rank-deficient (cond ≈ 3·10⁹), so we derived a cancellation-free Jacobian. The fitted k_e (0.30–0.33 h⁻¹) is about 2.5× the terminal-phase k_e (0.13 h⁻¹): the one-compartment model is misspecified. A lag model lowers RMSE from 0.45–0.51 to 0.30–0.36 µg/mL. |
| H | Calibrated generic | From the published ratios (AUC 101.28%, C_max 98.00%): F = 1.0128, k_a ratio 0.7744 (root-finding on C_max(k_a)). Implied T_max ratio with diacerein's own fits 1.033/1.048 vs published 1.210 (theophylline-based 1.198 is a coincidence, not a validation). A theophylline generic with these ratios: onset +8.8 min, redosing +22 min. |

### 8.1 Our own contributions
1. **Theorem (Newton regions).** The inflection point of C is at exactly 2·T_max. Newton converges monotonically to t₁ from [0, t₁] and to t₂ from [2T_max, t₂]. We also give explicit bounds on the wrong-root basin.
2. **Safeguarded Newton** with closed-form brackets [0, T_max] and [T_max, ln(A/C_min)/k_e]: always convergent, and quadratic near the root.
3. **Propositions 1–3** (C_max increasing in k_a; t₁ and t₂ monotone in F; t₁ decreasing in k_a). They turn the 2-D bioequivalence scan into 1-D root-finding and give exact extremes.
4. **Merging flip-flop minimisers** and an exactly rank-deficient Jacobian on real Vietnamese data, with a cancellation-free Jacobian.
5. **Inverse problem:** the generic's (F, k_a) from published T/R ratios; shows the ratios explain only ~3–5% of the observed 21% T_max difference.

## 9. Scope, deliverables, team and timeline
- **Core (must have):** Parts B, C, D. This is root-finding and conditioning (Ch. 1).
- **Extensions (done):** A (nonlinear least squares, Ch. 4), E (Ch. 0), F (dosing design).
- **New (in progress):** G (Vietnamese data) and the Vietnamese-context block on the poster.
- **Stretch:** H, only if it is finished by 5 Dec.
- **Out of scope:** a new core drug, population PK, a two-compartment model, a full statistical BE test.
- **Deliverables:** an 80 × 120 cm portrait poster, plus Python code with run instructions. A short report is optional.

**Team roles.** Every member can present every part. The owner handles deeper questions.

| Member | Responsibility | Q&A owner |
|---|---|---|
| M1: Code and figures | Parts G, H, B2 and exact C; print-ready vector figures; repo clean-up; code freeze 4 Dec | A, E, G |
| M2: Poster | Template, layout, Vietnamese-context block, readability check, submission | B, D |
| M3: Content and sources | Verify Section 3 sources, contact the instructor, poster text, references, talk script | C, F, Vietnam context |

| Date | Milestone |
|---|---|
| 17 Nov | Topic approved; scope agreed |
| 24 Nov | Parts A–F code and figures done |
| 1 Dec | Vietnamese data and context added; roles reassigned |
| 4 Dec | Code freeze v2 (Part G, print figures) |
| 5 Dec | Poster v1 |
| 6–8 Dec | Internal review, poster v2 |
| 10 Dec | Poster and code submitted |
| 14 Dec | Final digital poster for free printing |
| 18 Dec | Poster presentation |

## 10. Questions for the instructor
1. Is the scope right? We keep B–D as the core, A/E/F as small boxes, and add G (Vietnamese data) plus a Vietnamese-context block. Is that too much for one poster?
2. Is it acceptable that the generics in Parts C and F are *hypothetical* (reference parameters scaled within 80–125%)? Real per-product generic data are not public in Vietnam.
3. Is it acceptable to combine two drugs: theophylline for the root-finding questions (it has published thresholds) and diacerein only as a Vietnamese fitting case (it has no onset threshold)?
4. Which deadline applies to the poster and code: 10 Dec or 14 Dec? The project sheet lists both.

## 11. Key references
- Sauer, T. (2018). *Numerical analysis* (3rd ed.). Pearson.
- Boeckmann, A. J., Sheiner, L. B., & Beal, S. L. (1994). *NONMEM users guide: Part V*. University of California, San Francisco. (`Theoph` data, R package `datasets`.)
- Bateman, H. (1910). The solution of a system of differential equations occurring in the theory of radioactive transformations. *Proceedings of the Cambridge Philosophical Society, 15*, 423–427.
- Dost, F. H. (1953). *Der Blutspiegel*. Thieme.
- Davit, B. M., et al. (2009). Comparing generic and innovator drugs: A review of 12 years of bioequivalence data from the United States Food and Drug Administration. *Annals of Pharmacotherapy, 43*(10), 1583–1597.
- European Medicines Agency (2010). *Guideline on the investigation of bioequivalence* (CPMP/EWP/QWP/1401/98 Rev. 1).
- Nguyen, G. T. H., et al. (2017). Bioequivalence study of diacerein 50 mg capsules in healthy Vietnamese volunteers. *Mahidol University Journal of Pharmaceutical Sciences, 44*(1). https://pharmacy.mahidol.ac.th/journal/_files/2017-44-1_3.pdf
- ASEAN (2015). *ASEAN guideline for the conduct of bioequivalence studies.* https://nmrr.gov.my/documents/1891f844-265f-432e-909b-a5cf1a6b687b/download
- Bộ Y tế (2022). *Thông tư 07/2022/TT-BYT* quy định thuốc phải thử tương đương sinh học. https://caselaw.vn/van-ban-phap-luat/413131-thong-tu-so-07-2022-tt-byt-ngay-05-09-2022-cua-bo-truong-bo-y-te-quy-dinh-thuoc-phai-thu-tuong-duong-sinh-hoc-va-cac-yeu-cau-doi-voi-ho-so-bao-cao-so-lieu-nghien-cuu-tuong-duong-sinh-hoc-trong-dang-ky-luu-hanh-thuoc-tai-viet-nam
- Bộ Y tế (2025). *Thông tư 40/2025/TT-BYT* về đấu thầu thuốc. https://vnras.com/wp-content/uploads/2025/10/40-2025-TT-BYT.pdf
- Bộ Y tế (2026). Thông tư sửa đổi (BE disclosure from 01/11/2028). https://datafiles.chinhphu.vn/cpp/files/vbpq/2026/11/44-byt.signed.pdf
- Luật Dược (văn bản hợp nhất 2026). https://datafiles.chinhphu.vn/cpp/files/vbpq/2026/3/76-vbhn-vpqh.pdf
- Dân trí (2019). Bệnh nhân bất ngờ bị đổi thuốc (Exjade → Duritex). https://dantri.com.vn/suc-khoe/benh-nhan-bat-ngo-bi-doi-thuoc-nhieu-than-nhan-soc-20190403223143587.htm
- Thanh Niên (2019). Bệnh nhân phản ứng vì bệnh viện đổi thuốc. https://thanhnien.vn/benh-nhan-phan-ung-vi-benh-vien-doi-thuoc-post842130.html
- Đại biểu Nhân dân (2025). Phát triển thuốc generic chất lượng cao để giảm chi phí điều trị. https://daibieunhandan.vn/phat-trien-thuoc-generic-chat-luong-cao-de-giam-chi-phi-dieu-tri-10394519.html
- Đại biểu Nhân dân (2025). Chính sách thông thoáng để phát triển thuốc generic. https://daibieunhandan.vn/chinh-sach-thong-thoang-de-phat-trien-thuoc-generic-10394502.html
- VietNamNet. Có thuốc biệt dược đắt gấp 8 lần thuốc nhóm 1. https://vietnamnet.vn/co-thuoc-biet-duoc-dat-gap-8-lan-thuoc-nhom-1-369651.html
- Pharmacist survey on generic substitution in Vietnam. https://www.redalyc.org/journal/4960/496055772001/html
- Tacrolimus originator-to-generic switch, Military Hospital 103. *Tạp chí Y Dược lâm sàng 108.* https://tcydls108.benhvien108.vn/index.php/YDLS/article/download/1956/1708/
- Phan Quỳnh Lan (2010). PhD thesis (Glucofine vs Glucophage), Hanoi University of Pharmacy. https://dulieu.itrithuc.vn:443/media/dataset/2020_08/la10.0784.3.pdf
- Vũ Xuân Hải et al. (2026). BE of Augclamox vs Augmentin. *Tạp chí Nghiên cứu Y học.* https://tapchinghiencuuyhoc.vn/index.php/tcncyh/article/download/4746/3405/73206
