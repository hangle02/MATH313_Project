# MATH313 Project: Therapeutic Dosing Windows (code)

## How to run
```bash
cd MATH313_Project
python3 -m venv .venv
.venv/bin/pip install numpy scipy matplotlib
.venv/bin/python pk_project.py
```
Runtime is under one minute. The script writes:
- `results.txt`: every number quoted in the report and poster
- `figures/fig1 ... fig7`: all plots

## Files
| File | Contents |
|---|---|
| `rootfinders.py` | Our own implementations of bisection, fixed-point iteration, Newton (and modified Newton), secant and Brent, plus error and order-of-convergence helpers |
| `pk_project.py` | Model, data fitting and experiments A–F (see `REPORT.md`) |
| `data/theoph.csv` | R dataset `Theoph` (Boeckmann, Sheiner & Beal, 1994). It was exported with `Rscript -e 'write.csv(datasets::Theoph, "data/theoph.csv", row.names=FALSE)'` |

SciPy is used only to cross-check our own code (`least_squares` and `brentq`). All the methods we compare are implemented by hand.
