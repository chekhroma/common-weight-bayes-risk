# Reproducibility code: Sharp efficiency bounds for common-weight Bayes risk inequalities in Gaussian mixtures

Roman Chekhmestruk, Department of Software Engineering, Vinnytsia National Technical University, Ukraine (ORCID [0000-0002-5362-8796](https://orcid.org/0000-0002-5362-8796))

All inputs are synthetic. No external data or network access is required.

## Run

Python 3.13 (tested on Windows x86-64):

    python -m pip install -r repro/requirements.txt
    python repro/run_checks.py

Do not use `python -O`. The full run takes about one minute on a desktop CPU. It regenerates the JSON results, `table1_rows.tex` (Table 1) and `Figure_1.pdf`, `Figure_2.pdf`.

## Contents

| File | Purpose |
|---|---|
| `repro/enclose.py` | Certified Arb interval bounds for the three-group example (Table 1) |
| `repro/check_continuous.py` | Floating-point cross-check of Table 1 |
| `repro/transport.py` | Exact rational flow and cut certificates for 320 transport instances |
| `repro/certificates.py` | Rational checks of the sharp constructions |
| `repro/enumerate_masks.py` | Finite enumeration of small support patterns |
| `repro/stress.py` | Euler layouts and varying-prefix diagnostics |
| `repro/verify.py` | Heterogeneous-width examples (Appendix B) |
| `repro/scaling.py` | Optional transport timings (`run_checks.py --with-timings`) |
| `repro/figures.py`, `repro/export_table.py` | Figures and Table 1 export |
| `repro/*.json` | Results of the reference run |

## License

MIT, see `LICENSE`.

## Related paper

R. Chekhmestruk, *Sharp efficiency bounds for common-weight Bayes risk inequalities in Gaussian mixtures*, manuscript submitted to the Journal of Statistical Planning and Inference, 2026.

## Citation

See `CITATION.cff` (GitHub shows a "Cite this repository" button).
