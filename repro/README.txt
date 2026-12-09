Supplement S1. Reproducibility materials for the Journal of Statistical Planning and Inference submission, December 2026
Sharp efficiency bounds for common-weight Bayes risk inequalities in Gaussian mixtures

Unpack the archive into a writable directory. The scripts live in repro/.
All data are synthetic. No external data or network requests are needed at run time.
The included JSON files contain the results for this release. To preserve them, make a copy
before rerunning the scripts. Fresh runs replace JSON results and both PDF figures.

Tested with Python 3.13.7 on Windows x86-64, with the versions in requirements.txt.
In a Python 3.13 environment, from the parent directory of repro/ run

    python -m pip install -r repro/requirements.txt
    python repro/run_checks.py

For the optional transport timings, run python repro/run_checks.py --with-timings
or run python repro/scaling.py separately. The default run leaves scaling.json intact.
The main script verifies all eight pairwise and global bounds before exporting
table1_rows.tex. Use this file, Figure_1.pdf and Figure_2.pdf in the LaTeX project.
The standalone source archive already includes these three files.

Do not use python -O. Assertions are part of the checks. Allow about one to two
minutes on a desktop CPU. Machine load, library builds and hardware affect timings.
All data paths are relative to the scripts. If only the journal manuscript is
needed, its separate source archive already contains both figures and needs no Python.

Table 1 and Figure 2
    python repro/enclose.py
    python repro/enclose.py --res 512 --precision 384 --tol 1/1000000 --file fine.json
    python repro/check_continuous.py
    python repro/figures.py
    python repro/export_table.py

enclose.py uses python-flint's Arb balls for the certificates.
The first run uses 320 bits, step 1/128 and absolute tolerance 1/100000.
The second run uses 384 bits, step 1/512 and tolerance 1/1000000.
For each of eight separations the output records outward-rounded bounds, the
rational witness used for the lower bound, terminal interval count, depth and
tail bound. A witness need not maximize the objective. Float conversion only
orders the search queue. The spatial mesh must be refined if the requested
tolerance is below the error from the chord/Jensen integral bounds.
Table 1 uses fine.json and lists delta followed by pair_lower, pair_upper,
lower and upper. The first pair of endpoints bounds the best two-group contrast,
the second bounds the optimum over all contrasts. The contrasts for pairs
(1,2), (1,3) and (2,3) have z = 0, 1 and 5. The objective at 5 is dominated
pointwise by the objective at 1. Hence endpoint evaluations at 0 and 1 suffice
for the pairwise certificate. Only the optimum over all contrasts requires
branch and bound. Figure 2 uses the midpoints of both certified intervals.
The file direct.json reports numerical checks from the original three densities,
including the best of all three pairwise lower bounds and the common-weight
objective computed both by a contrast and by reconstructing the weighting density.
The printed quadrature estimates have no independent certification of their last
digits. The certificate bounds the optimum value. It does not locate a maximizer.

Supplementary transport timing benchmark
    python repro/scaling.py
Designed instances with a rational feasible plan and an exactly tight cut.
The row and column counts are m = 8, 16, 32, 64, 128. The coefficient distances
are integers drawn uniformly from 1,...,20 and divided by 40. The target level
is one before normalization. The seed is 20261209 + m. Quantities W and R0 in
scaling.json are the normalizing mass and the normalized risk. Each timing
includes sparse matrix assembly and the HiGHS call through SciPy, after one
warm-up. Data generation, exact certification and checking the answer are
outside the timed block. Three run times and their median are saved. Timing
values are machine-dependent. The benchmark covers only the transport relaxation.
The general sparsity-constrained optimization problem is outside its scope.

Supplementary finite-spacing diagnostics (uncertified)
    python repro/verify.py
evidence.json contains 28 cases. See cases[3].runs for one example. In each record,
ratio_proxy is the local maximum m_*/R. The full optimum can be larger. analytic_upper
is evaluated in floating point. Recover log10(R) from
(log(R_over_K) + log_K)/log(10). Scaled integration avoids underflow of R itself.
Small tail factors can round to zero. The outer integrations are truncated at
(3H+16) times the largest width beyond the extreme centers.

Other checks
    python repro/transport.py
Exact rational cuts and augmenting-path flows for 320 instances, followed by
independent linear programming and three worked examples. Group indices in
transport.json start at zero. For examples with h=1/2 the labels are h-u and
h+v. The prior masses are row/u and column/v. Seed 20261209.

    python repro/certificates.py
Rational arithmetic for 1,581 constructions with 28,464 columns, including
neutral and surplus vertices. An independent least-load assignment is used.
Finite-distance witnesses employ a rational exponential lower sum.

    python repro/enumerate_masks.py
Finite support enumeration for 26 small parameter combinations, 147,745 patterns,
and verification of the binary split up to 120 groups. These checks are finite.

    python repro/stress.py
Validation of 1,118 Euler layouts and 376 relabellings. The varying-prefix
diagnostic maximizes over all increasing chains on a sampled spatial grid.
For each of 6 group counts, 24 configurations and two orientations are tested.
The 17 points per interval do not bound the continuous supremum. A deterministic
proof appears in the manuscript. Seed 20261209.

    python repro/figures.py
Produces Figure_1.pdf (analytical Gaussian formulas) and Figure_2.pdf
(objectives and bounds) one level above repro/. Running the full suite regenerates
both figures. The point-to-point segments in Figure 2 are guides to the eye.

