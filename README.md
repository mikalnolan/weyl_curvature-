# Weyl Curvature as a Clock for Scalar Dynamics on a Five-Dimensional Vaidya Braneworld

## Typeset the article

Extract the ZIP and keep Weyl_Scalar_Dynamics.tex, similarity.pdf, crossing.pdf and clock_domain.pdf together. Compile with XeLaTeX at least twice, repeating until references settle. All five tables and the bibliography are embedded. Python is unnecessary for typesetting.

    xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex
    xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex
    xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex

On Overleaf, choose XeLaTeX and set Weyl_Scalar_Dynamics.tex as the main document. The source prefers Times New Roman when installed. It falls back to Liberation Serif, then TeX Gyre Termes. The supplied PDF uses 12-point Liberation Serif with Latin Modern Math. The three vector figures use Liberation Serif and STIX math. Page breaks can vary with fonts. The requested byline is reproduced as supplied. It does not document separate execution by either named model.

## Run the verification suite

Work in a fresh copy. The suite rewrites data, figures and program logs in that directory. Python 3.12.16 and the direct dependencies pinned in requirements.txt were used. Assertions must be enabled.

    python -m pip install -r requirements.txt
    python validate.py > verification.txt

The suite computes tensor identities, evolves the reference and alternative systems, compares solvers and checks the embedded tables against regenerated rows. The reference logs are verification.txt, identities.txt, reproduce.txt, feedback.txt, clock_domain.txt, stress_tests.txt and tables.txt. A failed assertion or solver failure exits the suite. The table comparison is intentionally sensitive to rounding. If a platform changes the final quoted digits, compare the underlying values before using python tables.py --update in a copy to regenerate the marked blocks. No program changes the manuscript unless that option is passed.

## From files to results

| Files | Purpose |
| --- | --- |
| identities.py | Direct curvature calculations in five and six dimensions, junction and constraint checks, linear stability, polynomial obstruction, potential and work identities |
| reproduce.py, events.csv, trajectory.csv | Figures 1 and 2, Table 1, reference events and 1,201 grid values. The three probe solutions share a geometry and have separate stresses. |
| clock_domain.py, clock_domain.csv | Figure 3 and the boundary where the clock gradient becomes timelike. The three event rows supplement the original 1,201-point grid. The lower bound is left blank where the square root would not be real. |
| feedback.py | Advanced-time evolution of geometry and proper-time evolution of matter with termination events. A standalone run checks five stress amplitudes. |
| stress_tests.py, scan.csv | Tables 2–5, 56 input rows with controls, failures, refinement results, finite-interval errors, minimum densities and event coordinates |
| static.csv | Twelve static contractions, normalized transfer matrices, singular values and determinant checks |
| transfer.csv | Matrices at the reference crossing coordinate and at the fixed endpoint, with a centered-difference comparison at the endpoint |
| toy.csv, toy_shift.csv | 4,801 time samples of each normalization for the dimensional example. The two files ending in scales.csv summarize scale ranges. |
| tables.py, validate.py | Table construction and automated checks |
| Critique_Response.md, CHANGELOG.md | Scientific decisions and concise changes, separate from the article |

## Review checks

The review_checks directory contains copies of the two Python programs extracted from the supplied review, together with their outputs. They compare against the previous paper and use its equation numbers and notation. They do not parse the current PDF. Run python numerical_review.py and python curvature_review.py inside that directory to repeat those comparisons. The main verification suite is independent of these two review programs.

## Conventions and stopping rules

In scan.csv, k is k/s, x is initial logarithmic lag, v is its derivative in rescaled proper time, beta changes the mass history and shift=1 subtracts the moving potential minimum. The CSV column T and the Python variable T represent the manuscript’s scaled proper time ϑ. The variables z and T measure advanced and proper time in units of the chosen inverse growth rate. The clock is a distinct logarithm of curvature. Each case keeps initial radius, radial velocity and bulk mass fixed and recomputes the fluid. Changing k also changes the required total density. The simultaneous fluid and branch boundary at zero tension and zero scalar stress is classified as fluid depletion.

A blank event or interior value means the run did not reach that event or region. A blank comparison indicates that test was not applied. Terminal rows include the limiting endpoint. Values of order machine roundoff at a fluid zero are numerical residuals. The maximum scalar-to-total ratio omits samples where the denominator is at or below 1e-14. The guard run tests the stop at a deliberately lowered curvature threshold. The caps are numerical limits with no inferred ultraviolet significance.

The peak and interior columns use endpoints and extrema bracketed on the finer grid. Grid-only maxima are also included. Fractional error is exp(chi) minus one. Velocity columns are relative derivatives in T. The transfer matrices use the state norms specified in Sections 4.5 and 8.1. Their singular values depend on that choice. The moving coefficient and the fluid prescription remain model inputs.

## Reproducibility scope

The revised computation was run in a fresh directory extracted from the previous source archive. The original archive is unchanged. The nine pre-existing CSV files were reproduced byte for byte. The new tenth file records the clock-domain calculation. Font choices, metadata and floating-point rounding may differ elsewhere. The checks concern specified identities and trajectories and provide no independent peer review, full stability theorem or proof of a microscopic theory.
