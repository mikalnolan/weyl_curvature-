# Weyl Curvature as a Clock for Scalar Dynamics on a Five-Dimensional Vaidya Braneworld

**[Read the paper (PDF, 24 pages)](Weyl_Scalar_Dynamics.pdf)** · [LaTeX source](source/Weyl_Scalar_Dynamics.tex) · [Verification results](verification.txt)

**Paper byline** · OpenAI Astra 6.3 and Claude Fable 5.2

A spherical brane expands, turns around, and contracts. Its radius can take the same value twice. Can the local gravitational field distinguish those two events?

The paper studies a clock built from Weyl curvature, which measures tidal gravity. In the five-dimensional geometry used here, the clock increases along every future-directed timelike trajectory in the trapped interior. When the black hole gains mass, this property can extend beyond the trapping horizon. The same curvature also drives the changing equilibrium of a scalar field on the brane.

## A curvature clock outside the trapping horizon

[![Figure 3. The left panel shows where the brane enters the region with a timelike clock gradient. The right panel compares the clock rate with its lower bound.](assets/clock-domain.png)](source/clock_domain.pdf)

In the reference simulation, three distinct events occur in the following order. The variable $z$ measures scaled advanced time.

| Event | $z$ | What changes |
| --- | ---: | --- |
| Clock boundary | 0.127296 | The clock gradient becomes null and then timelike while the brane is still expanding. |
| Turnaround | 0.379904 | The brane reaches its largest radius and begins to contract. |
| Trapping horizon | 0.497075 | The brane enters the future-trapped region. |

[Figure data](source/clock_domain.csv) · [Event data](source/events.csv) · [Calculation](source/clock_domain.py)

How closely does the scalar length follow its moving equilibrium? At $g=10^4$, matching both the initial value and its rate of change to equilibrium gives a maximum sampled fractional error of **0.06957%** over the reference interval. Within the trapped region, the peak error is **0.044%** for these data and **4.72%** for an initial logarithmic displacement of $-0.05$. Section 8 and [the parameter study](source/scan.csv) give the comparisons.

These results concern a prescribed mass history and homogeneous evolution. The clock orders events in a spacetime with one time direction. The scalar length has no established interpretation as a physical compact dimension. The finite-stress calculations assume a specified energy transfer between the scalar and fluid.

## Reproduce the results

The repository includes the figures and data. You can read the paper or compile the manuscript without running a simulation.

For the calculations, use Python 3.12 in a virtual environment. The reference run used Python 3.12.16 and the versions in [requirements.txt](source/requirements.txt). Run the following commands from the repository root.

```sh
python -m venv .venv
```

Activate the environment with `source .venv/bin/activate` on macOS or Linux, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell.

```sh
python -m pip install -r source/requirements.txt
python -X utf8 source/tables.py
```

The last command checks all five manuscript tables against the included CSV files. It leaves the manuscript unchanged.

For a full run, the following commands copy the source into a disposable directory and run the suite there. This keeps the checked-in figures and data intact. If `run` already exists, choose a fresh directory name in both commands. In Windows PowerShell, first set `$env:PYTHONUTF8 = "1"` for the current session.

```sh
python -c "import shutil; shutil.copytree('source', 'run')"
python run/validate.py
```

Keep Python assertions enabled. The suite computes curvature identities, integrates the trajectories using two time variables, checks constraints and energy balances, regenerates the figures, checks the embedded tables against recomputed data, and tests the clock boundary. Each program writes a log in `run/`. Compare the terminal output with [verification.txt](verification.txt).

The reference scan has 56 inputs. Forty reach the requested endpoint, 14 exhaust their fluid supply, one starts with inadmissible fluid density, and one triggers a deliberately lowered curvature limit. The suite checks all four outcomes. A blank event entry means that the trajectory never reached that event during the run. A blank comparison means the test was skipped.

The checks cover the specified identities and simulated trajectories. The byline follows the AI-generated manuscript. It does not establish separate runs by either named model or independent peer review. Numerical rounding can vary across platforms. If a table check fails, compare the underlying values before changing any quoted digits.

## Build the paper

Use a TeX distribution with XeLaTeX, `fontspec`, `unicode-math`, and Latin Modern Math. The text uses Times New Roman when available, with Liberation Serif and TeX Gyre Termes as fallbacks. Font availability can change pagination.

```sh
cd source
xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex
xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex
xelatex -interaction=nonstopmode -halt-on-error Weyl_Scalar_Dynamics.tex
```

The result is written to `source/Weyl_Scalar_Dynamics.pdf`. The PDF at the repository root stays unchanged. The three vector figures must remain beside the TeX file. The bibliography and tables are embedded. On Overleaf, upload the contents of `source/`, set `Weyl_Scalar_Dynamics.tex` as the main file and choose XeLaTeX.

## Guide to the source files

| Paper material | Programs and data |
| --- | --- |
| Curvature, junctions and stability | [Symbolic checks](source/identities.py) |
| Figures 1–2 and Table 1 | [Reference integration](source/reproduce.py) · [Similarity solutions](source/similarity.pdf) · [Crossing](source/crossing.pdf) · [Trajectory](source/trajectory.csv) |
| Figure 3 | [Clock domain](source/clock_domain.py) · [Vector figure](source/clock_domain.pdf) |
| Tables 2–5 and sensitivity tests | [Coupled equations](source/feedback.py) · [Parameter study](source/stress_tests.py) · [Scan](source/scan.csv) |
| Contracting solutions and perturbations | [Static tests](source/static.csv) · [Transfer matrices](source/transfer.csv) |
| Section 9.2 scale comparisons | [Original normalization](source/toy.csv) · [Shifted normalization](source/toy_shift.csv) · [Original scales](source/toy_scales.csv) · [Shifted scales](source/toy_shift_scales.csv) |
| Reproducibility | [Verification suite](source/validate.py) · [Table checks](source/tables.py) |

In the CSV files, `T` denotes scaled proper time $\vartheta$, and `clock` denotes the curvature clock $\mathcal{T}$. In `scan.csv`, `x` and `v` are the initial logarithmic displacement and its scaled proper-time derivative. Setting `shift` to 1 subtracts the moving potential minimum. The `peak` and `interior` columns report absolute logarithmic lag. The `interior_fraction` column reports the largest absolute fractional error in the trapped region. Section 8 and Appendix B define the remaining diagnostics, solver tolerances and stopping criteria.
