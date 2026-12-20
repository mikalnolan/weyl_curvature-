# Response to the review of the Weyl braneworld paper

**Decision.** Revise the exposition and extend the analysis. The critique identifies legitimate limits on what can be inferred from the model. It reports no failed derivation or numerical mismatch. The strongest suggestion led to a calculation of the region outside the trapping horizon where the curvature clock has timelike gradient. The new Figure 3 shows when the reference brane enters that region.

**Verification.** The 22-page PDF in the review matches the saved source PDF by SHA-256. I reran the supplied Appendix B code and obtained 187 passes and zero mismatches. I also reran Appendix D and confirmed the five-dimensional curvature contractions. The supplied numerical code checks a mixture of rounded values, inequalities and qualitative outcomes against reference values embedded in the script. Those checks do not constitute an exhaustive proof of the equations. The paper's own verification suite, including all 56 input cases and five data-generated tables, passed separately. Section numbers below refer to the new paper unless explicitly marked otherwise.

## Scientific findings

**F1. Authorship — editorial concern.** The two requested names remain the only byline. The review raises a question of attribution and responsibility that a venue may regulate. No venue was specified, no submission was made and no human authorship was inferred. The byline itself does not verify which systems ran which calculations.

**F2. Earlier framing — scope already narrowed.** The manuscript studies scalar dynamics. It does not claim a physical compactification or a universally attracting tracking mechanism. A small deviation in one integration and attraction of an entire dynamical system are different claims. The equilibrium in Proposition 4 generally has a nonzero fractional lag. Proposition 5 concerns a specific prescribed transfer law. The earlier filenames and any public copies were left untouched.

**F3. Clock — accepted and extended.** Decreasing radius already orders events in the future-trapped interior. Section 3.2 now proves the rate formula for arbitrary timelike observers, including angular motion. Section 3.3 gives the exterior criterion $0<F<r\mu'/(2\mu)$. For zero tension, put $c=r/R_h$ and $\zeta=R_h\mu'/(2\mu)$. The function $(1-c^{-2})/c$ has a maximum $2/(3\sqrt3)$. For positive $\zeta$ below this value there are two exterior intervals in the parent solution. At the maximum the gradient is null at one exterior radius. Above it the full exterior on that slice qualifies. The review's near-horizon example is correct, but the region need not be thin or connected. The doubled geometry may excise portions of the parent solution.

The reference brane reaches the null-gradient boundary at $z=0.127296$, turns at $0.379904$ and crosses the trapping horizon at $0.497075$. A positive clock rate along the brane can still occur when the gradient fails to be timelike. See Section 6.3 and Figure 3.

**F4. Tension and curvature — accepted with corrections.** The main examples have zero tension and zero bulk cosmological constant. Calling their bulk flat is incorrect. Its Riemann square is $72\mu^2/r^8>0$ at finite radius. Also, $2k/P=2\bar k/\bar P$ measures the relative matter correction. The proposed comparison between $k$ and $sP$ is dimensionally inconsistent when $P$ denotes the paper's dimensional variable. The linear scaling of $|H|$ with density requires the remaining curvature and Weyl terms to be negligible. Sections 5.1 and 6.4 state the limits. The paper makes no claim of four-dimensional gravitational localization.

**F5. Real domain — accepted with qualifications.** The combined clock and differentiable coupling require positive Weyl square. At zero the square root is continuous from the positive side but its derivative is singular, and the log clock fails. Section 4.1 supplies a five-dimensional algebraic example with Weyl square $-16$ and discusses loss of the minimum as the mass vanishes. Positivity can persist under sufficiently small smooth perturbations on a compact region with a positive lower bound. Thus the domain restriction alone does not preclude all inhomogeneous perturbation theory. Section 3.2 derives the relation $E_{\tau\tau}=-3D$ for this background.

**F6. Energy exchange — accepted.** Proposition 5 and the captions of Tables 2–5 now identify the prescribed transfer law where it applies. Table 3 separates its finite-stress column from the probe columns. The model is internally conserved under this choice. It does not follow from varying the curvature-dependent probe action with respect to the bulk metric.

**F7. Response parameter — accepted as a qualification.** The abstract and conclusions state the role of a large response parameter and matched initial data. The illustrative micrometre assumptions give a very different scale. The experiments do not prove a universal stiffness threshold. Accuracy depends on the trajectory, initialization, tolerance and observation interval.

**F8. Duration — accepted.** Section 6.2 gives the interior duration $\Delta\vartheta=0.046974$ and the clock readings $0.078464$ and $0.130002$. The quoted peak fractional error of $0.06957\%$ concerns grid values for the full matched reference run. Neither this number nor the interior error proves long-time stability.

**F9. Growth law — confirmed.** Mass histories remain prescribed. The calculation stops at the first relevant boundary, including fluid depletion. No emission law was added.

**F10. Horizon terminology — accepted.** The abstract, Section 6 and the discussion consistently identify the future trapping horizon. Determining a global event horizon would require additional information about the spacetime's future.

## Notation and presentation

| Item | Resolution |
| --- | --- |
| N1 | Cancelled the common positive factor $\bar D$ in the work-to-flux ratio for the exponential example. |
| N2 | Corrected the cross-reference for $W_0$ to the line where it is defined, now equation (47). |
| N3 | Reserved $X$ for the curvature clock and used $\varrho$ for the square-root variable in the proof of Proposition 5. |
| N4 | Used $\vartheta=s(\tau-\tau_0)$ for scaled proper time in all equations, labels and tables. In the data and software, T continues to denote this same quantity for compatibility. |

No physical compactification, covariant completion, originality claim or general stability result is inferred from these checks.
