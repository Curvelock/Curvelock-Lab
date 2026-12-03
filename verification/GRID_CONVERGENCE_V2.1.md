# Grid-Convergence Note — V2.1

This note replaces the "no sign of flattening" characterization in the V2 `SCIENTIFIC_ISSUES_V2.md`, which was not supported by the actual successive differences. That characterization is withdrawn here, not merely re-worded, and the corrected reading propagates to `SCIENTIFIC_ISSUES_V2.1.md` and `HUMAN_REVIEW_BRIEF_V2.1.md`.

## 1. Original measurements, independently re-executed

The three-point grid sequence (baseline square well, $W_0=0.9$, $a=5$):

| $\Delta r$ | Net capture fraction (archived, Supplemental S1 / R9-V) | Independently re-run in this revision |
|---|---|---|
| 0.05 | $2.3345\times10^{-3}$ | $2.3345\times10^{-3}$ |
| 0.025 | $2.7647\times10^{-3}$ | $2.7647\times10^{-3}$ |
| 0.0125 | $2.8810\times10^{-3}$ | $2.8810\times10^{-3}$ |

These are not merely copied from the archived tables. The frozen solver (`curvature_well_capture_v0.3.py`) and its own published reconstruction of the run configuration were pulled directly from the public `Curvelock/Curvelock-Lab` repository (commit `58677cff92f99238321dbda2904cd237b3b41b70`) and actually re-executed in this session:

```
python3 curvature_well_capture_v0.3.py controls --config baseline.json --out reproduce
```
with `baseline.json` exactly as published in the repository's own README (reconstructed-baseline parameters plus `"controls"` overrides `{"run_id": "t3_dr_0.025", "dr": 0.025}` and `{"run_id": "t3_dr_0.0125", "dr": 0.0125}`). The freshly computed values match the archived values exactly to the precision reported. One incidental finding from this re-run: at $\Delta r=0.05$, this reconstructed config reproduces the **R9-V** campaign's value ($2.3345\times10^{-3}$), not the original author's distinct baseline-run value ($2.357\times10^{-3}$) — which is exactly consistent with, and an independent confirmation of, the ~1% baseline/R9-V difference the manuscript already discloses (Sec. VI.D.1) as a field-evolution/output-cadence effect, not a bug.

## 2. Independent arithmetic

Successive differences:
$$D_1 = f(0.025) - f(0.05) = 2.7647\times10^{-3} - 2.3345\times10^{-3} = 4.302\times10^{-4}$$
$$D_2 = f(0.0125) - f(0.025) = 2.8810\times10^{-3} - 2.7647\times10^{-3} = 1.163\times10^{-4}$$

$$\frac{D_2}{D_1} = 0.2703 \quad (\approx 27\%)$$

Observed order, under a single-leading-power error model $f(h) = f(0) + Ch^p$ and a constant refinement ratio of 2:
$$p_{\rm obs} = \log_2\!\left(\frac{D_1}{D_2}\right) = \log_2(3.700) \approx 1.889$$

Richardson-extrapolated continuum estimate:
$$f(0) \approx f(h/4) + \frac{f(h/4)-f(h/2)}{2^{p_{\rm obs}}-1} = 2.8810\times10^{-3} + \frac{1.163\times10^{-4}}{2.702} \approx 2.924\times10^{-3}$$

This reproduces the Director's provisional figures ($p_{\rm obs}\approx1.89$, $f_{\rm cap}(0)\approx0.002924$) from an independent recalculation, not a copy.

## 3. What this is, and is not, evidence of

**Observed, directly:** H2's 2% threshold is not reached at any of the three tested grid resolutions, and the successive increases are *shrinking* ($D_2/D_1\approx27\%$), not growing or staying flat. The earlier V2 characterization ("no sign of flattening") described a monotonic rise without checking whether the increments themselves were shrinking — they are, substantially.

**Inferred under a convergence model:** the shrinking increments are consistent with an approximately second-order ($p_{\rm obs}\approx1.89$) convergence trend, and extrapolate under that model to a continuum capture fraction around 0.292% — still roughly a factor of 7 below the 2% threshold.

**Not yet established:**
- The true continuum limit. Richardson extrapolation from three points assumes the single-leading-power model holds over this entire range; it is not a measurement of the continuum limit, only a model-dependent projection from it.
- A reliably stable observed order. $p_{\rm obs}$ here comes from exactly one ratio of two successive differences — there is no second, independent estimate of $p_{\rm obs}$ to check against. A fourth data point (Sec. 5 below) is needed before the order itself can be called stable rather than a single point estimate.
- Robustness under an alternative discretization-error model (e.g., a mixed- or lower-order term dominating at some resolutions but not others).

Accordingly: **the manuscript should state that H2 is rejected at every tested resolution, with a convergence trend provisionally consistent with continued rejection in the continuum limit** — not that continuum-limit rejection has been established, and not that the sequence shows no convergence signal at all. Both of the prior framings (the V2 "no sign of flattening" wording, and an unweighted claim that Richardson extrapolation settles the question) overstate what three points can support.

## 4. Numerical checks (do these confound a single-power-law read of $p_{\rm obs}$?)

- **Identical physical initial conditions across resolutions.** Yes — the packet parameters (`r0_packet`, `packet_width`, `amp`, `k0`, `packet_kind`) are fixed in physical units in the config; only `dr` (and the correspondingly derived `dt`) differ between runs.
- **Does the time step change with $\Delta r$?** Yes, by design: the main text states time integration uses "an explicit fourth-order Runge–Kutta scheme with fixed step $\Delta t = C\,\Delta r$" at constant Courant number $C=0.2$. This means the three-point sequence is a *joint* space-time refinement, not a pure spatial-only study. Because the time-stepper is 4th-order while the finite-volume spatial discretization is at most 2nd-order, the temporal truncation error ($O(\Delta t^4)=O(\Delta r^4)$) should be parametrically subdominant to the spatial error ($O(\Delta r^2)$) across this entire range, which is why treating $p_{\rm obs}$ as a proxy for the spatial convergence order is reasonable — but this has not been isolated by an independent fixed-$\Delta r$, varying-$\Delta t$ study, so it remains an assumption, not a proven decomposition.
- **A plausible reason $p_{\rm obs}\approx1.89$ is slightly below a clean 2nd order:** the square-well potential $W(r)$ is discontinuous at $r=a$. Finite-difference/finite-volume schemes commonly show a locally reduced effective convergence order near a discontinuous coefficient, even when the bulk scheme is formally 2nd-order. This is a plausible explanation for the sub-2 observed order, consistent with known general numerical-PDE behavior — it has not been separately verified here (e.g., by rerunning the smooth tanh or sech² profiles at the same three resolutions, which would be the natural follow-up test), and should be read as a plausible account, not a demonstrated cause.
- **Wave-packet representation changes with resolution.** The initial packet is specified in physical units and discretized onto each grid; any resulting resolution-dependence is part of the same overall truncation error already captured by the convergence study, not a separate confound.
- **Initial orthogonalization resolution-sensitivity.** $f_{\rm cap,init}$ (the residual mode-overlap left after orthogonalizing the seed) was $2.988\times10^{-37}$, $3.865\times10^{-36}$, and $1.801\times10^{-36}$ at $\Delta r=0.05$, $0.025$, $0.0125$ respectively — not monotonic, but every value is more than 30 orders of magnitude below the $\varepsilon_{\rm lin}=2\times10^{-3}$ ceiling. Orthogonalization is effective at every tested resolution and is not a source of the observed trend.
- **Absorber / radiation-clearing criteria resolution-consistency.** Budget closure (4.5–5.3$\times10^{-4}$) and maximum conservation error (1.2–5.5$\times10^{-4}$) both stayed comfortably inside the pre-registered gate criteria at every resolution tested in this re-run, with no sign of gate degradation at finer grids.
- **Equivalent physical measurement times.** $t_{\rm end}=400$ (model units) is fixed in the config across all three resolutions; capture fractions are compared at the same physical evolution time in every run.
- **Native-basis projection consistency across resolution** was not re-examined in this pass; that is a separate diagnostic subsystem (the R9-V native-eigenbasis cross-check, Sec. VI.D.1 of the main text) from the baseline/controls solver commands exercised here, and remains covered under `SCIENTIFIC_ISSUES_V2.1.md`'s own entry on that question.

## 5. The additional refinement test ($\Delta r=0.00625$) — completed, and it changes the interpretation

This run completed during this session, using the exact same solver, config structure, and protocol as the other three points:

```
python3 curvature_well_capture_v0.3.py controls --config config_dr00625.json --out reproduce_fine
```
with `config_dr00625.json` identical to the validated `baseline.json` above except for a single `"controls"` entry, `{"run_id": "t3_dr_0.00625", "dr": 0.00625}`. Wall-clock time: approximately 26 minutes (longer than the ~15–20 minute estimate; the scaling with resolution is somewhat worse than the quadratic approximation used for that estimate). All quality gates passed cleanly: `seed_clean=True`, `numerics_valid=True`, `radiation_cleared=True`, `budget_closed=True`, closure residual $5.01\times10^{-4}$, max conservation error $6.13\times10^{-5}$ — both comfortably inside the same criteria met at the other three resolutions. There is no sign of numerical breakdown at this finer grid.

**Result: net capture fraction $= 2.9373\times10^{-3}$ (0.2937%) at $\Delta r=0.00625$.**

This is close to, but measurably above, the pre-run prediction of $f_{\rm cap}\approx0.002912$ (0.2912%) made under the three-point convergence model in the prior version of this section. The discrepancy is small in absolute terms but important for what it reveals about the convergence behavior:

| $\Delta r$ | net $f_{\rm cap}$ | Successive difference | Ratio to prior difference |
|---|---|---|---|
| 0.05 | $2.3345\times10^{-3}$ | — | — |
| 0.025 | $2.7647\times10^{-3}$ | $D_1=4.302\times10^{-4}$ | — |
| 0.0125 | $2.8810\times10^{-3}$ | $D_2=1.163\times10^{-4}$ | $D_2/D_1=0.270$ |
| 0.00625 | $2.9373\times10^{-3}$ | $D_3=5.633\times10^{-5}$ | $D_3/D_2=0.484$ |

**This is the headline finding of the Tier-3 extension: the ratio of successive differences does not stay constant.** A single-leading-power error model predicts a *constant* ratio ($2^{-p}$) at every refinement step. Here it drops from 0.270 (between the first and second refinements) to 0.484 (between the second and third) — equivalently, the locally observed order falls from $p_{\rm obs}\approx1.89$ to a new local estimate
$$p_{\rm obs,\,new} = \log_2(D_2/D_3) = \log_2(2.065) \approx 1.05$$
over the finer half of the tested range. **This is a materially different order estimate, not a small correction**, and it means the three-point Richardson extrapolation in the prior version of this section ($f_{\rm cap}(0)\approx0.00292$) was not a reliable continuum-limit estimate — it was an artifact of fitting a single power law to a range where that model does not actually hold uniformly.

**What this does, and does not, change about the paper's conclusions:**

- **H2 rejection is unaffected and, if anything, more robust than before.** All four tested resolutions — now spanning an 8× range in $\Delta r$ — reject H2 with a comfortable margin: even at the finest grid tested, net capture (0.294%) is still fewer than 1/6.8 of the 2% threshold. Nothing in this new data point suggests H2 might be satisfied at finer resolution.
- **The specific continuum-limit estimate (~0.29%) and the specific second-order convergence claim are both withdrawn.** They were reasonable readings of three points; they are not a reliable reading of four. Re-extrapolating from the three *finest* points (0.025, 0.0125, 0.00625) under the new local order ($p_{\rm obs}\approx1.05$) gives a different estimate, $f_{\rm cap}(0)\approx0.00299$ — close to the old estimate in absolute terms, but arrived at with a contradictory order assumption, which is precisely why neither number should be trusted as "the" continuum-limit value.
- **A plausible (not verified) explanation**: two error sources with different orders — e.g., a second-order bulk spatial truncation term that dominates at coarser $\Delta r$, and a lower-order term (plausibly tied to the well's discontinuity at $r=a$, the coordinate treatment at $r=0$, or the sponge-layer discretization) that becomes relatively more visible as the leading term shrinks faster than it. This is offered as a hypothesis for a future, more targeted test (e.g., repeating this refinement sequence on the smooth tanh or sech² profile, where there is no discontinuity to blame), not as an established cause.

No simulated or invented value was substituted for an actual solver run anywhere in this package; this result is exactly what the solver produced, reported as obtained, including the part that complicated the preceding section's cleaner story.

## 6. Bottom line

The correct statement — replacing both the V2 "no sign of flattening" wording and the preliminary three-point Richardson estimate in the prior draft of this file — is: **H2 is rejected at all four tested resolutions, spanning an 8× range in $\Delta r$, with the measured capture fraction remaining more than 6× below the 2% threshold even at the finest grid tested. Net capture continues to rise as the grid is refined, but the rate of that rise does not follow a single power law across the tested range — the apparent convergence order drops sharply between the coarser and finer halves of the sequence — so no continuum-limit value can be reliably extrapolated from this data, and the convergence question (as opposed to the H2-rejection question, which is solid) remains genuinely open.** A fifth point, or a parallel refinement sequence on a smooth profile to test whether the order anomaly is specific to the discontinuous square well, would be the natural next step; neither was attempted here.
