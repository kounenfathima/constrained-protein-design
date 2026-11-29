# Claim ledger

One row per claim this repository makes, what supports it, and what would
change it. The point is to separate **what was measured** from **what was
inferred**, because the README's prose cannot make that distinction visible on
its own — and the one time it blurred it, the blur survived three commits.

A claim earns **established** only if a stated interval or test excludes the
null it is being read against. A claim with a sensible point estimate and an
interval that includes zero is **suggestive**, and must be written up that way.
An inference from a measured result to an unmeasured regime is **inferred**,
however reasonable.

`reported_numbers.json` plus `tests/test_reported_numbers.py` enforce the
numbers. This file carries the thing a test cannot check: whether the strength
of the wording matches the strength of the evidence.

This file starts with the order-2 epistasis analysis, which is where the
distinction first cost something. Other claims can be added in the same format;
nothing here requires a wider reorganisation.

---

## Order-2 interaction residual of the additive oracle

Source: `experiments/epistasis.py`, `experiments/epistasis_ci.py`.
Intervals are percentile bootstrap, resampling **positions** — the conservative
scheme, chosen because the prediction for a double is the sum of two measured
singles, so rows are not independent.

| # | Claim | Status | Evidence | What would move it |
|---|---|---|---|---|
| E1 | The additive oracle's order-2 error splits into a part that preserves design order and a part that reorders designs. | **established** (by construction) | Isotonic fit assumes only monotonicity; `tests/test_epistasis.py::test_global_epistasis_is_absorbed_not_counted` shows a strong sigmoid applied to additive energies yields ~0 interaction residual. | A non-monotone energy→fitness relation would break the premise. Nothing here tests for one. |
| E2 | GRB2-SH3 binding carries an interaction residual distinguishable from zero. | **established** | 0.290 of fitness variance, 95% CI [0.185, 0.386], excludes zero under the position-clustered scheme. | A larger or less incomplete double-mutant library; a different noise model for the published standard errors. |
| E3 | GB1 binding carries an interaction residual distinguishable from zero. | **established** | 0.081, 95% CI [0.038, 0.131] over 382,753 doubles. | Same as E2. |
| E4 | PSD95-PDZ3 binding carries an interaction residual. | **suggestive only** | Point estimate 0.106, but 95% CI [0.000, 0.257] includes zero. 5,014 doubles over 84 positions is thin. | More doubles for this domain. **The first write-up of this analysis called this one detected. It is not.** |
| E5 | The folding constraint is modelled better than the binding objective. | **established on GRB2-SH3; suggestive on PSD95-PDZ3; untestable on GB1** | Paired bootstrap, one shared resample of positions per replicate: GRB2-SH3 difference +0.275, CI [+0.155, +0.376], excludes zero. PSD95-PDZ3 +0.106, CI [0.000, 0.253], P(>0)=0.958. GB1 has no AbundancePCA data in Table S6. | AbundancePCA data for GB1 would make it a three-domain test instead of a one-domain one. |
| E6 | PSD95-PDZ3 abundance has **no** interaction residual. | **not claimed — would be wrong** | Its residual falls inside the noise floor, so the interaction term is floored at zero. What the data support is an upper bound of 0.160 on the share. | Nothing: this is a resolution limit. Smaller published standard errors would lower the bound. |
| E7 | A weak ρ is partly an artefact of assay saturation. | **withdrawn — contradicted** | Trimming 5/10/20% off each fitness tail *lowers* ρ at all 15 depth-by-cell combinations, and the bootstrap interval on the change is entirely below zero on all five cells. The README asserted the opposite for three commits. | A different operationalisation of "saturated" than a fitness-tail quantile. The direction is robust to the three depths tried. |
| E8 | ρ falls under trimming *because* flat tails are the easy pairs to order. | **inferred, not measured** | Consistent with the observation, and with extreme energies giving extreme fitness. No test here distinguishes it from other explanations. | A direct measurement of rank difficulty against assay resolution. Not attempted. |
| E9 | These results bound the oracle's reliability for the triple and quadruple mutants it actually composes. | **not claimed — unmeasurable here** | Table S6 stops at doubles on every domain, so order 2 is the only order the published data can test. Couplings accumulate, so higher orders are likely worse — an inference. | Published fitness at order ≥3 for these domains. |
| E10 | These results validate the predicted free energies. | **not claimed — out of scope** | Everything is measured in fitness space against the assay readout. There is no measured kcal/mol for a double to compare a prediction against. | Direct thermodynamic measurements on multi-mutants. |

| E11 | The residual beyond assay noise is *biological pairwise epistasis*. | **not claimed — renamed for this reason** | The quantity is residual variance beyond the estimated assay floor. It is consistent with pairwise interaction; any systematic error the monotone link cannot represent lands in the same bucket. Error propagated from the two measured singles was quantified at ~1.5% of the noise floor on GRB2-SH3 (0.290 → 0.287). A non-monotone energy→fitness relation and position-specific assay artefacts are **not** ruled out. | Direct measurement of pairwise couplings; a test for monotonicity of the energy→fitness map. Earlier versions of this analysis called it "specific epistasis", which asserts the mechanism. |

---

## What the additive surrogate costs a search

Source: `experiments/coupling_threshold.py`. One synthetic landscape with 24
coupled pairs, swept over coupling strength, with the truth known. Regret is
measured in kcal/mol over 6 rules x 5 seeds; intervals are t-based over runs.

| # | Claim | Status | Evidence | What would move it |
|---|---|---|---|---|
| C1 | The decomposition measures coupling variance and not something else. | **established** | With zero assay noise the reported residual share equals coupling variance / total at every strength tried (0.067 vs 0.068, 0.299 vs 0.301, 0.500 vs 0.501). This is a controlled check against a known answer, which the real data cannot provide. | A landscape where the energy-to-fitness link is non-monotone. |
| C2 | An additive surrogate costs a search real objective value, at the residual levels actually measured. | **established on this landscape** | Regret is +1.41 kcal/mol [+0.78, +2.04] at residual 0.067 and +7.11 [+6.00, +8.22] at 0.299, bracketing the 0.081 and 0.290 measured on GB1 and GRB2-SH3 binding. Zero at zero coupling, which is the control. | Nothing within this landscape; transfer to a real domain is a separate claim (C4). |
| C3 | That cost is larger than the differences the benchmark compares rules on. | **established on this landscape** | Inter-rule gap 0.03-0.12 kcal/mol, best-rule-to-optimal 0.36-0.57, versus 1.4-7.1 of surrogate error. One to two orders of magnitude. | A landscape where couplings are much sparser relative to first-order effects. |
| C4 | The additive assumption costs GB1 1.4 and GRB2-SH3 7.1 kcal/mol. | **not claimed — would be wrong** | The residual *share* is on a common scale, which is what makes the two readable together. The kcal/mol cost is not: coupling structure, energy scale and design space all differ. | A real landscape with ground truth at order >2, which the published data does not provide. |
| C5 | There is a coupling threshold beyond which the benchmark's verdict changes. | **not claimed — unanswerable at five seeds** | Dropping one seed changes the truth-driven separated set at 6 of 8 strengths, **including at coupling zero**, where the surrogate is the truth and seed noise is the only thing that can move it. The surrogate-vs-truth disagreements are therefore not attributable to the surrogate. | More seeds. The power analysis puts the requirement at n = 58 uncorrected, 115 with correction over a family of 27 — not at five. |
| C6 | Constraint-aware rules are more robust to oracle error than scalarization or optimize-then-reject. | **suggestive** | At residual 0.299 the regret splits: fixed penalty +5.5, NSGA-II +5.7, Lagrangian +6.0, scalarization w=0.5 +8.5, optimize-then-reject +9.9. Consistent across the upper strengths, but no interval is reported per rule and the same five-seed limit applies. | Per-rule intervals at a adequate seed count. This is the most interesting unfinished thread here. |
| C7 | False feasibility is a distinct cost from suboptimality. | **established on this landscape** | At residual 0.299, 9.3% of designs the surrogate certifies as feasible are infeasible under the truth, rising monotonically with coupling. Filtering on surrogate values cannot find them. | Nothing within this landscape. |

### Standing caveat on E2–E6

The noise floor is the published per-variant standard error taken at face
value. If those errors are optimistic, the interaction residual is overstated
throughout; if conservative, understated. PSD95-PDZ3 abundance's shares summing
to 1.030 is weak evidence that they are slightly conservative for that subset,
since the monotone fit explains more than the stated noise should allow.

The position-clustered bootstrap assumes an exchangeable design. The
double-mutant library is very incomplete and has no diagonal — a position never
pairs with itself — so these intervals are approximate rather than exact.
