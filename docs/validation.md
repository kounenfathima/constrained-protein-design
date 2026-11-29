# How far these results can be trusted

[← back to the README](../README.md)

---

## The oracle problem, and what the published data actually supports

This is where projects like this usually die: a search proposes sequences nobody
measured, so the "ground truth" becomes a model's opinion. Two tracks, both
reported.

**Track 1 — exact oracle.** Design space restricted to the measured variants.
Oracle error is exactly zero.

**Track 2 — additive model.** Combinations of measured singles, scored by summing
their ddGs. This is the first-order term of a MoCHI-style thermodynamic model.
It is a model, and results under it are oracle-dependent by construction.

**A finding from the data itself:** the spec for this project assumed Track 1
would be a *combinatorial* search over measured multi-mutants. It cannot be.
Supplementary Table S7 reports inferred free energies for **single mutants
only** (588 confident singles for GRB2-SH3); Table S6 covers higher-order
variants but holds raw BindingPCA/AbundancePCA *fitness*, not free energies. So
Track 1 is budget-limited **selection** over a few hundred measured variants,
and anything combinatorial is Track 2 and model-dependent. The two tracks rank
the rules identically, but Track 1 compresses all the differences — with only
singles available, every rule finds a decent variant.

**A second finding, and a check that nearly killed the project.** The folding
and binding effects are *not* globally anticorrelated. Correlation between
ddG_folding and ddG_binding at interface positions:

| domain | all positions | interface positions |
|---|---|---|
| GB1 | +0.39 | +0.48 |
| GRB2-SH3 | −0.15 | −0.07 |
| PSD95-PDZ3 | +0.22 | +0.15 |

Mostly *positive* — unsurprising, since a mutation that unfolds a domain also
destroys its binding site. A correlation test alone would have said "no
antagonism here" and ended the project.

The conflict is real but lives in the **tail**, not the correlation. For
GRB2-SH3, the 15 strongest binding improvers have a median ddG_folding of
**+1.94 kcal/mol** and 93% of them are destabilizing. Tightening tau from the
90th to the 5th percentile of the folding distribution costs 0.76 kcal/mol of
achievable binding. The right question was never "are the objectives
anticorrelated" but "what does the constraint cost you at the optimum".

---

### How far the additive oracle can be trusted

The caveat above was unquantified, which made it an apology rather than a
measurement. It can be measured, partly.

Supplementary Table S6 reports **raw fitness** for variants of every order,
including the doubles Table S7 has no free energies for. Absolute validation
is impossible — there is nothing to compare a predicted kcal/mol against — but
ordering can be compared, and ordering is what a search consumes. An oracle
that ranks designs correctly leads the search to the same places even when its
numbers are off.

So for every measured double, add the two single-mutant free energies and ask
how well that reproduces the measured fitness ordering. Spearman, not R², because
fitness is a sigmoidal function of free energy — a perfect energy model would
still show a curved fitness plot, and Pearson would mostly measure the
sigmoid. Signs are flipped so **+1 is perfect agreement**.

| domain | assay | doubles | ρ |
|---|---|---|---|
| GB1 | Binding | 382,753 | **0.958** |
| GRB2-SH3 | Binding | 32,187 | **0.672** |
| GRB2-SH3 | Abundance | 23,839 | 0.902 |
| PSD95-PDZ3 | Binding | 5,014 | 0.845 |
| PSD95-PDZ3 | Abundance | 4,377 | 0.912 |

So the honest version of the caveat is: **additivity preserves rank at
ρ = 0.67–0.96 at order 2, so Track 2 rankings are trustworthy to roughly that
resolution and no better.**

**The headline domain is the weakest one.** GRB2-SH3 binding is the lowest row
in that table, and it is the domain the headline figures use. That is not a
comfortable result and it is not buried: the binding energies this benchmark
optimizes hardest are the ones the additive model reproduces least faithfully.
GB1 binding, at 0.958 across 383,000 doubles, is close to exact.

**What this does not bound.** Table S6 stops at doubles — maximum Hamming
distance 2 on every domain — so order 2 is not a choice, it is the only order
the published data can test. The oracle composes up to four substitutions and
nothing here measures it at three or four. Couplings accumulate, so those are
likely worse, but that is an inference, not a result. GB1 has no AbundancePCA
data in Table S6, so its folding model is unbounded by this entirely.

Saturation **does not account for** a weak ρ either: trimming the saturated
tails lowers it rather than recovering it, at every depth tested. The
[next section](#which-part-of-that-error-could-mislead-a-search) has that
measurement.

```
python -c "import sys; sys.path.insert(0,'.'); from data.download import fetch_s6; fetch_s6()"
python experiments/additivity.py
```

---

### Which part of that error could mislead a search

One correlation pools three different things, and they do not cost the same.

**Global epistasis** — diminishing returns, and the sigmoidal saturation of a
growth assay — distorts the map from energy to fitness but preserves the
*order* of designs. A search consumes an ordering, so a monotone distortion is
free. The **interaction-associated residual** — whatever no monotone function of
the additive prediction can absorb, over and above the assay's own error —
reorders designs, and is the only part that can send a search somewhere it
should not go. The name is indirect on purpose: a residual beyond the noise is
*consistent with* genuine pairwise interaction, but any systematic error the
monotone link cannot represent lands in the same bucket, so it is not proof of
biology. Error propagated from the two measured singles the prediction is built
from is the obvious rival, and on GRB2-SH3 it accounts for about 1.5% of the
noise floor — moving 0.290 to 0.287. A non-monotone energy-to-fitness relation
is not ruled out. **Assay noise** is not a
model failure at all.

So fit the best monotone link from predicted energy to measured fitness —
isotonic regression, which assumes only monotonicity, with no sigmoid and
nothing tuned — and split the leftover variance using the published standard
errors. The intervals are a bootstrap that resamples **positions**, not rows:
the prediction for a double is the sum of two measured singles, so on GB1 one
mis-measured single is shared by about 850 doubles. Resampling rows i.i.d.
treats those 850 as 850 independent facts and produces intervals 4–40× too
narrow.

| domain | assay | explained | interaction | 95% CI |
|---|---|---|---|---|
| GRB2-SH3 | Abundance | 0.889 | 0.015 | [0.000, 0.033] |
| PSD95-PDZ3 | Abundance | 0.870 | 0.000 | [0.000, 0.011] |
| GB1 | Binding | 0.887 | 0.081 | [0.038, 0.131] |
| GRB2-SH3 | Binding | 0.528 | 0.290 | [0.185, 0.386] |
| PSD95-PDZ3 | Binding | 0.749 | 0.106 | [0.000, 0.257] |

**The constraint is modelled better than the objective, on the one domain that
can show it.** Comparing two intervals is weak evidence, so the real test is
paired: resample positions once per replicate and apply that same draw to both
assays of a domain. On GRB2-SH3 the objective carries **0.155** more
interaction residual than the constraint at the lower bound, and the interval
excludes zero. On PSD95-PDZ3 the same contrast points the same way but its interval
includes zero, so there it is **suggestive and nothing more**. GB1 cannot take
this test at all — Table S6 gives it no AbundancePCA data, so it has no
constraint side to compare against.

That asymmetry is the useful part. The feasibility constraint this benchmark
spends its whole design on is the half of the problem the additive oracle gets
*right*; the objective it optimizes hardest is the half it gets wrong.

**GRB2-SH3 binding carries measurable interaction, and it is the headline
domain.** At 0.290 it is the largest interaction share of the five, its
interval excludes zero under the most conservative scheme, and the best
monotone link explains only 0.528 of its fitness variance. It stays the
headline precisely because it is the stress test: a benchmark that only ever
reported GB1 would be flattering itself. **GB1 binding carries measurable
interaction** too — 0.081 over 383,000 doubles, the tightest interval here —
and serves as the comparison that makes GRB2-SH3's number mean something.
PSD95-PDZ3 binding's 0.106 is *not* distinguishable from zero once the
dependence between doubles is respected; its interval is wide because 5,014
doubles over 84 positions is thin, so that cell is underpowered rather than
clean.

**An interaction share of 0.000 is a detection limit, not an absence.** The split
cannot resolve interaction smaller than the assay's own error. PSD95-PDZ3
abundance reports 0.000 because its residual falls *inside* that floor, so what
the data support is an upper bound of **0.160** on the share — any coupling
present is smaller than that, which is not the same as there being none. That
row is also why the three reported shares can sum to more than 1: the
interaction term is floored at zero while `noise` is not, and the excess
measures how far inside the floor the fit landed.

**The saturation hedge was wrong, and in the opposite direction.** If a weak ρ
were partly an artefact of a saturating assay, then dropping the flattest tails
should recover it. Trimming 5%, 10% and 20% off each fitness tail lowers ρ
instead, at all 15 depth-by-cell combinations, and the bootstrap interval on
that change sits entirely below zero on all five cells. Saturation therefore
**does not account for** a weak ρ, and GRB2-SH3 binding's is a genuine failure
of the additive model. Why ρ falls is a separate question this does not settle:
that the flat tails are the easy pairs to order is one explanation, and the
measurement speaks only to the direction.

**Scope.** All of this is measured in **fitness space**, against the assay's
own readout. It bounds how faithfully the additive composition reproduces a
measured *fitness* ordering at order 2 — it **does not validate** a predicted
free energy in kcal/mol, and it establishes nothing about the triple and
quadruple mutants the oracle actually composes. Couplings accumulate with
order, so those are likely worse; that remains an inference. The noise floor is
the published standard error taken at face value, so an optimistic error model
would overstate the interaction residual and a conservative one would
understate it.

```
python experiments/epistasis.py        # the decomposition and the tail sweep
python experiments/epistasis_ci.py     # the intervals and the paired contrast
```

---

### Does any of that actually cost the search anything?

Everything above measures the *surrogate*. The claim a reader will take from it
is about the *optimizer* — and those are not the same claim. A reordering the
search never visits is free. Only a reordering among the designs it returns
costs anything, and nothing above shows that happens.

The measured domains cannot settle it, because on Track 2 the additive
composition **is** the oracle: there is no truth to be wrong about. The
synthetic landscape can, because there the truth is known. Take it at coupling
strength *c*, build the same landscape with `coupling_scale=0` as its additive
surrogate — the couplings are drawn after the first-order effects, so the same
seed gives identical single-mutant tables, and single mutants are untouched by
couplings, so both landscapes produce the same τ grid — then run every rule
against each and score **both sets of returned designs on the truth**.

First, a check on the decomposition itself. With no assay noise the residual
beyond the floor should be exactly the coupling variance:

| interaction residual reported | coupling variance / total |
|---|---|
| 0.067 | 0.068 |
| 0.299 | 0.301 |
| 0.500 | 0.501 |

It is, at every strength tried. The decomposition measures what it claims to
in a setting where the answer is known independently.

Then the cost. Regret is how much worse the surrogate-driven design is under
the truth, in kcal/mol, over 6 rules × 5 seeds:

| interaction residual | objective regret | 95% CI | false feasibility |
|---|---|---|---|
| 0.000 | +0.00 | — | 0.000 |
| 0.018 | +0.12 | [−0.46, +0.70] | 0.039 |
| 0.067 | **+1.41** | [+0.78, +2.04] | 0.060 |
| 0.129 | +2.95 | [+2.29, +3.61] | 0.074 |
| 0.225 | +6.29 | [+5.20, +7.37] | 0.087 |
| 0.299 | **+7.11** | [+6.00, +8.22] | 0.093 |
| 0.500 | +15.01 | [+13.38, +16.64] | 0.120 |

At zero coupling the regret is exactly zero, which is the control working. At
0.018 it cannot be told from zero. From 0.067 upward it is large, and it grows
faster than the residual does.

**The cost dwarfs what the benchmark measures.** The two rows in bold bracket
the shares measured on the real domains — 0.081 for GB1 binding and 0.290 for
GRB2-SH3 binding. On this landscape, at those residual levels, the additive
assumption costs **1.4 and 7.1 kcal/mol**. The gap between the top two rules
is [0.03–0.12 kcal/mol](results.md#does-the-problem-need-a-search-at-all); the gap from the best
rule to optimal is 0.36–0.57. So the error in the oracle is one to two orders
of magnitude larger than the differences the rules are being compared on.

**False feasibility is the quieter cost.** By 0.299, 9% of the designs the
surrogate certifies as feasible are not feasible under the truth. Those are not
slightly worse designs, they are unusable ones, and no amount of post-hoc
filtering on surrogate values finds them.

**Constraint-aware rules degrade more gracefully.** At 0.299 the regret splits
by rule: fixed penalty +5.5, NSGA-II +5.7, Lagrangian +6.0, scalarization at
w=0.5 +8.5, optimize-then-reject +9.9. Treating the constraint as a constraint
buys robustness to oracle error, which is a different argument for it than the
hyperparameter one and does not depend on it.

**What this does not show: whether the surrogate changes the benchmark's
verdict.** The intended test was whether a surrogate-driven comparison
separates the same rules from the leader as a truth-driven one. It cannot be
answered at five seeds. Dropping a single seed changes the truth-driven
separated set at six of the eight strengths — *including at coupling 0, where
the surrogate is the truth and seed noise is the only thing that can move it.*
So the surrogate-versus-truth disagreements are consistent with an underpowered
comparison rather than with the additive assumption corrupting the conclusion.
Answering it needs more seeds, not more coupling strengths; see
[Limitations](#limitations).

**Scope.** This is one synthetic landscape with 24 coupled pairs, swept over
coupling strength. The residual share is on the same scale as the measured
domains, which is what makes the two readable together, but the kcal/mol regret
is **not** transferable to GB1 or GRB2-SH3: their coupling structure, energy
scale and design space all differ. What transfers is the shape — that an
additive surrogate's cost to a search is large at the residual levels actually
observed, and that it lands on design quality and feasibility rather than on
rule choice.

```
python experiments/coupling_threshold.py
```


---

## Limitations

- **The measured track cannot rank the rules on design quality.** A
  search-free sort ties or beats every rule on all three domains, so the
  search is not the binding factor there. Established by
  [`baselines.py`](../experiments/baselines.py) and stated up front rather
  than buried here. The rankings that survive are on the synthetic track,
  where the same baseline loses by about 2 kcal/mol.
- **The target-window rescue is domain-dependent, and unexplained.** It
  recovers a search advantage on some domains and not others
  ([which](results.md#give-the-objective-a-target-range)); where it fails, greedy
  forward selection reaches the window too. The ordering is consistent with
  how much room
  the constraint leaves around the target, but four tracks cannot separate
  that from window width. Settling it needs the target swept across the span
  at fixed width, which is not run here.
- **Window placement is a rule, not a fact, and not a recipe.** The centre is
  the midpoint of the constrained span and the half-width is twice the median
  binding error. Both are defensible and both are choices, and the first
  version of this experiment got the centre wrong in a way that changed the
  headline result. A different defensible rule could move it again. The centre
  also requires the exact constrained optimum, so it is
  [not reproducible outside a benchmark](results.md#this-placement-is-not-a-recipe).
- **No method gets close to optimal.** Where the optimum is computable the
  best rules capture 68-85% of it. Nothing here is evidence that any of
  these rules searches well in absolute terms.
- **Three domains is still three.** All three ddPCA domains are swept, which is
  enough to show the effect tracks conflict strength but not enough to fit that
  relationship. Three points define a direction, not a curve.
- **Five seeds is a thin basis for a significance test.** Welch at n=5 detects
  only large effects. "Tied" here means *not shown to differ*, which is weaker
  than *shown to be equivalent*; a 20-seed run could separate rules this one
  cannot.
- **Multiple comparisons are corrected, which cost two separations.** Each
  domain tests all five non-leaders against the same leader, so it is one
  family of five, not five experiments. [`rank_with_ties`](../src/cpd/metrics.py)
  applies Holm-Bonferroni by default. Three verdicts changed when it was
  switched on: scalarization at w=0.5 on GB1, and both the weight sweep and
  optimize-then-reject on PSD95-PDZ3, all three going from separated to tied.
  No tie became a separation, which the correction cannot do. The uncorrected
  verdicts are still printed beside the corrected ones by
  `experiments/replication.py`, so the difference stays visible.
- **Small binding domains.** May not transfer to large proteins or to designed
  binders.
- **ddPCA free energies are inferred** from a thermodynamic model fitted to
  growth-rate assays, not measured by calorimetry. Median standard error on
  GRB2-SH3 binding ddG is 0.06 kcal/mol.
- **Track 2 is oracle-dependent by construction.** Additivity is exactly the
  assumption that fails at interacting positions, which for binding domains are
  disproportionately the interface positions this benchmark cares about.
  Propagating the published standard errors in quadrature as independent
  understates the true uncertainty for the same reason. Now
  [measured rather than asserted](#how-far-the-additive-oracle-can-be-trusted),
  where the rank fidelities are tabulated and the headline domain is the
  weakest of them. Nothing bounds it at the three and four substitutions
  the oracle actually composes, because the published data stops at doubles.
- **No wet-lab validation.** None of these designs have been made. This work is
  entirely computational.
- **One search family.** Conclusions about constraint handling may interact with
  the evolutionary engine. A second engine running all five rules would test
  that; it is not done here.
- **Hyperparameter ranges are a judgement call.** The spread numbers depend on
  which settings are considered plausible. The ranges used are in
  [`tuning_cost.py`](../experiments/tuning_cost.py); they are deliberately wide
  rather than chosen to flatter any rule.

---

## Relation to prior work

Worth being exact about, because the loose version of this claim is wrong.

**Hypervolume is not broken.** It measures the volume of objective space a
solution set dominates, and it was defined for *unconstrained* multi-objective
problems where every point is a legitimate trade-off. It does that correctly.
The failure shown above is what happens when it is applied **unchanged** to a
problem with a hard constraint, so that violating designs still contribute
volume.

**Constrained optimization already solved the reporting problem.** The
constrained multi-objective evolutionary computation literature has handled
this for decades: hypervolume computed over feasible solutions only, set to
zero when nothing is feasible, with feasibility ratio reported as a matter of
course, against benchmark suites built around constraints (CF, MW, DAS-CMOP,
LIR-CMOP). None of that is new here, and this project claims none of it.

**The core argument was made first, in materials science.** Maguire, Hardcastle,
Hastings, Arróyave & Vela, *Good Enough is Better: Feasibility vs.
Pareto-Optimality in Alloy Design*
([arXiv:2510.20125](https://arxiv.org/abs/2510.20125), October 2025) argue that
alloy design is usually posed as a search for Pareto-optimal trade-offs, that
Pareto-optimal alloys routinely miss the minimum requirements for deployment,
and that posing it as constraint satisfaction instead finds viable alloys more
often and finds the first one sooner. That is this repo's premise, a year
earlier and in a different material system. Independent work reaching it in
another domain is better evidence for the premise than anything here.

What differs is what gets measured. They compare two *framings* — constraint
satisfaction against optimization — and score a campaign on whether it reaches
a viable alloy and how soon. This compares five constraint-handling *rules*
inside one framing, through a single shared engine, and scores the composition
of a fixed delivered set: not whether a feasible design exists, but what
fraction of what you would hand an experimentalist is usable. Complementary,
and theirs came first.

**The gap is in protein design specifically.** Multi-objective protein design
work -- LaMBO, EvoMOBO, MP2D, NSGA-II with ProteinMPNN -- frames these problems
as trade-offs and reports hypervolume and front coverage. Because no
feasibility threshold is defined, feasibility rate never appears.

**That convention is not universal, and it is already moving.** RosettaSearch
([arXiv:2604.17175](https://arxiv.org/abs/2604.17175)) reports success rates
against structural cutoffs and never reports hypervolume at all — a thresholded
measure, much closer to what this repo argues for than the lineage above. So
*the field reports hypervolume* is too broad: it holds for the Pareto-framing
line of work, not for everything current, and the claim here is scoped to that
line throughout. What RosettaSearch does use is a fixed weighted sum over its
objectives, which is
[the rule this benchmark finds most sensitive to its knob](results.md#3-the-lagrangian-does-not-beat-a-well-chosen-weight--it-beats-having-to-choose)
— so the scalarization half of the critique applies to it even where the
hypervolume half does not.

That framing is now *in* the comparison rather than only argued with: NSGA-II
runs as a fifth rule, through the same engine, treating folding as a second
objective exactly as this literature does. Treating a hard constraint as one
more objective to trade off is common, and there are reasonable causes for it
rather than an oversight:

- for most design objectives there is no principled threshold; what ddG_folding
  counts as "unfolded" is continuous and context-dependent
- until datasets measured *both* properties for the *same* variants, there was
  no measured ground truth to define a constraint against
- Pareto framing is genuinely more useful when the threshold is unknown
- the two literatures barely overlap: constrained-MOEA machinery sits in
  evolutionary computation, protein design ML grew out of generative modelling

**So what is contributed here** is a benchmark -- not a method, not a metric,
and not the argument for feasibility over Pareto-optimality, which the alloy
work above published first. What is here is: a protein sequence-design problem
where the hard constraint is a biophysical property with experimentally
measured ground truth; one search engine with the constraint rule as the only
variable; and a measurement of what the Pareto-framing reporting convention
hides. The Lagrangian rule itself is
adapted from Ctrl-DNA, and the constraint-handling rules are all standard.

---

