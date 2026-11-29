# Results

[← back to the README](../README.md)

---

## Does the problem need a search at all?

A comparison between search methods is only evidence about search if a method
that does not search would do worse. So: rank the measured singles by binding,
add substitutions one at a time while the constraint still holds, stop at the
order cap. No population, no stochasticity, no hyperparameter. Four oracle
calls after the singles are measured.

Because both objectives on Track 2 are **sums of per-substitution constants**,
the constrained problem is also solvable exactly — by dynamic programming over
the Pareto front of (folding, binding), which is lossless here precisely
because the objectives are separable. So every score below can be stated as a
fraction of what was actually attainable, not just relative to the other rules.

![Every rule against a search-free sort and against the exact optimum](../figures/baselines_additive.png)

At the tightest constraint, best of 5 seeds per rule, one-sample *t* against the
deterministic baseline:

| domain | exact optimum | greedy, rank once | greedy, forward | best rule | gap | *p* | verdict |
|---|---|---|---|---|---|---|---|
| GB1 | −2.47 | **−1.97** | −0.82 | −2.12 (NSGA-II) | +0.15 | 0.33 | not separated |
| GRB2-SH3 | −3.79 | **−2.58** | −2.57 | −3.21 (scalarization `w`=0.5) | +0.63 | 0.096 | not separated |
| PSD95-PDZ3 | −2.44 | **−2.20** | −1.15 | −1.94 (NSGA-II) | −0.26 | 0.19 | not separated |

Two baselines, both deterministic. *Rank once* sorts the measured singles and
adds while the constraint holds. *Forward* re-scores every candidate addition
on the true oracle at each step — stronger in principle, but one pass costs a
full sweep of the library, so on these domains it runs out of budget before it
can use its advantage. Each rule is tested against whichever of the two did
better.

**No rule separates from the sort on any of the three domains.** The best
rules capture 79–86% of the attainable objective; the sort captures 68–90% and
is numerically ahead on PSD95-PDZ3. On GB1 the sort hits the exact optimum at
five of seven constraint levels.

The gap between the top two rules is 0.03–0.12 kcal/mol. The gap from the best
rule to optimal is 0.36–0.57. **The shortfall is several times larger than the
signal the benchmark was built to measure.**

### The cause is the oracle, not the rules

Same engine, same rules, same budget, run instead on the synthetic landscape —
which carries 24 coupled position pairs, so the objectives are *not* separable:

```
at the tightest tau, 1200 oracle calls per method
  best rule (NSGA-II)         -4.311
  greedy, rank once           -2.127   in   381 calls
  greedy, forward             -3.062   in  1200 calls

  best rule vs the tougher baseline (forward):
    gap +1.249 kcal/mol, p = 0.0004
```

With epistasis present the search wins against both baselines, including
forward selection scored on the true oracle. On the measured track it beats
neither. Same engine, same rules, same budget — only the oracle differs.

### What this invalidates, and what survives

**Invalidated.** Track 2 cannot rank constraint-handling rules on design
quality. Any such ranking — including ones earlier versions of this README
reported — is measuring a search that is not the binding factor. The Track 2
design-quality numbers are retained below as a record, not as a result.

**Survives.** The failure modes are about *feasibility and yield*, not about
reaching the optimum, and the baseline does not touch them: optimize-then-reject
still spends 5% of its budget on feasible designs and still fills a fifth of the
set, still in proportion to measured conflict strength; the weight sweep still
returns twenty designs of which none are feasible; hypervolume over all designs
still reports improvement where no usable design exists. The
[hyperparameter-robustness result](#3-the-lagrangian-does-not-beat-a-well-chosen-weight--it-beats-having-to-choose)
is a spread across knob settings rather than a ranking against a baseline, and
it replicates on the synthetic track where the search does bind.

**Partly recovered.** Posed as a target window instead of unbounded
minimization, the same rules on the same oracle beat the same baseline on part
of the measured track, and not all of it.
See [the next section](#give-the-objective-a-target-range) for which domains
and which not: part of what is too easy here is the unbounded objective, not
constrained design.

**The generalizable part.** Additive ΔΔG models and per-residue predictors are
common oracles in multi-objective protein design, and a separable oracle makes
the design problem an integer program with no structure for a search to
exploit. A greedy baseline costs one pass over the single mutants plus a
handful of compositions, and detects this. Run one
before reporting a method comparison.

```
python experiments/baselines.py --track additive
python experiments/baselines.py --track synthetic
```

---

## Give the objective a target range

The result above has an obvious reading: constrained design is just easy, so
why bother searching. That reading is wrong, and the reason is in the word
*unbounded*.

Affinity engineering does not usually ask for the tightest binder obtainable.
It asks for one inside a range — binding too tight carries its own
liabilities. Minimizing a sum of constants is a knapsack, and ranking the
terms nearly solves it. Landing a sum *inside an interval* is subset-sum,
where the locally closest step routinely rules out the combination that would
have landed inside.

So the identical comparison runs twice, on the same landscape, engine, budget
and seeds. The only thing that changes is the target:

| | target | cost |
|---|---|---|
| unbounded | drive `ddG_binding` down | `ddG_binding` |
| window | land `ddG_binding` in `[lo, hi]` | `max(lo − b, 0) + max(b − hi, 0)` |

The cost is flat inside the window on purpose. The question a window asks is
*did you hit it*, not *how far past the near edge did you get*; ranking within
the window would quietly restore the unbounded objective.

### How the window is chosen

Fixed before any run, from the landscape and τ alone:

- **Centre at the midpoint between the strongest *feasible* single
  substitution and the exact constrained optimum.** A target window needs
  exactly two properties: no single substitution can reach it, so the problem
  is genuinely combinatorial, and something legal can, so the test is not
  broken. The strongest feasible single is the near end of the interval where
  both hold; the constrained optimum — computed exactly by DP, not searched
  for — is the far end. The midpoint is as far from both failure modes as a
  target can sit.
- **Half-width at twice the median standard error on binding.** The data's own
  resolution sets how precisely a target can be meant at all. A window
  narrower than the error bars would ask for precision the oracle cannot
  express. The same rule on every domain, so the widths mean the same thing.
- **Widen by doubling the half-width until the window is reachable**, checked
  before any search runs. Under this rule nothing ever needed it — **0× on all
  four tracks**, which is the point of consulting τ when placing the centre.

#### This placement is not a recipe

The centre needs the exact constrained optimum, which is the quantity the
rules are being scored against. It is computable here only because Track 2's
oracle is additive and the attainable set can be enumerated by DP. **On a real
design problem you do not have it**, so this procedure cannot be followed
outside a benchmark.

That is legitimate for constructing a test and illegitimate as advice. The
window is fixed before any rule runs and is identical for every rule, so
nothing about the comparison is contaminated by it — placement is a property
of the instance, like τ itself. But it is not a method, and the reason to
want a window in practice has nothing to do with the landscape: it comes from
the application, which wants a particular affinity for reasons of its own.

Two honest consequences. The superseded rule needed only the single mutants,
so whatever else was wrong with it, it *was* implementable without knowing
the answer — it was a worse test, not a less usable recipe. And the synthetic
track already runs the implementable version: having no closed-form optimum,
it places the window from a first-order model fitted to the singles, which is
what a practitioner would actually have. That path is approximate and is
flagged as such in the output.

#### Why the window is placed from tau, not from the binding effects

The obvious rule centres the window at **twice the strongest single-mutant
binding effect** and never looks at τ. In a benchmark whose entire subject is
a constraint, that is wrong on inspection — identifiable by reading the code,
without running anything. On a domain where the constraint bites early it puts
the target past everything legal, and the only remedy it has left is to widen
until the target is broad enough to overlap something reachable:

| domain | old window | width | widened | new window | width | widened |
|---|---|---|---|---|---|---|
| GB1 | [−2.113, −2.092] | 0.021 | 0× | [−1.568, −1.547] | 0.021 | 0× |
| GRB2-SH3 | [−3.401, −3.163] | 0.239 | 0× | [−2.454, −2.216] | 0.239 | 0× |
| PSD95-PDZ3 | [−5.001, −1.910] | **3.091** | **4×** | [−1.611, −1.418] | 0.193 | 0× |
| synthetic | [−5.740, −4.940] | 0.800 | 2× | [−2.828, −2.628] | 0.200 | 0× |

Under the old rule PSD95-PDZ3's window came out **147× wider than GB1's**, so
the three domains were three different experiments rather than one repeated
three times, and a wide window is an easier target for everyone. Under the new
rule every width is just that domain's own measurement error, and nothing is
widened.

Changing a parameter because a result displeased you is tuning. Replacing a
rule that is wrong when you read it is not, and keeping a known-broken rule is
not rigour either. Both are in the code — `--rule naive` reproduces the old
one — and both sets of numbers are in `reported_numbers.json`, so the
correction is checkable rather than asserted.

### The greedy baseline is the fair one

Ranking singles by binding is meaningless against a window, so greedy gets the
best myopic rule available instead: score every legal addition on the **true
oracle**, discard the ones that break the constraint, keep whichever lands
closest to the window, stop on entering it. Handing greedy a rule designed to
fail and then reporting that it failed would prove nothing.

### Result

Tightest τ, 5 seeds, 1200 oracle calls per rule. *Cost* is distance from the
window, so 0.000 means a design landed inside it.

| domain | window | width | widened | regime | best rule | greedy | gap | *p* | verdict |
|---|---|---|---|---|---|---|---|---|---|
| GB1 | [−1.57, −1.55] | 0.021 | 0× | unbounded | −2.12 | −1.97 | +0.15 | 0.33 | not separated |
| GB1 | | | | **window** | **0.00** | 0.73 | +0.73 | **0.0000** | **search wins** |
| GRB2-SH3 | [−2.45, −2.22] | 0.239 | 0× | unbounded | −3.21 | −2.58 | +0.63 | 0.10 | not separated |
| GRB2-SH3 | | | | **window** | 0.00 | 0.00 | +0.00 | 1.00 | not separated |
| PSD95-PDZ3 | [−1.61, −1.42] | 0.193 | 0× | unbounded | −1.87 | −2.20 | −0.32 | 0.18 | not separated |
| PSD95-PDZ3 | | | | **window** | **0.00** | 0.26 | +0.26 | **0.0000** | **search wins** |
| synthetic | [−2.83, −2.63] | 0.200 | 0× | unbounded | −4.31 | −2.13 | +2.19 | **0.0000** | search wins |
| synthetic | | | | **window** | 0.00 | 0.00 | +0.00 | 1.00 | not separated |

**Flips on:** GB1, PSD95-PDZ3. **Does not flip on:** GRB2-SH3.

Where it flips, the effect is large: unbounded, no rule separates from a
search-free sort; against a window the separation is *p* < 0.001 and the sort
never once lands inside. Where it does not, greedy forward selection toward
the target reaches the window too and every method ties at zero distance —
including on the synthetic track, which the unbounded regime had separated.

So a target range is not a universal rescue, and the first version of this
section said it was. What it is, is a framing under which the search can
matter on an oracle where unbounded minimization guarantees it cannot.

### Why two tracks and not the other two

The table carries a candidate explanation. The centre sits midway between the
best feasible single and the constrained optimum, so how much room the
constraint leaves determines how densely the attainable sums pack around the
target:

| domain | best feasible single | constrained optimum | room | greedy reaches the window? |
|---|---|---|---|---|
| GB1 | −0.642 | −2.473 | 1.831 | no |
| PSD95-PDZ3 | −0.587 | −2.442 | 1.855 | no |
| GRB2-SH3 | −0.883 | −3.787 | 2.904 | **yes** |
| synthetic | −0.445 | −5.011 | 4.566 | **yes** |

The two tracks where a myopic walk lands inside are the two with the most
room, and the ordering is clean. **That is four points, and it is not a
result.** It agrees with the obvious mechanism — subset-sum is hard in the
worst case, not on a dense instance — but four tracks cannot separate "room"
from window width, which orders nearly the same way. Settling it needs the
target swept across the span at fixed width, which this repo has not run.

### What survives

> A separable oracle degenerates into a knapsack that a sort nearly solves.
> Giving the objective a target range recovers a search advantage on the
> domains named above, on the same oracle, engine, budget and seeds — and on
> the rest the sort reaches the window as well. Framing the objective as a
> range makes the problem hard sometimes, not always.

> The `naive` columns above are the rule that ignores τ, kept so the two
> placements can be compared directly. Under it GRB2-SH3 also flips and the
> synthetic track separates; under the τ-aware rule neither does.

```
python experiments/windows.py --landscape additive --domain GRB2-SH3
python experiments/windows.py --landscape synthetic
python experiments/windows.py --landscape synthetic --rule naive   # superseded
```

---

## What actually happened

Tightest constraint, tau = -0.27 kcal/mol. Budget spent on feasible designs is
averaged over every tau; the rest are at the tightest. 5 seeds.

| rule | budget spent on feasible designs | feasible designs delivered | best usable design | designs filled |
|---|---|---|---|---|
| Lagrangian (`lr`=0.5) | 50% | 80% | −2.95 kcal/mol | 100% |
| Fixed penalty (`rho`=10) | 57% | 97% | −3.19 kcal/mol | 100% |
| Scalarization (`w`=0.5) | 77% | 94% | −3.21 kcal/mol | 100% |
| Scalarization (weight sweep) | 52% | **0%** | −1.69 kcal/mol | 100% |
| Optimize-then-reject | **5%** | 100% | −0.59 kcal/mol | **21%** |

Three findings, including one that contradicts the hypothesis this project
started with.

### 1. Optimize-then-reject fails, as predicted

It spends **95% of its oracle budget on designs that break the constraint**, and
at the tightest tau it can only fill 21% of the designs it was asked for. Its
best usable design is 2.6 kcal/mol worse than the best rule's. Maximizing first
and filtering later is not a cheap approximation to constrained design — at a
fixed budget it is a different and much worse algorithm.

### 2. Hypervolume rewards designs nobody can use

![Hypervolume over all designs versus feasible designs only](../figures/hypervolume_gap_additive_GRB2-SH3.png)

For the scalarization sweep, hypervolume computed over all returned designs is
nearly **flat** as the constraint tightens, while hypervolume over the feasible
subset collapses. Reported the usual way, the metric says nothing changed. The
shaded gap is hypervolume bought entirely with designs that would fail.

### 3. The Lagrangian does *not* beat a well-chosen weight — it beats having to choose

At the tightest tau the Lagrangian posts −2.95 against −3.21 for scalarization
at w=0.5 and −3.19 for the fixed penalty. Ranked on the means, it loses. But
those gaps do not survive a significance test across the five replicate seeds
(Welch, p = 0.50 and p = 0.94 uncorrected, both 1.00 once the family is
corrected), and the same holds on all three domains:

| domain | ranking at the tightest tau |
|---|---|
| GB1 | NSGA-II **=** fixed penalty **=** optimize-then-reject **=** Lagrangian **=** scalarization **>** sweep |
| GRB2-SH3 | scalarization **=** fixed penalty **=** Lagrangian **=** NSGA-II **>** sweep **>** optimize-then-reject |
| PSD95-PDZ3 | NSGA-II **=** Lagrangian **=** fixed penalty **=** scalarization **=** sweep **=** optimize-then-reject |

`=` means tied on this evidence; `>` means separated at p < 0.05 after
Holm-Bonferroni correction across the five comparisons each domain makes
against its own leader. The leader changes between domains, in every case the
top four or more are indistinguishable, and on PSD95-PDZ3 nothing separates
from the leader at all. **The apparent winner is seed noise.** Reporting that
ordering as a result would have been inventing a finding, which is why
[`rank_with_ties`](../src/cpd/metrics.py) gates every ranking the repo prints and
corrects the family by default.

So the honest verdict on the original hypothesis: **not supported.** The
Lagrangian does not pull ahead as tau tightens — it ties. What it does not do
is lose, and the earlier draft of this README said it did.

The second reason to distrust a ranking on means: w=0.5 and ρ=10 are
*hindsight*. A real run gets one guess at the knob. Sweep each rule over its own:

![What a hyperparameter you must choose in advance costs you](../figures/tuning_cost_additive_GRB2-SH3.png)

| rule | knob | best setting | worst setting | choosing blind | spread |
|---|---|---|---|---|---|
| Lagrangian | `lr` | −3.38 (at 0.25) | −3.29 | −3.34 | **0.09** |
| Fixed penalty | `rho` | −3.33 (at 10) | −3.08 | −3.25 | **0.26** |
| Scalarization | `weight` | −3.19 (at 0.7) | −1.71 | −2.55 | **1.48** |

Each cell averages 5 seeds over the four tau values above, at 800 oracle calls —
a different budget and a wider tau range than the headline table, which is why
the absolute numbers differ from it.

At their best settings the three rules sit within 0.19 kcal/mol of each other.
The difference between them is not peak performance — it is **how much it costs
to guess the knob wrong**.

**And unlike the rankings, this one replicates.** The same sweep on all three
domains, spread between the best and worst setting of each rule:

| domain | Lagrangian `lr` | Fixed penalty `rho` | Scalarization `weight` |
|---|---|---|---|
| GB1 | **0.088** | 0.136 | 1.168 |
| GRB2-SH3 | **0.085** | 0.255 | 1.483 |
| PSD95-PDZ3 | **0.129** | 0.205 | 0.928 |

Same ordering every time, on three proteins with different conflict strengths:
the Lagrangian is least sensitive to its knob, the fixed penalty next, the
weighted sum between 7× and 17× worse than the Lagrangian. **Among the rules
that take a knob**, this is the only claim in the project that both replicates
across domains *and* distinguishes them — the design-quality rankings do
neither. That qualifier is load-bearing, and the next subsection is why.

So the honest claim is narrower and more useful than the one this started with:

> Treating a hard constraint as a constraint does not buy a better design than a
> perfectly tuned weighted sum. It buys near-indifference to a hyperparameter
> that cannot be tuned before the run, and it never ships a design set that is
> 0% feasible.

#### NSGA-II does not need the indifference, and pays for it elsewhere

That claim is scoped to rules that have a knob, and the scope is not a
technicality. [NSGA-II](#what-nsga-ii-showed) has no weight, no penalty
coefficient and no learning rate — it ranks by dominance and crowding
distance, so there is nothing to set wrong — and it is the strongest searcher
in this repo besides. *Use the Lagrangian because it tolerates a badly chosen
knob* is no answer to *use NSGA-II and choose nothing*.

What it costs is in the same results: a fraction of every set it returns
breaks the constraint, because nothing in it knows where τ is.
[What NSGA-II showed](#what-nsga-ii-showed) has the rates, beside the fixed
penalty's. So the two rules are not ranked against each other;
they are priced:

> Among rules that take a hyperparameter, the Lagrangian is the one you can
> set wrong most cheaply. NSGA-II avoids the problem by construction and pays
> for it in yield. The choice is between a knob you have to guess and a yield
> you have to accept.

That is this repo's thesis demonstrated by a method rather than argued at
one: whatever you do not tell the search about the constraint, you pay for
downstream.

### Where the budget goes

![Best feasible design against oracle calls spent](../figures/budget_curves_additive_GRB2-SH3.png)

At a middling constraint (tau = +0.12), the Lagrangian and the fixed penalty are
still improving at 1200 calls. Optimize-then-reject is not: it reaches its final
value after about 800 and then flatlines, having found its feasible designs
early by accident and spent the rest of the budget somewhere it cannot use. The
scalarization sweep settles a full kcal/mol short, having split its budget five
ways to hedge a weight choice.

This is the practical reading of the feasibility-rate column. A rule that spends
95% of its assays on designs that break the constraint is not merely scoring
badly on a metric — it is buying nothing with most of its budget.

---

## What the feasibility rate promises, and what it would deliver

Everything above treats the constraint as a noiseless test: a design passes
when its point estimate clears τ. The published ddPCA tables ship a standard
error for every variant and the parser already reads them, so that test
discards information the data provides.

It matters most exactly where the rules work hardest. A constraint-aware
search is *supposed* to settle near the boundary — that is the entire argument
for the Lagrangian — and a design sitting just inside the bar, measured to an
error several times its margin, is a coin flip reported as a pass.

Three readings of the same returned designs:

| | question | |
|---|---|---|
| nominal | does the point estimate clear τ? | what the benchmark reports |
| expected | mean of `P(ΔΔG_folding ≤ τ)` | what the experiment would return |
| confident(α) | `P(ΔΔG_folding ≤ τ) ≥ 1 − α` | what you can promise |

At α = 0.5 the chance constraint *is* the nominal test, since the median of a
normal is its mean, so sweeping α downward traces how fast the promise erodes.

### Result

Tightest τ, 5 seeds, shown as nominal → expected → confident at α = 0.05.

| rule | GB1 | GRB2-SH3 | PSD95-PDZ3 |
|---|---|---|---|
| Optimize-then-reject | 100% → 87% → **47%** | 100% → 98% → 92% | 100% → 88% → **29%** |
| Fixed penalty | 99% → 92% → 69% | 97% → 94% → 83% | 100% → 94% → 72% |
| Lagrangian | 70% → 71% → 61% | 80% → 80% → 76% | 39% → 38% → 28% |
| Scalarization (`w`=0.5) | 100% → 100% → **100%** | 94% → 94% → 94% | 100% → 100% → **100%** |
| Scalarization (sweep) | 25% → 24% → 16% | 0% → 0% → 0% | 2% → 3% → 0% |
| NSGA-II | 83% → 84% → 81% | 44% → 44% → 42% | 56% → 55% → 53% |

**Optimize-then-reject reports a perfect 100% on all three domains and keeps
29–47% of it on two of them.** It filters its trace on point estimates, so it
selects precisely the designs whose margin is smallest relative to their
error — the reported number is as high as it is *because* the test is naive.
At α = 0.01 it falls to 32% and 19%.

**Scalarization at `w`=0.5 loses nothing**, because it never approaches the
boundary. It pays for that in binding, and it is the rule that leaves the most
stability unspent. Honouring the error bars reorders the rules on all three
domains.

So the trade-off the benchmark was set up to measure has a second axis that
the nominal metric hides entirely: the harder a rule presses the constraint,
the less its reported feasibility is worth. That is the same failure as the
[hypervolume problem](#2-hypervolume-rewards-designs-nobody-can-use) — a
metric reporting a promise it cannot keep — on a different quantity.

### The assumption, stated

Composing errors across substitutions adds the published per-variant variances
in quadrature, which treats them as independent. They are not exactly: one
growth-rate assay and one fitted thermodynamic model produce all of them, so
shared systematic error is plausible and would make the true uncertainty
larger. **The gaps above are therefore a lower bound on the real ones.**

```
python experiments/uncertainty.py --domain GRB2-SH3
```

---

## Twenty designs, or one design twenty times?

Every rule is asked for twenty designs and judged on how good the best one is
and how many clear the constraint. Neither question notices whether the twenty
are *different*. A set that collapses onto one region spends an experimental
budget sized for twenty bets on a single bet, and nothing reported so far
would distinguish it from a spread-out set.

Mean pairwise Hamming distance over the **feasible** designs each rule hands
over, in substituted positions, at the tightest τ:

| rule | GB1 | GRB2-SH3 | PSD95-PDZ3 |
|---|---|---|---|
| Lagrangian | 2.55 | 2.50 | 1.58 |
| Fixed penalty | 2.37 | 2.54 | 2.42 |
| Scalarization (`w`=0.5) | 3.15 | 2.16 | 3.08 |
| Scalarization (sweep) | 3.73 | — | 1.00 |
| Optimize-then-reject | 3.27 | **2.17** | 2.67 |
| NSGA-II | **3.42** | **3.23** | **4.01** |

### The suspicion held on one domain of three

Optimize-then-reject already fills only part of the set it was asked for. The
question was whether what survives also sits in one place — a second cost on
top of the first.

**On GRB2-SH3, yes.** It fills 21% of the set, and those few designs touch
**4.0 distinct positions** against 8.0–8.6 for the constraint-aware rules. It
under-fills *and* concentrates.

**On GB1 and PSD95-PDZ3, no.** It fills 100% and 61%, and its surviving
designs are more spread out than the constraint-aware rules', not less
(3.27 and 2.67 against peer averages of 2.69 and 2.36). The suspicion is
wrong on those two and is reported that way.

The pattern that does hold is the familiar one: GRB2-SH3 is the domain where
the two objectives conflict hardest, and it is the only one where
optimize-then-reject fails in both ways at once. Where the constraint is cheap
the rule is merely redundant; where it is expensive, it is narrow as well as
thin.

### Diversity alone is not a virtue

The scalarization sweep posts the highest raw diversity of any rule — 4.1–4.2
mean distance across 14–16 positions — while returning **zero** feasible
designs on GRB2-SH3 and 0.4 on PSD95-PDZ3. It is spread widely across
sequence space that cannot be used. Diversity is only worth reading next to
feasibility, which is why both columns are reported together and why the
table above is computed over the feasible subset rather than the whole
delivered set.

```
python experiments/diversity.py --domain GRB2-SH3
```

---

## What NSGA-II showed

NSGA-II runs as a fifth rule through the same engine, treating folding as a
second objective exactly as the Pareto literature does, so the claim this repo
makes and the evidence it offers cover the same methods.

It is the strongest searcher here. Unbounded, it is the best rule on GB1,
PSD95-PDZ3 and the synthetic landscape; under a target window it is best on
GB1 and ties at zero distance on PSD95-PDZ3 and the synthetic track. It also
returns by far the most varied designs — 3.42, 3.23 and
4.01 mean pairwise distance, the highest on every domain — which is what
crowding distance is for.

And it never sees τ, which is the whole point. Across the measured domains its
delivered sets are 44–83% feasible, against 97–100% for the fixed penalty. So
the trade-off is explicit rather than rhetorical:

> Non-dominated sorting searches better and spreads wider than any
> constraint-handling rule here. It also hands back sets that are
> 56% unusable at worst, because nothing in it knows where the bar is.

That is not an argument against NSGA-II. It is an argument for reporting
feasibility rate next to hypervolume — the front it finds is a good front, and
over half of it is in territory you cannot ship. Adding it also moved a result
that had been reported without it: the sort no longer beats the search on
PSD95-PDZ3. It briefly moved a second — the synthetic track separating under a
window — which the [window-rule correction](#give-the-objective-a-target-range)
has since reversed. Both are noted where they appear.

---

## Does it replicate? Three domains, and a dose-response

One result on one protein is an anecdote. All three ddPCA domains were run, and
they differ a lot in how much the two objectives actually fight — measured, not
assumed, as the binding you give up to satisfy the constraint:

| domain | binding given up to satisfy the constraint | top-15 binders destabilizing |
|---|---|---|
| GB1 | 0.41 kcal/mol | 73% |
| GRB2-SH3 | 0.76 kcal/mol | 93% |
| PSD95-PDZ3 | 1.12 kcal/mol | 80% |

![Best feasible design and feasibility rate across three domains](../figures/replication_additive.png)

Two things replicate, and one thing turns out to be conditional.

**Replicates: the weight sweep is worst, on the evidence that does not need a
significance test.** It delivers near-zero feasible designs in every domain,
which is the robust part. On the significance test, correcting for the five
comparisons each domain makes against its leader, it separates on GB1 and
GRB2-SH3 but not on PSD95-PDZ3 (adjusted p = 0.09) — worst mean there, but not
shown to differ. No rule is reliably separated from the leader in all three
domains.

**Replicates: the constraint-aware rules tie.** In every domain at least the
top four are statistically indistinguishable, and on PSD95-PDZ3 all six rules
are. No rule wins on design quality.

**Conditional, and this is the useful finding: optimize-then-reject only fails
when the objectives genuinely conflict.**

| domain | conflict | budget spent on feasible designs | designs filled | verdict |
|---|---|---|---|---|
| GB1 | 0.41 | 45% | 100% | **ties the leader** |
| GRB2-SH3 | 0.76 | 5% | 21% | collapses |
| PSD95-PDZ3 | 1.12 | 8% | 61% | collapses |

On the domain where the constraint barely bites, ignoring it costs nothing
measurable. On the two where it bites, the same rule wastes most of its budget
and cannot fill the design set. The failure tracks the underlying biophysics
rather than being a quirk of one protein.

That makes the practical advice conditional and testable rather than universal:
**measure what the constraint costs you at the optimum before choosing a
method.** It is a cheap calculation on the data you already have — no search
required — and it tells you whether you can get away with filtering at the end.

Regenerate with `python experiments/replication.py`.

---

## The designs themselves

Metrics are the contribution, but a design benchmark should show what it
designed. Both tables pool every rule's evaluations at a mid-tightness
constraint and keep only designs that satisfy it, ranked by binding. Negative
ddG binding means tighter binding than wild type; ddG folding at or below the
limit means the protein still folds.

**Track 1 — measured variants, zero oracle error.** These are real assayed
single mutants; both numbers are the published inferred free energies, not
predictions of this work.

Constraint: `ddG_folding <= +0.89` kcal/mol. 171 designs satisfy it; the best six:

| design | ddG binding | ddG folding | found by |
|---|---|---|---|
| `T53G` | **−1.37** | −0.05 | Scalarization (w=0.5) |
| `K37T` | **−1.04** | +0.61 | Lagrangian |
| `H26E` | **−0.88** | −0.66 | Fixed penalty |
| `K37S` | **−0.88** | +0.86 | Scalarization (w=0.5) |
| `Q43D` | **−0.74** | +0.49 | Scalarization (w=0.5) |
| `C40L` | **−0.72** | +0.33 | Lagrangian |

**Track 2 — composed from measured singles under the additive model.** These
combinations were never assayed; their energies are model predictions and carry
the oracle caveat below.

Constraint: `ddG_folding <= +0.89` kcal/mol. 2677 designs satisfy it; the best six:

| design | ddG binding | ddG folding | found by |
|---|---|---|---|
| `H26E,K37D,R49A,T53G` | **−4.12** | +0.71 | Lagrangian |
| `H26E,K37T,R49T,T53G` | **−3.91** | +0.07 | Lagrangian |
| `H26E,K37T,R49N,T53G` | **−3.90** | +0.72 | Lagrangian |
| `G15D,K37T,R49A,T53G` | **−3.90** | +0.41 | Fixed penalty |
| `H26E,K37D,R49S,T53G` | **−3.85** | +0.82 | Lagrangian |
| `H26E,K37T,R49A,T53G` | **−3.79** | −0.74 | Lagrangian |

`H26E,K37T,R49T,T53G` is the one to look at: roughly 4 kcal/mol tighter binding
at a folding cost of +0.07 kcal/mol, which is within the measurement error on
the underlying singles. Under the additive model it is close to free.

Position 37 recurs across the whole table — K37T, K37S, K37D all improve
binding — so the search converges on a binding hotspot that is present in the
measured data rather than scattering over the sequence.

Regenerate with `python experiments/report.py --designs`.

**None of these have been made or tested in a lab.** Track 1 rows are measured
free energies for variants that exist; Track 2 rows are model output. Neither
is a claim about behaviour in a cell.

---

