# constrained-protein-design

**When one design objective is a hard constraint rather than something to trade off, do standard multi-objective methods produce usable designs?**

```
maximize    binding affinity      (minimize ddG_binding)
subject to  ddG_folding <= tau    (the protein must stay folded)
```

A binder that does not fold is not a different point on the Pareto front. It is
worthless. But hypervolume — the metric reported wherever these problems are
framed as trade-offs — pays for it anyway.

This repo benchmarks five constraint-handling rules, plus NSGA-II, through one
shared search engine, on a landscape built from **experimentally measured**
folding and binding free energies, and reports **feasibility rate**: the fraction of
returned designs that actually satisfy the constraint — a metric standard in
constrained optimization and rarely reported in multi-objective protein
design. See [relation to prior work](docs/validation.md#relation-to-prior-work) for what that
does and does not claim.

**The answer is: not reliably, and you would not know.** A multi-objective
formulation *can* return usable designs — a single weighted sum at `w`=0.5
returns almost nothing but usable designs. The same family run as a weight
sweep returns **none at all** on GRB2-SH3, and NSGA-II, the strongest searcher
here, leaves between a sixth and over half of its designs unusable depending on
the domain. The span is 0% to 100%, it is not predictable from the method
alone, and hypervolume scores all of them without distinguishing them.

So the finding is not that these methods fail. It is that **feasibility is not
something a multi-objective formulation gives you for free, and the metric the
field reports does not reveal when it is missing.** What it costs to treat the
constraint properly, and whether doing so yields *better* designs rather than
merely usable ones, are separate questions — [the second one this benchmark
cannot settle](docs/results.md#does-the-problem-need-a-search-at-all).

---

## What's here

| | |
|---|---|
| **A controlled comparison** | Every rule runs through [one shared search engine](docs/methods.md#why-the-comparison-is-clean) at equal oracle cost — same budget, same seeds, same initialization. Only the objective changes, so what remains is the effect of the constraint-handling rule and nothing else. |
| **Measured ground truth** | Folding and binding free energies from deep mutational scanning (Faure, Domingo & Schmiedel et al., *Nature* 2022), on three protein domains, plus a synthetic landscape with known couplings for controlled tests. |
| **Feasibility as a first-class metric** | [What fraction of returned designs actually satisfy the constraint](docs/results.md#what-the-feasibility-rate-promises-and-what-it-would-deliver) — standard in constrained optimization, rarely reported where these problems are framed as trade-offs. |
| **Statistics built to carry the claims** | Welch tests with Holm-Bonferroni correction across the comparison family, a power analysis that derives the seed count instead of assuming one, and a bootstrap that accounts for dependence between double mutants rather than treating them as independent. |
| **Surrogate validation, end to end** | [How far the additive oracle can be trusted](docs/validation.md#how-far-the-additive-oracle-can-be-trusted), [which part of its error could actually mislead a search](docs/validation.md#which-part-of-that-error-could-mislead-a-search), and [what that error costs in design quality](docs/validation.md#does-any-of-that-actually-cost-the-search-anything) — the last measured against a landscape where the truth is known. |
| **A writeup that cannot drift** | Every figure quoted here is regenerated from committed results and checked against this prose by a test, so the documentation cannot silently disagree with the code. |

Two findings are worth reading early, because they bound what the rest means:

- **The benchmark checks itself against a search-free baseline.**
  [Does the problem need a search at all?](docs/results.md#does-the-problem-need-a-search-at-all)
  ranks the measured singles and adds substitutions greedily — no population, no
  stochasticity, no hyperparameter. On the measured track no rule beats it, and
  on one domain it wins outright. Reported rather than omitted, because a
  comparison between search methods is only evidence about search if not
  searching does worse.
- **Posing the objective the way affinity engineering poses it changes the
  answer.** [Give the objective a target range](docs/results.md#give-the-objective-a-target-range)
  reruns the identical comparison against a target window instead of unbounded
  minimization, and the search advantage returns on part of the measured track.
  That section names which domains and which not.
---

## The headline

![Best usable design and feasibility rate against constraint tightness](figures/headline_tau_sweep_additive_GRB2-SH3.png)

GRB2-SH3, binding its GAB2 ligand. 1200 oracle calls per rule, 5 seeds, 20
designs returned.

**This is Track 2.** Single-mutant free energies are the measured values from
Faure, Domingo & Schmiedel et al., *Nature* 2022; multi-mutant values are
**composed additively from them, not measured** — the published tables report
energies for singles only. See [the oracle problem](docs/validation.md#the-oracle-problem-and-what-the-published-data-actually-supports)
below, which is the single biggest caveat on everything here. The same
comparison on the zero-error Track 1 oracle ranks the rules identically.

Worth knowing before the figure rather than after it: that composition can be
checked against measured double mutants, and of the pairs it can be checked
on, **GRB2-SH3 binding is the weakest**. The domain this headline is drawn on
rests on the composition the data vouches for least.
[How far the additive oracle can be trusted](docs/validation.md#how-far-the-additive-oracle-can-be-trusted)
has the numbers.

**Left:** the best design you can actually use, with selection held identical
across rules. **Right:** how much of what each rule hands over clears the bar.

The two panels disagree, and that is the point. Optimize-then-reject reports
100% feasibility because it discards failures — while filling only a fifth of
the designs it was asked for. The scalarization sweep returns a full set of
twenty designs of which **none** satisfy the constraint.

---

## What it found

| | |
|---|---|
| **Feasibility separates the rules; design quality does not.** | Under the corrected family-wise test, at least the top four rules tie with the leader in every domain, and on PSD95-PDZ3 none separates at all. What distinguishes them is how much of what they return is *usable*. [Results](docs/results.md) |
| **Optimize-then-reject fails exactly where the objectives conflict.** | It ties the leader where they do not, and collapses where they do — so the failure is conditional, and the condition is measurable in advance. [Results](docs/results.md#what-actually-happened) |
| **A search-free baseline is not beaten on the measured track.** | Ranking singles and adding greedily matches or beats every rule there. Posed as a *target window* rather than unbounded minimisation, the search advantage returns on part of the track. [Baseline and window](docs/results.md) |
| **The additive oracle's error splits into a part that matters and a part that does not.** | Monotone distortion preserves design order and is free to a search; only the interaction-associated residual reorders designs. The constraint side is modelled better than the objective side. [Oracle](docs/validation.md#which-part-of-that-error-could-mislead-a-search) |
| **That error costs more than the thing being measured.** | On a landscape with known couplings, at the residual levels measured on the real domains, the additive assumption costs one to two orders of magnitude more objective value than the gaps between the rules. [Oracle](docs/validation.md#does-any-of-that-actually-cost-the-search-anything) |

---

## Documentation

| | |
|---|---|
| [How it is built, and how to run it](docs/methods.md) | The shared engine, the two readouts, the three choices that could have rigged the result, and the commands that reproduce every committed figure |
| [Results](docs/results.md) | The search-free baseline, the target-window reframing, per-rule outcomes, feasibility, diversity, NSGA-II, and replication across three domains |
| [How far these results can be trusted](docs/validation.md) | What additive composition can and cannot support, what its error is made of, what that error costs a search, the limitations, and relation to prior work |
| [Claim ledger](docs/claims.md) | Every claim graded *established / suggestive / inferred / not claimed*, with the evidence and what would move it |

---|---|
| [How the comparison is built](docs/methods.md) | The shared engine, the two readouts, and the three choices that could have rigged the result |
| [Is a search needed, and for which question?](docs/results.md) | The search-free baseline, the exact optimum, and the target-window reframing |
| [Results](docs/results.md) | Per-rule outcomes, feasibility, diversity, NSGA-II, and replication across three domains |
| [The oracle problem](docs/validation.md) | How far additive composition can be trusted, what its error is made of, and what it costs |
| [Claim ledger](docs/claims.md) | Every claim, graded established / suggestive / inferred / not claimed, with what would move it |
| [Limitations](docs/validation.md) | Where this does not reach |
| [Relation to prior work](docs/validation.md) | What is and is not contributed here |
| [Running it](docs/methods.md) | Commands that reproduce the committed results byte for byte |

---

## Quick start

```bash
pip install -e .
pytest                                   # the full suite, no data or network needed
python experiments/tau_sweep.py          # the headline comparison
```

Experiments read and write `results/`, which is regenerated rather than
committed. `reported_numbers.json` *is* committed: it is the record of what
this documentation claims, and `tests/test_reported_numbers.py` fails if the
prose and the code ever disagree. [Full commands](docs/methods.md).

---

## Data and citation

Faure, A.J., Domingo, J., Schmiedel, J.M. et al. **Mapping the energetic and
allosteric landscapes of protein binding domains.** *Nature* **604**, 175–183
(2022). [doi:10.1038/s41586-022-04586-4](https://doi.org/10.1038/s41586-022-04586-4)

Supplementary Table S7 (inferred free energies) is fetched by
`data/download.py`. Raw sequencing is at GEO `GSE184042`; the authors' analysis
code is at [lehner-lab/doubledeepms](https://github.com/lehner-lab/doubledeepms)
and the thermodynamic model fitting at
[lehner-lab/MoCHI](https://github.com/lehner-lab/MoCHI).

The adaptive-multiplier rule is adapted from **Ctrl-DNA**
([arXiv:2505.20578](https://arxiv.org/abs/2505.20578)), which introduced
batch-level Lagrangian relaxation for constrained regulatory *DNA* design. The
contribution here is porting it to protein sequence design and, more
importantly, the measurement: a benchmark where the hard constraint is a
biophysical property with experimentally measured ground truth, and where
feasibility rate is a reported metric.

Structures referenced by the position numbering: `2VWF` (GRB2-SH3), `1BE9`
(PSD95-PDZ3), `1FCC` (GB1).

## License

MIT. See [LICENSE](LICENSE).
