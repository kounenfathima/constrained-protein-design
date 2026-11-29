# How it is built, and how to run it

[← back to the README](../README.md)

---

## Why the comparison is clean

Every rule runs through the **same** evolutionary search engine, with the same
budget, the same seeds, the same initialization and the same population size.
Only the objective changes. Comparing a policy-gradient agent against NSGA-II
would confound the search algorithm with the constraint-handling mechanism;
this design cannot.

NSGA-II is the one rule that does not fit "score each design independently" —
non-dominated sorting decides survival from the whole population, so whether a
variant lives depends on what else is in it. Giving it its own engine would
reintroduce exactly the confound above, so instead the engine asks every rule
for an optional set-level ordering. Every other rule declines, and the engine
takes its original per-design path untouched. That is checked rather than
asserted: results committed before NSGA-II existed reproduce byte for byte,
and a test fails if adding it ever perturbs another rule.

Three choices worth stating, because each one could have quietly rigged the result:

- **The budget binds.** Methods are compared at equal oracle cost, and the run
  asserts that every rule actually spent its full budget rather than running out
  of generations first ([`common.py`](../experiments/common.py)). A comparison where
  one method stopped early is not a comparison.
- **Optimize-then-reject filters its whole trace,** not just its final
  population. A weak null hypothesis would make the headline result worthless.
- **The weight sweep is charged for the sweep.** Five weights share one budget,
  split evenly. Handing it five full budgets would make every other rule look
  better than it is.

Results are reported under two readouts, both computed from the same paid-for
trace: **as delivered** (what the rule hands over on its own terms — this is
where the feasibility rate lives) and **feasible-filtered** (every rule made to
discard infeasible designs, so selection is identical and only the search
differs). Reporting only the first would flatter rules that quietly return
unusable designs; only the second would hide that they do.

---

## Metrics

- **Feasibility rate** — fraction of returned designs satisfying the constraint.
- **Design yield** — how many of the N requested designs a rule could fill with
  feasible ones. The honest version of "it returned 100% feasible designs".
- **Feasible best-k** — mean binding of the k best feasible designs. Returns
  `NaN` when fewer than k are feasible, rather than averaging over however many
  happen to exist; a rule that returned one feasible design out of a hundred
  should not score like one that returned ten.
- **Violation severity** — how far past tau, when violated.
- **Oracle-call budget curves** — performance against evaluations spent.
- **Hypervolume, twice** — over all designs and over the feasible subset. The gap
  is the argument.

---

## Running it

```bash
pip install -e ".[data,dev]"
pytest                                    # 288 tests, no data or network needed

python data/download.py                   # fetches the ddPCA tables into data/raw/

# Track 2, the headline. Every --budget below is the value recorded in the
# matching results/*_meta.json, so these commands reproduce the committed
# files byte for byte. Where no flag appears the default (1200) is what was
# used.
for d in GB1 GRB2-SH3 PSD95-PDZ3; do
  python experiments/tau_sweep.py    --landscape additive --domain $d
  python experiments/tuning_cost.py  --landscape additive --domain $d --budget 800
done

# Track 1, zero oracle error. The measured library is only a few hundred
# singles, so the budget has to be small enough that a run can actually spend
# it -- check_budget_binds fails loudly otherwise.
for d in GB1 GRB2-SH3 PSD95-PDZ3; do
  python experiments/tau_sweep.py --landscape exact --domain $d --budget 120
done

python experiments/tau_sweep.py --landscape synthetic
python experiments/replication.py         # cross-domain figure and significance tests
python experiments/baselines.py --track additive    # baselines + exact optimum
python experiments/baselines.py --track synthetic   # the same check, with epistasis
for d in GB1 GRB2-SH3 PSD95-PDZ3; do
  python experiments/windows.py --landscape additive --domain $d   # both regimes
  python experiments/windows.py --landscape additive --domain $d --rule naive
done
python experiments/windows.py --landscape synthetic
for d in GB1 GRB2-SH3 PSD95-PDZ3; do
  python experiments/uncertainty.py --domain $d      # nominal vs chance-constrained
done
for d in GB1 GRB2-SH3 PSD95-PDZ3; do
  python experiments/diversity.py --domain $d         # is the returned set varied?
done

# Optional, and a 43 MB download: bound the additive oracle against Table S6.
python -c "import sys; sys.path.insert(0,'.'); from data.download import fetch_s6; fetch_s6()"
python experiments/additivity.py
python experiments/budget_curves.py --landscape additive --domain GRB2-SH3
python experiments/budget_curves.py --landscape synthetic --budget 600
python experiments/report.py              # regenerates the tables above
python experiments/reported.py            # regenerates reported_numbers.json
```

`reported_numbers.json` is the committed record of every figure the README
quotes. `tests/test_reported_numbers.py` parses the prose and fails if any of
them disagrees with it, in either direction -- change the code and the record
moves, so the tests fail until the prose is updated; edit a number by hand and
they fail at once. The README drifted from the code once; this is what stops
it happening quietly again.

Everything runs on CPU in minutes. All seeds are fixed; `--landscape synthetic`
runs the whole pipeline on a built-in toy landscape with no download at all.

```
src/cpd/
  variants.py    Mutation, Variant            landscape.py   the three oracles + budget accounting
  objectives.py  the five rules, two targets  search.py      the one shared engine
  methods.py     engine x rule, two readouts  metrics.py     feasibility, yield, hypervolume, significance
  baselines.py   greedy + exact optimum
experiments/     tau_sweep, replication, baselines, windows, uncertainty,
                 diversity, additivity, tuning_cost, budget_curves,
                 report, reported, plotting
data/download.py fetches and parses the ddPCA supplementary tables
```

The data is **never committed**; `data/raw/` is gitignored and `download.py` is
how you get it.

---

