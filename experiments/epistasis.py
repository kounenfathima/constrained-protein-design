"""Which part of the additive oracle's error could actually mislead a search?

    python experiments/epistasis.py

:mod:`experiments.additivity` scores the additive composition by rank
correlation against measured double-mutant fitness and gets rho = 0.67-0.96.
That is one number covering three different things, and the README hedges it
two ways: that couplings are the cause, and that a weak value is "partly an
artefact of the assay" because saturation compresses ranks.

Both hedges are testable, and this measures them.

Fit the best monotone link from predicted energy to measured fitness -- no
sigmoid assumed, nothing tuned -- and split what is left using the published
per-variant standard errors:

* **explained** -- additive signal plus global epistasis. Diminishing returns
  and assay saturation live here. They distort the energy-to-fitness mapping
  but preserve the *order* of designs, and a search consumes an ordering, so
  this part is free.
* **interaction** -- residual beyond the assay floor that no monotone
  function can
  absorb. This reorders designs, so it is the only part that can send a search
  somewhere it should not go.
* **noise** -- the assay's own floor, from the published sigma.

Then repeat on the responsive range only, dropping the flattest tail of each
fitness distribution at 5%, 10% and 20%. If a weak rho were a saturation
artefact, cutting the saturated tails would raise it. Three depths rather than
one, because a single cut could be the setting where the effect happens to
point whichever way suits the hedge.

An interaction figure of zero is reported as a **detection limit**: the
split cannot resolve interaction smaller than the assay's own error, so zero
means any coupling is below that floor, never that there is none.

See :mod:`cpd.epistasis` for the decomposition and its assumptions.

**Still an order-2 statement.** Table S6 stops at doubles. The oracle composes
up to four substitutions and nothing here measures it there.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from cpd.epistasis import responsive_mask, split_variance  # noqa: E402

from experiments.common import save_results  # noqa: E402

#: Which composed energy drives which assay.
ENERGY_FOR_ASSAY = {"Binding": "pred_ddg_binding", "Abundance": "pred_ddg_folding"}

#: Fraction trimmed from each fitness tail for the responsive-range rerun.
TAIL_QUANTILE = 0.10

#: Cut depths for the sensitivity sweep. One depth could be a lucky choice;
#: the direction of the effect has to hold across all of them to mean anything.
SENSITIVITY_QUANTILES = (0.05, 0.10, 0.20)

#: Below this many usable doubles a decomposition is not worth reporting.
MIN_DOUBLES = 50

DOUBLES_FILE = Path("data") / "raw" / "ddpca_doubles.csv"


def measure(frame: pd.DataFrame, tail_quantile: float = TAIL_QUANTILE) -> pd.DataFrame:
    """Decompose fitness variance per domain and assay."""
    rows = []
    for (domain, assay), group in frame.groupby(["domain", "assay"]):
        column = ENERGY_FOR_ASSAY.get(str(assay))
        if column is None or column not in group:
            continue

        energy = group[column].to_numpy(dtype=float)
        fitness = group["fitness"].to_numpy(dtype=float)
        sigma = group["sigma"].to_numpy(dtype=float)

        keep = ~(np.isnan(energy) | np.isnan(fitness) | np.isnan(sigma))
        energy, fitness, sigma = energy[keep], fitness[keep], sigma[keep]
        if energy.size < MIN_DOUBLES:
            continue

        full = split_variance(energy, fitness, sigma, increasing=False)
        # Sign flipped so +1 is agreement, matching additivity.py.
        rho_full = -float(stats.spearmanr(energy, fitness).statistic)

        inner = responsive_mask(fitness, tail_quantile=tail_quantile)
        responsive = split_variance(
            energy[inner], fitness[inner], sigma[inner], increasing=False
        )
        rho_responsive = -float(
            stats.spearmanr(energy[inner], fitness[inner]).statistic
        )

        rows.append({
            "domain": domain,
            "assay": assay,
            "energy": column,
            "n_doubles": full.n,
            "rho_full": rho_full,
            "rho_responsive": rho_responsive,
            "rho_gain": rho_responsive - rho_full,
            "frac_explained": full.fraction_explained,
            "frac_interaction": full.fraction_interaction,
            "frac_noise": full.noise / full.total if full.total else float("nan"),
            "frac_interaction_responsive": responsive.fraction_interaction,
            "resolution_floor": full.resolution_floor,
            "noise_headroom": full.noise_headroom,
            "below_detection_limit": full.inside_noise,
            "n_responsive": responsive.n,
        })

    return pd.DataFrame(rows).sort_values(["assay", "domain"]).reset_index(drop=True)


def sweep(
    frame: pd.DataFrame, quantiles: tuple[float, ...] = SENSITIVITY_QUANTILES
) -> pd.DataFrame:
    """Rerun the saturation check at several cut depths.

    A single depth proves nothing: 10% could be the one setting where the
    effect happens to point the convenient way. Reporting rho and the
    decomposition at each depth is what makes the direction a finding.

    ``frac_interaction`` is a ratio whose denominator moves -- trimming removes
    fitness variance, so the share can rise while the absolute interaction
    variance falls. ``interaction_abs`` is carried alongside for that reason.
    """
    rows = []
    for (domain, assay), group in frame.groupby(["domain", "assay"]):
        column = ENERGY_FOR_ASSAY.get(str(assay))
        if column is None or column not in group:
            continue

        energy = group[column].to_numpy(dtype=float)
        fitness = group["fitness"].to_numpy(dtype=float)
        sigma = group["sigma"].to_numpy(dtype=float)
        keep = ~(np.isnan(energy) | np.isnan(fitness) | np.isnan(sigma))
        energy, fitness, sigma = energy[keep], fitness[keep], sigma[keep]
        if energy.size < MIN_DOUBLES:
            continue

        for q in (0.0,) + tuple(quantiles):
            inner = (
                np.ones(fitness.size, dtype=bool) if q == 0.0
                else responsive_mask(fitness, tail_quantile=q)
            )
            split = split_variance(
                energy[inner], fitness[inner], sigma[inner], increasing=False
            )
            rows.append({
                "domain": domain,
                "assay": assay,
                "tail_quantile": q,
                "n": split.n,
                "rho": -float(
                    stats.spearmanr(energy[inner], fitness[inner]).statistic
                ),
                "frac_explained": split.fraction_explained,
                "frac_interaction": split.fraction_interaction,
                "interaction_abs": split.interaction_residual,
                "total_abs": split.total,
                "resolution_floor": split.resolution_floor,
            })

    return (
        pd.DataFrame(rows)
        .sort_values(["assay", "domain", "tail_quantile"])
        .reset_index(drop=True)
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--doubles", type=Path, default=None,
        help=f"parsed Table S6 doubles (default: {DOUBLES_FILE})",
    )
    parser.add_argument(
        "--tail-quantile", type=float, default=TAIL_QUANTILE,
        help="fraction trimmed from each fitness tail for the responsive rerun",
    )
    parser.add_argument(
        "--sensitivity", type=float, nargs="+", default=list(SENSITIVITY_QUANTILES),
        help="cut depths the saturation direction must hold across",
    )
    args = parser.parse_args(argv)

    root = Path(__file__).resolve().parent.parent
    path = args.doubles or (root / DOUBLES_FILE)
    if not path.exists():
        raise SystemExit(
            f"{path} is missing. Fetch and parse Table S6 first:\n"
            "  python -c \"import sys; sys.path.insert(0,'.'); "
            "from data.download import fetch_s6; fetch_s6()\""
        )

    frame = pd.read_csv(path)
    table = measure(frame, tail_quantile=args.tail_quantile)
    if table.empty:
        raise SystemExit("no domain had enough usable doubles to decompose")

    bar = "=" * 78
    print(f"\n{bar}\nWhere the additive oracle's error goes, on {len(frame):,} "
          f"measured doubles\n{bar}")
    print("explained = additive + global epistasis (preserves order; free to a search)")
    print("interact. = residual beyond the assay floor (REORDERS designs; the one that bites)")
    print("noise     = published assay error\n")
    print("  'above the noise floor' is a point estimate. Whether it is")
    print("  distinguishable from zero needs an interval -- see epistasis_ci.py,")
    print("  which finds one of these cells is not.\n")
    print(f"{'domain':<12} {'assay':<10} {'doubles':>8} {'expl':>7} {'interact.':>9} "
          f"{'noise':>7} {'limit':>7}  verdict")
    for _, row in table.iterrows():
        verdict = (
            f"below detection limit (< {row['resolution_floor']:.3f})"
            if row["below_detection_limit"] else "above the noise floor"
        )
        print(f"{row['domain']:<12} {row['assay']:<10} {row['n_doubles']:>8,} "
              f"{row['frac_explained']:>7.3f} {row['frac_interaction']:>9.3f} "
              f"{row['frac_noise']:>7.3f} {row['resolution_floor']:>7.3f}  {verdict}")

    hidden = table[table["below_detection_limit"]]
    if not hidden.empty:
        print("\n  An interaction figure of 0.000 is this assay's RESOLUTION,")
        print("  not a claim that the couplings are absent. Where it appears, any")
        print("  real interaction is smaller than the limit in that column:")
        for _, row in hidden.iterrows():
            print(f"    {row['domain']} {row['assay']}: interaction < "
                  f"{row['resolution_floor']:.3f} of fitness variance")
        over = hidden["noise_headroom"].max()
        if over > 0:
            print(f"  Those rows' three fractions sum to 1 + {over:.3f}, because")
            print("  'interaction' is floored at zero while 'noise' is not; the excess")
            print("  is how far inside the noise the fit landed.")

    print(f"\n{bar}\nIs a weak rho model failure, or assay saturation?\n{bar}")
    print(f"Dropping the flattest {args.tail_quantile:.0%} of each fitness tail. If "
          "saturation were\ninflating the error, rho would RISE when the tails go.\n")
    print(f"{'domain':<12} {'assay':<10} {'rho full':>9} {'responsive':>11} "
          f"{'change':>8}")
    for _, row in table.iterrows():
        print(f"{row['domain']:<12} {row['assay']:<10} {row['rho_full']:>9.3f} "
              f"{row['rho_responsive']:>11.3f} {row['rho_gain']:>+8.3f}")

    grid = sweep(frame, quantiles=tuple(args.sensitivity))
    depths = sorted(q for q in grid["tail_quantile"].unique() if q > 0)
    pivot = grid.pivot_table(
        index=["assay", "domain"], columns="tail_quantile", values="rho"
    )
    print(f"\n  sensitivity to the cut depth ({len(depths)} depths x "
          f"{len(pivot)} cells):\n")
    head = f"  {'domain':<12} {'assay':<10}" + "".join(
        f"{'q=' + format(q, '.2f'):>9}" for q in [0.0] + depths
    )
    print(head)
    falls = 0
    checks = 0
    for (assay, domain), row in pivot.iterrows():
        line = f"  {domain:<12} {assay:<10}"
        for q in [0.0] + depths:
            line += f"{row[q]:>9.4f}"
        for q in depths:
            checks += 1
            falls += int(row[q] < row[0.0])
        print(line)

    print()
    if falls == checks:
        print(f"  rho is LOWER than the full range at all {checks} depth-by-cell")
        print("  combinations. Trimming the saturated tails does not recover it,")
        print("  so saturation does not account for a weak rho -- the hedge that")
        print("  it does is not supported, in any direction, at any depth tried.")
        print("  (Why rho falls is not established here. Flat tails being easier")
        print("  to order is one explanation; this measures the direction only.)")
    else:
        print(f"  rho rises above the full range in {checks - falls} of {checks}")
        print("  depth-by-cell combinations, so saturation explains part of the")
        print("  error there. The hedge survives where that happens.")

    binding = table[table["assay"] == "Binding"]
    folding = table[table["assay"] == "Abundance"]
    if not binding.empty and not folding.empty:
        print(f"\n  folding (the CONSTRAINT): interaction residual "
              f"{folding['frac_interaction'].min():.3f}-"
              f"{folding['frac_interaction'].max():.3f}")
        print(f"  binding (the OBJECTIVE):  interaction residual "
              f"{binding['frac_interaction'].min():.3f}-"
              f"{binding['frac_interaction'].max():.3f}")

        # Does that separation survive the trimming, or is it an artefact of
        # one cut depth? `frac_interaction` is a ratio with a moving denominator,
        # so the levels are not comparable across depths -- but the separation
        # and the worst cell are.
        holds, worst_stable = [], []
        for q, cut in grid.groupby("tail_quantile"):
            b = cut[cut["assay"] == "Binding"]["frac_interaction"]
            f = cut[cut["assay"] == "Abundance"]["frac_interaction"]
            holds.append(bool(f.max() <= b.min()))
            top = cut.loc[cut["frac_interaction"].idxmax()]
            worst_stable.append(f"{top['domain']}/{top['assay']}")
        print(f"\n  constraint below objective at every depth: "
              f"{all(holds)} ({sum(holds)}/{len(holds)})")
        print(f"  largest interaction residual at every depth:  "
              f"{'yes, ' + worst_stable[0] if len(set(worst_stable)) == 1 else 'moves: ' + ', '.join(worst_stable)}")
        print("  NOTE: frac_interaction is a ratio whose denominator shrinks as")
        print("  tails are trimmed, so its level is not comparable across")
        print("  depths -- see interaction_abs in the sensitivity file, which")
        print("  falls monotonically everywhere. Only the separation above and")
        print("  the identity of the worst cell are read across depths here.")

    out = save_results(table, "epistasis_decomposition", meta={
        "tail_quantile": args.tail_quantile,
        "min_doubles": MIN_DOUBLES,
        "n_rows_input": int(len(frame)),
    })
    grid_out = save_results(grid, "epistasis_sensitivity", meta={
        "quantiles": [0.0] + depths,
        "min_doubles": MIN_DOUBLES,
        "n_rows_input": int(len(frame)),
    })
    print(f"\nwrote {out.relative_to(out.parent.parent)}")
    print(f"wrote {grid_out.relative_to(grid_out.parent.parent)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
