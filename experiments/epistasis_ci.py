"""How certain are the epistasis fractions, once the doubles stop being independent?

    python experiments/epistasis_ci.py

:mod:`experiments.epistasis` reports an interaction-residual fraction per domain
and assay. Those are point estimates on hundreds of thousands of rows, which
invites the assumption that they are precise. They are not, because the rows
are nowhere near independent.

The additive prediction for a double ``(i, j)`` is ``b_i + b_j``. Every double
containing single mutation ``i`` inherits the same measurement error in
``b_i``. On GB1 each single appears in roughly **850** doubles, so an error in
one measured single is shared by 850 rows at once. Resampling rows i.i.d.
treats those 850 as 850 independent facts when they carry one.

So three schemes are run, nested in how much dependence each respects:

``rows``
    i.i.d. over doubles. Reported **only to show how wrong it is** -- it is the
    interval a naive bootstrap would print, and it comes out 4-40x too narrow.

``singles``
    Vertex (pigeonhole) bootstrap for dyadic data, after Owen (2007).
    Resample the unique single mutations with replacement; a double ``(i, j)``
    enters with multiplicity ``m_i * m_j``. This is the dominant dependence.

``positions``
    The same scheme one level coarser, over positions. Every mutation at a
    position shares a wild-type reference and a structural context, so this is
    the most conservative of the three. **The headline intervals.**

Then a paired contrast, which is the test the constraint-versus-objective claim
actually needs. Comparing two separate intervals is weak; instead resample
positions **once** per replicate and apply that one resample to both assays of
the same domain, then take the difference. The shared draw cancels the domain's
own structure. Only a domain measured in both assays can take this test, so
GB1 -- which has no AbundancePCA data in Table S6 -- cannot.

Percentile intervals throughout. The limitations are real and listed in
:func:`main`'s output; the one worth stating here is that the pigeonhole
bootstrap assumes an exchangeable design, and the double-mutant library is
very incomplete, so these intervals are approximate rather than exact.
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
from experiments.epistasis import (  # noqa: E402
    DOUBLES_FILE,
    ENERGY_FOR_ASSAY,
    MIN_DOUBLES,
    TAIL_QUANTILE,
)

#: Replicate counts. The big cell gets fewer because each replicate refits a
#: monotone function on ~380k points; its interval is also the least noisy.
B_SMALL, B_LARGE, LARGE_CELL = 400, 150, 100_000

#: Replicates for the paired contrast, which refits two cells per replicate.
B_PAIRED = 600

#: Fixed so the reported intervals are reproducible, not merely plausible.
SEED = 20261130

SCHEMES = ("rows", "singles", "positions")


def _cell(group: pd.DataFrame, assay: str) -> dict | None:
    """Complete rows for one domain/assay, with their cluster labels."""
    column = ENERGY_FOR_ASSAY.get(str(assay))
    if column is None or column not in group:
        return None

    energy = group[column].to_numpy(dtype=float)
    fitness = group["fitness"].to_numpy(dtype=float)
    sigma = group["sigma"].to_numpy(dtype=float)
    keep = ~(np.isnan(energy) | np.isnan(fitness) | np.isnan(sigma))
    if int(keep.sum()) < MIN_DOUBLES:
        return None

    pos = np.stack([
        group["pos1"].to_numpy().astype(str)[keep],
        group["pos2"].to_numpy().astype(str)[keep],
    ])
    single = np.stack([
        (group["pos1"].astype(str) + "_" + group["mut1"].astype(str)).to_numpy()[keep],
        (group["pos2"].astype(str) + "_" + group["mut2"].astype(str)).to_numpy()[keep],
    ])
    return {
        "energy": energy[keep], "fitness": fitness[keep], "sigma": sigma[keep],
        "positions": pos, "singles": single,
    }


def _encode(labels: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Cluster labels for both ends of each pair, as indices into one list."""
    flat = np.concatenate([labels[0], labels[1]])
    keys, inverse = np.unique(flat, return_inverse=True)
    half = labels[0].size
    return inverse[:half], inverse[half:], int(keys.size)


def _statistics(energy, fitness, sigma, tail_quantile):
    """The two quantities under test: epistasis share, and the rho change."""
    split = split_variance(energy, fitness, sigma, increasing=False)
    rho_full = -float(stats.spearmanr(energy, fitness).statistic)
    inner = responsive_mask(fitness, tail_quantile=tail_quantile)
    rho_inner = -float(stats.spearmanr(energy[inner], fitness[inner]).statistic)
    return split, rho_full, rho_inner - rho_full


def _resample(n, clusters, rng):
    """Row indices for one replicate, or None if the draw emptied the cell.

    ``clusters`` is ``None`` for the i.i.d. scheme, else the precomputed
    ``(left, right, units)`` from :func:`_encode`. It is precomputed on
    purpose: encoding inside this function meant a ``np.unique`` over 765k
    strings on every one of a few thousand replicates.
    """
    if clusters is None:
        return rng.integers(0, n, size=n)
    left, right, units = clusters
    draw = np.bincount(rng.integers(0, units, size=units), minlength=units)
    weight = draw[left] * draw[right]
    if weight.sum() == 0:
        return None
    return np.repeat(np.arange(n), weight)


def bootstrap(frame: pd.DataFrame, tail_quantile: float = TAIL_QUANTILE) -> pd.DataFrame:
    """Percentile intervals under each scheme, for every domain and assay."""
    rows = []
    for (domain, assay), group in frame.groupby(["domain", "assay"]):
        cell = _cell(group, str(assay))
        if cell is None:
            continue
        n = cell["energy"].size
        point, rho, gain = _statistics(
            cell["energy"], cell["fitness"], cell["sigma"], tail_quantile
        )
        reps = B_LARGE if n > LARGE_CELL else B_SMALL

        for scheme in SCHEMES:
            clusters = None if scheme == "rows" else _encode(cell[scheme])
            units = n if clusters is None else clusters[2]
            rng = np.random.default_rng(SEED)
            shares, absolutes, gains = [], [], []
            for _ in range(reps):
                idx = _resample(n, clusters, rng)
                if idx is None or idx.size < MIN_DOUBLES:
                    continue
                split, _, g = _statistics(
                    cell["energy"][idx], cell["fitness"][idx], cell["sigma"][idx],
                    tail_quantile,
                )
                shares.append(split.fraction_interaction)
                absolutes.append(split.interaction_residual)
                gains.append(g)

            share = np.asarray(shares, dtype=float)
            share = share[~np.isnan(share)]
            absolute = np.asarray(absolutes, dtype=float)
            gain_arr = np.asarray(gains, dtype=float)
            gain_arr = gain_arr[~np.isnan(gain_arr)]
            rows.append({
                "domain": domain, "assay": assay, "scheme": scheme,
                "n_doubles": n, "n_units": units,
                "n_reps": int(share.size),
                "frac_interaction": point.fraction_interaction,
                "interaction_lo": float(np.percentile(share, 2.5)),
                "interaction_hi": float(np.percentile(share, 97.5)),
                "interaction_sd": float(share.std(ddof=1)) if share.size > 1 else np.nan,
                "interaction_abs": point.interaction_residual,
                "abs_lo": float(np.percentile(absolute, 2.5)),
                "abs_hi": float(np.percentile(absolute, 97.5)),
                "excludes_zero": bool(float(np.percentile(share, 2.5)) > 0.0),
                "rho_gain": gain,
                "gain_lo": float(np.percentile(gain_arr, 2.5)),
                "gain_hi": float(np.percentile(gain_arr, 97.5)),
                "gain_below_zero": bool(float(np.percentile(gain_arr, 97.5)) < 0.0),
            })

    return (
        pd.DataFrame(rows)
        .sort_values(["assay", "domain", "scheme"])
        .reset_index(drop=True)
    )


def paired(frame: pd.DataFrame) -> pd.DataFrame:
    """Within-domain contrast: objective minus constraint, one shared resample.

    Both assays of a domain are resampled with the *same* draw of positions,
    so the difference is not contaminated by how that domain's positions
    happened to fall.
    """
    rows = []
    for domain, group in frame.groupby("domain"):
        cells = {}
        for assay in ("Binding", "Abundance"):
            cell = _cell(group[group["assay"] == assay], assay)
            if cell is not None:
                cells[assay] = cell
        if len(cells) < 2:
            rows.append({
                "domain": domain, "testable": False,
                "assays_present": "+".join(sorted(cells)) or "none",
                "difference": np.nan, "diff_lo": np.nan, "diff_hi": np.nan,
                "p_above_zero": np.nan, "excludes_zero": False, "n_reps": 0,
                "n_positions": 0,
            })
            continue

        keys = np.unique(np.concatenate([
            np.concatenate([c["positions"][0], c["positions"][1]])
            for c in cells.values()
        ]))
        index = {key: i for i, key in enumerate(keys)}
        encoded = {
            assay: (
                np.array([index[p] for p in c["positions"][0]]),
                np.array([index[p] for p in c["positions"][1]]),
            )
            for assay, c in cells.items()
        }
        point = {
            assay: split_variance(
                c["energy"], c["fitness"], c["sigma"], increasing=False
            ).fraction_interaction
            for assay, c in cells.items()
        }

        rng = np.random.default_rng(SEED)
        diffs = []
        for _ in range(B_PAIRED):
            draw = np.bincount(
                rng.integers(0, keys.size, size=keys.size), minlength=keys.size
            )
            values, usable = {}, True
            for assay, cell in cells.items():
                left, right = encoded[assay]
                weight = draw[left] * draw[right]
                if weight.sum() == 0:
                    usable = False
                    break
                idx = np.repeat(np.arange(cell["energy"].size), weight)
                if idx.size < MIN_DOUBLES:
                    usable = False
                    break
                values[assay] = split_variance(
                    cell["energy"][idx], cell["fitness"][idx], cell["sigma"][idx],
                    increasing=False,
                ).fraction_interaction
            if not usable or any(np.isnan(v) for v in values.values()):
                continue
            diffs.append(values["Binding"] - values["Abundance"])

        diff = np.asarray(diffs, dtype=float)
        lo = float(np.percentile(diff, 2.5))
        rows.append({
            "domain": domain, "testable": True, "assays_present": "Binding+Abundance",
            "difference": point["Binding"] - point["Abundance"],
            "diff_lo": lo, "diff_hi": float(np.percentile(diff, 97.5)),
            "p_above_zero": float((diff > 0).mean()),
            "excludes_zero": bool(lo > 0.0),
            "n_reps": int(diff.size), "n_positions": int(keys.size),
        })

    return pd.DataFrame(rows).sort_values("domain").reset_index(drop=True)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--doubles", type=Path, default=None,
                        help=f"parsed Table S6 doubles (default: {DOUBLES_FILE})")
    parser.add_argument("--tail-quantile", type=float, default=TAIL_QUANTILE,
                        help="tail fraction used for the rho-change statistic")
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
    table = bootstrap(frame, tail_quantile=args.tail_quantile)
    pairs = paired(frame)

    bar = "=" * 86
    print(f"\n{bar}\nINTERACTION RESIDUAL: 95% intervals under three schemes\n{bar}")
    print("rows      i.i.d. over doubles -- WRONG HERE, shown to size the error")
    print("singles   resample single mutations (the shared-error unit)")
    print("positions resample positions -- most conservative, the headline interval\n")
    print(f"{'domain':<12}{'assay':<10}{'scheme':<10}{'units':>8}{'point':>8}"
          f"{'95% interval':>20}{'>0':>5}")
    for _, row in table.iterrows():
        interval = f"[{row['interaction_lo']:.3f}, {row['interaction_hi']:.3f}]"
        print(f"{row['domain']:<12}{row['assay']:<10}{row['scheme']:<10}"
              f"{row['n_units']:>8,}{row['frac_interaction']:>8.3f}{interval:>20}"
              f"{'yes' if row['excludes_zero'] else 'no':>5}")

    print(f"\n{bar}\nHOW BADLY THE i.i.d. BOOTSTRAP WOULD MISLEAD\n{bar}")
    print(f"{'domain':<12}{'assay':<10}{'rows width':>12}{'positions':>12}{'ratio':>8}")
    for (domain, assay), cell in table.groupby(["domain", "assay"]):
        width = {
            r["scheme"]: r["interaction_hi"] - r["interaction_lo"]
            for _, r in cell.iterrows()
        }
        ratio = (
            width["positions"] / width["rows"] if width["rows"] > 0 else float("inf")
        )
        shown = "n/a" if not np.isfinite(ratio) else f"{ratio:.1f}x"
        print(f"{domain:<12}{assay:<10}{width['rows']:>12.4f}"
              f"{width['positions']:>12.4f}{shown:>8}")
    print("\n  n/a where the i.i.d. interval has zero width: every naive replicate")
    print("  returned exactly 0.000, which is the failure mode, not an edge case.")

    strict = table[table["scheme"] == "positions"]
    real = strict[strict["excludes_zero"]]
    print(f"\n{bar}\nWHAT SURVIVES THE CONSERVATIVE SCHEME\n{bar}")
    print(f"  distinguishable from zero: "
          f"{', '.join(f'{r.domain}/{r.assay}' for r in real.itertuples()) or 'none'}")
    for row in strict[~strict["excludes_zero"]].itertuples():
        print(f"  consistent with zero:      {row.domain}/{row.assay} "
              f"(point {row.frac_interaction:.3f}, upper bound {row.interaction_hi:.3f})")
    print("\n  A cell consistent with zero is NOT a cell shown to have no epistasis.")
    print("  Its upper bound is what the data support; where that bound is wide,")
    print("  the cell is underpowered, not clean.")

    print(f"\n{bar}\nDOES TRIMMING THE SATURATED TAILS RECOVER RHO?\n{bar}")
    print("  The hedge predicts a positive change. Interval entirely below zero")
    print("  contradicts it; one spanning zero leaves the question open.\n")
    print(f"{'domain':<12}{'assay':<10}{'change':>9}{'95% interval':>22}{'below 0':>9}")
    for row in strict.itertuples():
        interval = f"[{row.gain_lo:+.4f}, {row.gain_hi:+.4f}]"
        print(f"{row.domain:<12}{row.assay:<10}{row.rho_gain:>+9.4f}{interval:>22}"
              f"{'yes' if row.gain_below_zero else 'no':>9}")
    beaten = int(strict["gain_below_zero"].sum())
    print(f"\n  entirely below zero on {beaten} of {len(strict)} cells, under the")
    print("  most conservative scheme.")

    print(f"\n{bar}\nPAIRED: IS THE CONSTRAINT BETTER MODELLED THAN THE OBJECTIVE?\n{bar}")
    print("  frac_interaction(Binding) - frac_interaction(Abundance), one shared")
    print("  resample of positions per replicate.\n")
    print(f"{'domain':<12}{'difference':>11}{'95% interval':>22}{'P(>0)':>8}{'verdict':>14}")
    for row in pairs.itertuples():
        if not row.testable:
            print(f"{row.domain:<12}{'--':>11}{'not testable':>22}{'--':>8}"
                  f"{'one assay only':>14}")
            continue
        interval = f"[{row.diff_lo:+.4f}, {row.diff_hi:+.4f}]"
        verdict = "established" if row.excludes_zero else "suggestive"
        print(f"{row.domain:<12}{row.difference:>+11.4f}{interval:>22}"
              f"{row.p_above_zero:>8.3f}{verdict:>14}")

    print(f"\n{bar}\nLIMITATIONS\n{bar}")
    print("  1. The pigeonhole bootstrap assumes an exchangeable design. The")
    print("     double-mutant library is very incomplete, so these intervals")
    print("     are approximate, not exact.")
    print("  2. Doubles have no diagonal -- a position never pairs with itself --")
    print("     so a resample is not perfectly exchangeable with the original.")
    print("  3. The noise floor is taken from the published standard errors at")
    print("     face value. If those are optimistic, the interaction residual is")
    print("     overstated; if conservative, understated.")
    print("  4. Percentile intervals, not bias-corrected. At a boundary (a point")
    print("     estimate of exactly zero) they are known to be crude.")
    print("  5. Order 2 only, and in fitness space. Nothing here bounds a")
    print("     predicted free energy, at any order.")

    out = save_results(table, "epistasis_ci", meta={
        "seed": SEED, "b_small": B_SMALL, "b_large": B_LARGE,
        "b_paired": B_PAIRED, "tail_quantile": args.tail_quantile,
        "schemes": list(SCHEMES), "n_rows_input": int(len(frame)),
    })
    pair_out = save_results(pairs, "epistasis_paired", meta={
        "seed": SEED, "b_paired": B_PAIRED, "n_rows_input": int(len(frame)),
    })
    print(f"\nwrote {out.relative_to(out.parent.parent)}")
    print(f"wrote {pair_out.relative_to(pair_out.parent.parent)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
