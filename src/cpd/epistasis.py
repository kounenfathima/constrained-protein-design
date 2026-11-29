"""How much of what additivity misses can actually hurt a search?

The additive oracle composes a multi-mutant's free energy by summing the
measured singles. :mod:`experiments.additivity` scores that composition by
rank correlation against measured double-mutant fitness and gets
rho = 0.67-0.96, which the README reports as the largest caveat on Track 2.

That number pools three different things, and they do not cost the same:

**Global epistasis** -- diminishing returns, and the sigmoidal saturation of a
growth-rate assay. It distorts the mapping from energy to fitness but does not
change the *order* of designs. A search consumes an ordering, so a monotone
distortion is free: the search visits the same variants in the same sequence
and returns the same set.

**Interaction-associated residual** -- what no monotone function of the
additive prediction can absorb, over and above the assay's own error. This
reorders designs, and it is the only part that can send a search somewhere it
should not go.

The name is deliberately indirect. A residual beyond the estimated noise is
*consistent with* genuine pairwise interaction, and interaction is the obvious
candidate -- but it is not proof of it, because any systematic error the
monotone link cannot represent lands in the same bucket. Candidates other than
biology include measurement error propagated from the two singles the
prediction is built from, a non-monotone energy-to-fitness relation, and
position-specific assay artefacts. Of those, only the first has been
quantified: on GRB2-SH3 it contributes about 1.5% of the noise floor, moving
the binding figure from 0.290 to 0.287. The others are unmeasured. Calling
this quantity "specific epistasis", as an earlier version of this module did,
asserts a biological mechanism the measurement does not establish.

**Assay noise** -- the published per-variant standard error. Not a model
failure at all, and in the saturated tails it dominates everything else.

Rank correlation cannot separate them. Spearman is invariant to monotone
transforms, so it already discounts global epistasis -- but saturation
compresses many distinct energies onto nearly one fitness value, where noise
then decides the ordering, and that *does* drag rho down for reasons the
additive model is not responsible for.

So this module fits the best monotone link from predicted energy to measured
fitness, nonparametrically, and splits the leftover variance using the
published standard errors:

    var(fitness) = var explained by the monotone link      <- additive + global
                 + interaction-associated residual         <- reorders designs
                 + assay noise                             <- known from sigma

Isotonic regression is the right fit because it assumes only monotonicity --
no sigmoid, no functional form, nothing to tune. Anything it cannot explain is
either interaction, some other systematic error it cannot represent, or
noise -- and the standard errors separate that last one from the rest.

A measured zero is a **detection limit, not an absence.** The split can only
resolve a residual larger than the assay's own error, so
``VarianceSplit.interaction_residual == 0.0`` means any coupling present is
smaller than
``VarianceSplit.resolution_floor`` -- it never means there is none. Every
report built on this module has to say it that way.

**What this still does not bound.** Table S6 stops at doubles, so every number
here is an order-2 statement. The oracle composes up to four substitutions,
where couplings accumulate. Nothing here measures that.

Everything here is measured in **fitness** space, against the assay's own
readout. None of it validates a predicted free energy in kcal/mol, at order 2
or any other order.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

__all__ = [
    "isotonic_regression",
    "VarianceSplit",
    "split_variance",
    "responsive_mask",
]


def _pava(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Pool-adjacent-violators: the non-decreasing least-squares fit.

    Walks left to right keeping a stack of blocks, each a constant level over
    a run of points. Whenever a new block is below the one before it the two
    are merged into their weighted mean, repeatedly, until the stack is
    non-decreasing again. The result is the unique minimiser of the weighted
    squared error subject to monotonicity.

    The stack lives in preallocated arrays rather than Python lists: the
    bootstrap in :mod:`experiments.epistasis_ci` calls this a few thousand
    times on a few hundred thousand points, and the list version made that a
    forty-minute run for no numerical difference.
    """
    size = values.size
    level = np.empty(size, dtype=float)
    weight = np.empty(size, dtype=float)
    count = np.empty(size, dtype=np.int64)
    top = 0

    for i in range(size):
        v, ww, c = float(values[i]), float(weights[i]), 1
        while top > 0 and level[top - 1] > v:
            top -= 1
            pv, pw, pc = level[top], weight[top], count[top]
            total = pw + ww
            v = (pv * pw + v * ww) / total if total > 0 else 0.5 * (pv + v)
            ww, c = total, int(pc) + c
        level[top] = v
        weight[top] = ww
        count[top] = c
        top += 1

    return np.repeat(level[:top], count[:top])


def isotonic_regression(
    x: np.ndarray,
    y: np.ndarray,
    *,
    increasing: bool = True,
    weights: np.ndarray | None = None,
) -> np.ndarray:
    """Best monotone fit of ``y`` on ``x``, returned in the input order.

    Points sharing an ``x`` are pooled before fitting, so the result really is
    a function of ``x``: two variants with the same predicted energy cannot be
    handed different predictions. Without that step the fit can thread between
    tied points and report a smaller residual than any genuine function of
    ``x`` could achieve, which would understate epistasis.

    ``increasing=False`` fits a non-increasing function, which is what energy
    against fitness needs: lower ddG means tighter binding and more stability,
    and therefore higher fitness.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.shape != y.shape:
        raise ValueError(f"x and y must match in shape, got {x.shape} and {y.shape}")
    if x.size == 0:
        return np.empty(0, dtype=float)

    w = np.ones_like(y) if weights is None else np.asarray(weights, dtype=float)
    if np.any(w < 0):
        raise ValueError("weights must be non-negative")

    sign = 1.0 if increasing else -1.0
    order = np.argsort(x, kind="stable")
    xs, ys, ws = x[order], sign * y[order], w[order]

    # Pool ties in x into one weighted point, fit, then expand back. Done with
    # reduceat rather than a per-group loop: at 380k points the loop version
    # dominated the whole runtime, and the arithmetic is identical.
    starts = np.concatenate(([0], np.flatnonzero(np.diff(xs)) + 1))
    sizes = np.diff(np.concatenate((starts, [xs.size])))
    gw = np.add.reduceat(ws, starts)
    positive = gw > 0
    gy = np.where(
        positive,
        np.add.reduceat(ws * ys, starts) / np.where(positive, gw, 1.0),
        np.add.reduceat(ys, starts) / sizes,  # all-zero-weight tie: plain mean
    )

    fitted_groups = _pava(gy, np.maximum(gw, 0.0))

    out = np.empty(x.size, dtype=float)
    out[order] = sign * np.repeat(fitted_groups, sizes)
    return out


@dataclass(frozen=True)
class VarianceSplit:
    """Where the variance in measured fitness comes from.

    ``interaction_residual`` is the one that matters: it is the part that
    reorders designs,
    and therefore the only part a search can be misled by.

    Two identities hold exactly, and the difference between them is a result,
    not a rounding error:

    * ``explained + residual == total`` -- always, by construction.
    * ``interaction_residual + noise == residual`` -- **only** when
      ``residual >= noise``.

    When the monotone fit's residual falls *below* the estimated assay floor,
    ``interaction_residual`` is floored at zero and the second identity breaks
    on purpose. ``explained + interaction_residual + noise`` then exceeds
    ``total`` by exactly
    :attr:`noise_headroom` times ``total``. A fraction table that sums to more
    than 1 is reporting that case, and the excess measures how far inside the
    noise the fit landed -- see :attr:`inside_noise`.
    """

    n: int
    total: float
    """Variance of measured fitness."""
    explained: float
    """Variance the best monotone function of the additive prediction captures.
    Additive signal plus global epistasis, which a search does not notice."""
    residual: float
    """What the monotone fit leaves. ``interaction_residual`` plus ``noise``."""
    noise: float
    """Mean squared published standard error -- the assay's own floor."""
    interaction_residual: float
    """``residual - noise``, floored at zero.

    Residual variance beyond the estimated assay floor: what no monotone
    function of the additive prediction can absorb. Consistent with genuine
    pairwise interaction, and not proof of it -- any systematic error the
    monotone link cannot represent lands here too. Zero means *undetectable at
    this assay's resolution*, never *absent*; see :attr:`inside_noise` and
    :attr:`resolution_floor`."""
    fraction_explained: float
    fraction_interaction: float
    """``interaction_residual / total``. The share of fitness variation that
    additivity
    gets wrong in a way that could change a search's answer."""

    @property
    def inside_noise(self) -> bool:
        """True when the monotone fit's residual does not exceed the assay floor.

        **This is a statement about the assay's resolution, not about the
        protein.** It means the published standard errors are large enough to
        hide whatever interaction is present, so none can be measured
        here -- not that none exists. Couplings smaller than
        :attr:`resolution_floor` are invisible to this data by construction,
        and ``interaction_residual == 0.0`` in that case is a floor, not an
        estimate.

        Report it as *below the detection limit*, with
        :attr:`resolution_floor` as that limit.
        """
        return self.residual <= self.noise

    @property
    def resolution_floor(self) -> float:
        """Smallest interaction-residual fraction this data could have detected.

        The assay noise expressed on the same scale as
        :attr:`fraction_interaction`. A measured ``fraction_interaction`` well above
        this is a real signal; one at or near zero means only that any true
        value sits somewhere below this floor.
        """
        return self.noise / self.total if self.total > 0 else float("nan")

    @property
    def noise_headroom(self) -> float:
        """How far inside the noise floor the fit landed, as a share of ``total``.

        Zero whenever the interaction residual is measurable. Positive only in
        the
        :attr:`inside_noise` case, where it is exactly the amount by which
        ``fraction_explained + fraction_interaction + noise/total`` overshoots 1.
        A large value suggests the published standard errors are conservative
        for this subset, since the monotone fit explains more than the stated
        noise should allow.
        """
        if not self.total > 0:
            return float("nan")
        return max(self.noise - self.residual, 0.0) / self.total


def split_variance(
    predicted_energy: np.ndarray,
    measured_fitness: np.ndarray,
    standard_error: np.ndarray,
    *,
    increasing: bool = False,
) -> VarianceSplit:
    """Split fitness variance into monotone-explained, interaction and noise.

    ``predicted_energy`` is the additive composition (summed single-mutant
    ddGs); ``measured_fitness`` and ``standard_error`` are the published
    measurement and its error for the same variant.

    Rows carrying a NaN in any input are dropped, because a variance built
    partly from one subset and partly from another is not a decomposition.
    """
    x = np.asarray(predicted_energy, dtype=float)
    y = np.asarray(measured_fitness, dtype=float)
    s = np.asarray(standard_error, dtype=float)

    keep = ~(np.isnan(x) | np.isnan(y) | np.isnan(s))
    x, y, s = x[keep], y[keep], s[keep]
    if x.size < 3:
        nan = float("nan")
        return VarianceSplit(int(x.size), nan, nan, nan, nan, nan, nan, nan)

    fitted = isotonic_regression(x, y, increasing=increasing)
    total = float(np.var(y))
    residual = float(np.mean((y - fitted) ** 2))
    explained = max(total - residual, 0.0)
    noise = float(np.mean(s ** 2))
    interaction = max(residual - noise, 0.0)

    return VarianceSplit(
        n=int(x.size),
        total=total,
        explained=explained,
        residual=residual,
        noise=noise,
        interaction_residual=interaction,
        fraction_explained=explained / total if total > 0 else float("nan"),
        fraction_interaction=interaction / total if total > 0 else float("nan"),
    )


def responsive_mask(
    measured_fitness: np.ndarray, *, tail_quantile: float = 0.05
) -> np.ndarray:
    """Which variants sit in the assay's responsive range, not its flat tails.

    A growth-rate assay saturates: past some point a protein is fully unfolded
    or fully functional and more energy change buys no more signal. Inside
    those tails many distinct energies map onto one fitness, so noise decides
    the ordering and rank correlation falls for a reason the additive model did
    not cause. Restricting to the responsive range is how to tell a weak rho
    that means *the model is wrong* from one that means *the assay stopped
    resolving*.

    The cut is on measured fitness rather than predicted energy on purpose:
    saturation is a property of the assay's output, and cutting on the
    prediction would select on the quantity under test.
    """
    y = np.asarray(measured_fitness, dtype=float)
    if not 0.0 <= tail_quantile < 0.5:
        raise ValueError("tail_quantile must be in [0, 0.5)")
    if y.size == 0:
        return np.zeros(0, dtype=bool)
    finite = y[~np.isnan(y)]
    if finite.size == 0:
        return np.zeros(y.size, dtype=bool)
    lo = float(np.quantile(finite, tail_quantile))
    hi = float(np.quantile(finite, 1.0 - tail_quantile))
    return (y >= lo) & (y <= hi) & ~np.isnan(y)
