"""Separating epistasis a search would notice from epistasis it would not.

The load-bearing test here is
:func:`test_global_epistasis_is_absorbed_not_counted`. The whole point of
fitting a monotone link is that a sigmoidal assay response must not be charged
to the additive model as though it were a real interaction. If that test ever
fails, the decomposition is measuring the assay rather than the oracle.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from cpd.epistasis import (
    isotonic_regression,
    responsive_mask,
    split_variance,
)


# --------------------------------------------------------------------------
# The monotone fit itself
# --------------------------------------------------------------------------


def test_isotonic_output_is_monotone():
    rng = np.random.default_rng(0)
    x = np.sort(rng.normal(size=200))
    y = rng.normal(size=200)
    fitted = isotonic_regression(x, y)
    assert np.all(np.diff(fitted) >= -1e-12)


def test_isotonic_leaves_an_already_monotone_series_alone():
    x = np.arange(6, dtype=float)
    y = np.array([0.0, 1.0, 1.5, 3.0, 3.1, 9.0])
    assert isotonic_regression(x, y) == pytest.approx(y)


def test_isotonic_preserves_the_mean():
    """Pooling replaces a block by its mean, so the total is conserved."""
    rng = np.random.default_rng(1)
    x = np.sort(rng.normal(size=500))
    y = rng.normal(size=500)
    assert isotonic_regression(x, y).mean() == pytest.approx(y.mean())


def test_isotonic_pools_a_violating_pair_into_its_mean():
    x = np.array([0.0, 1.0, 2.0])
    y = np.array([0.0, 5.0, 1.0])
    # The last two violate monotonicity and pool to 3.0.
    assert isotonic_regression(x, y) == pytest.approx([0.0, 3.0, 3.0])


def test_isotonic_fits_no_worse_than_the_best_constant():
    rng = np.random.default_rng(2)
    x = np.sort(rng.normal(size=300))
    y = x + rng.normal(scale=0.5, size=300)
    fitted = isotonic_regression(x, y)
    assert np.mean((y - fitted) ** 2) <= np.var(y) + 1e-12


def test_tied_x_receive_one_fitted_value():
    """A fit that splits tied x is not a function of x, and would understate
    the residual -- and therefore understate epistasis."""
    x = np.array([1.0, 1.0, 1.0, 2.0])
    y = np.array([0.0, 10.0, 5.0, 20.0])
    fitted = isotonic_regression(x, y)
    assert fitted[0] == pytest.approx(fitted[1]) == pytest.approx(fitted[2])
    assert fitted[0] == pytest.approx(5.0)


def test_decreasing_fit_is_the_mirror_of_the_increasing_one():
    rng = np.random.default_rng(3)
    x = np.sort(rng.normal(size=100))
    y = rng.normal(size=100)
    down = isotonic_regression(x, y, increasing=False)
    up = isotonic_regression(x, -y, increasing=True)
    assert down == pytest.approx(-up)
    assert np.all(np.diff(down) <= 1e-12)


def test_isotonic_returns_values_in_input_order():
    x = np.array([5.0, 1.0, 3.0])
    y = np.array([50.0, 10.0, 30.0])
    # Already monotone in x, so the fit is the identity, reported unsorted.
    assert isotonic_regression(x, y) == pytest.approx(y)


def test_isotonic_rejects_mismatched_and_negative_input():
    with pytest.raises(ValueError):
        isotonic_regression(np.zeros(3), np.zeros(4))
    with pytest.raises(ValueError):
        isotonic_regression(np.zeros(3), np.zeros(3), weights=np.array([1.0, -1.0, 1.0]))
    assert isotonic_regression(np.zeros(0), np.zeros(0)).size == 0


# --------------------------------------------------------------------------
# The decomposition
# --------------------------------------------------------------------------


def test_global_epistasis_is_absorbed_not_counted():
    """A sigmoidal assay applied to perfectly additive energies must report
    no interaction residual. This is the premise of the whole module."""
    rng = np.random.default_rng(4)
    energy = rng.normal(scale=2.0, size=4000)
    sigma = np.full(energy.size, 0.02)
    # Strong saturation, then a little measurement noise.
    fitness = -np.tanh(energy) + rng.normal(scale=0.02, size=energy.size)

    split = split_variance(energy, fitness, sigma, increasing=False)

    assert split.fraction_explained > 0.95
    assert split.fraction_interaction < 0.02
    assert split.inside_noise


def test_interaction_residual_is_detected_when_it_is_really_there():
    """Same setup, but half the variants carry a genuine interaction term that
    no monotone function of the additive prediction can explain."""
    rng = np.random.default_rng(5)
    energy = rng.normal(scale=2.0, size=4000)
    sigma = np.full(energy.size, 0.02)
    interaction = rng.normal(scale=0.5, size=energy.size)
    fitness = -np.tanh(energy) + interaction + rng.normal(scale=0.02, size=energy.size)

    split = split_variance(energy, fitness, sigma, increasing=False)

    assert split.fraction_interaction > 0.2
    assert not split.inside_noise


def test_noise_alone_is_not_charged_as_epistasis():
    """Pure additive signal measured badly: the residual should be noise."""
    rng = np.random.default_rng(6)
    energy = rng.normal(scale=2.0, size=4000)
    noise_sd = 0.3
    fitness = -energy + rng.normal(scale=noise_sd, size=energy.size)
    sigma = np.full(energy.size, noise_sd)

    split = split_variance(energy, fitness, sigma, increasing=False)

    assert split.noise == pytest.approx(noise_sd ** 2, rel=0.1)
    assert split.fraction_interaction < 0.05


def test_the_parts_reconstruct_the_total():
    rng = np.random.default_rng(7)
    energy = rng.normal(size=2000)
    fitness = -np.tanh(energy) + rng.normal(scale=0.3, size=2000)
    sigma = np.full(2000, 0.05)
    split = split_variance(energy, fitness, sigma, increasing=False)
    assert split.explained + split.residual == pytest.approx(split.total, rel=1e-9)
    assert split.interaction_residual + split.noise == pytest.approx(
        split.residual, rel=1e-9
    )


def test_decomposition_drops_incomplete_rows():
    energy = np.array([0.0, 1.0, float("nan"), 3.0, 4.0])
    fitness = np.array([1.0, 0.5, 0.2, float("nan"), -1.0])
    sigma = np.array([0.1, 0.1, 0.1, 0.1, 0.1])
    split = split_variance(energy, fitness, sigma, increasing=False)
    assert split.n == 3


def test_decomposition_refuses_too_few_rows():
    split = split_variance(np.zeros(2), np.zeros(2), np.ones(2))
    assert split.n == 2
    assert math.isnan(split.total)


def _inside_the_noise_floor():
    """Additive signal measured with standard errors larger than the residual."""
    rng = np.random.default_rng(11)
    energy = rng.normal(scale=2.0, size=3000)
    fitness = -np.tanh(energy) + rng.normal(scale=0.01, size=3000)
    # Published sigma deliberately overstated: the floor swallows the residual.
    sigma = np.full(3000, 0.25)
    return split_variance(energy, fitness, sigma, increasing=False)


def test_a_floored_zero_is_reported_as_a_detection_limit():
    """A floored zero must never be readable as an absence."""
    split = _inside_the_noise_floor()
    assert split.inside_noise
    assert split.interaction_residual == 0.0
    # The limit is what the result actually supports, and it is not zero.
    assert split.resolution_floor > 0.0
    assert split.resolution_floor > split.fraction_interaction


def test_the_fraction_overshoot_is_exactly_the_noise_headroom():
    """Why a fraction table can sum to more than 1.

    PSD95-PDZ3 Abundance reports explained 0.870 + interaction 0.000 + noise
    0.160 = 1.030. That is not a bug and not rounding: the interaction term is floored
    at zero while ``noise`` is not, so the three fractions overshoot by exactly
    the amount the floor discarded.
    """
    split = _inside_the_noise_floor()
    fractions = (
        split.fraction_explained
        + split.fraction_interaction
        + split.noise / split.total
    )
    assert fractions > 1.0
    assert fractions - 1.0 == pytest.approx(split.noise_headroom, rel=1e-9)
    assert split.noise_headroom == pytest.approx(
        (split.noise - split.residual) / split.total, rel=1e-9
    )


def test_noise_headroom_is_zero_whenever_epistasis_is_measurable():
    rng = np.random.default_rng(12)
    energy = rng.normal(scale=2.0, size=3000)
    fitness = (
        -np.tanh(energy)
        + rng.normal(scale=0.5, size=3000)
        + rng.normal(scale=0.02, size=3000)
    )
    split = split_variance(energy, fitness, np.full(3000, 0.02), increasing=False)
    assert not split.inside_noise
    assert split.noise_headroom == 0.0
    # And there the three fractions do reconstruct the total.
    assert (
        split.fraction_explained
        + split.fraction_interaction
        + split.noise / split.total
    ) == pytest.approx(1.0, rel=1e-9)


def test_the_two_identities_hold_as_documented():
    """``explained + residual == total`` always; ``interaction_residual + noise ==
    residual`` only outside the floor."""
    for split in (_inside_the_noise_floor(),):
        assert split.explained + split.residual == pytest.approx(
            split.total, rel=1e-9
        )
        assert split.interaction_residual + split.noise != pytest.approx(
            split.residual, rel=1e-6
        )


def test_degenerate_inputs_do_not_produce_a_misleading_floor():
    """Zero total variance must not report a resolution floor of zero."""
    split = split_variance(np.arange(5.0), np.ones(5), np.full(5, 0.1))
    assert math.isnan(split.resolution_floor)
    assert math.isnan(split.noise_headroom)


# --------------------------------------------------------------------------
# Saturation
# --------------------------------------------------------------------------


def test_responsive_mask_trims_both_tails():
    y = np.arange(100, dtype=float)
    mask = responsive_mask(y, tail_quantile=0.1)
    assert mask.sum() == pytest.approx(81, abs=2)
    assert not mask[0]
    assert not mask[-1]
    assert mask[50]


def test_responsive_mask_keeps_everything_at_zero_quantile():
    y = np.arange(10, dtype=float)
    assert responsive_mask(y, tail_quantile=0.0).all()


def test_responsive_mask_excludes_nan_and_validates_input():
    mask = responsive_mask(np.array([1.0, float("nan"), 3.0]), tail_quantile=0.0)
    assert not mask[1]
    with pytest.raises(ValueError):
        responsive_mask(np.arange(5, dtype=float), tail_quantile=0.6)
    assert responsive_mask(np.zeros(0)).size == 0
