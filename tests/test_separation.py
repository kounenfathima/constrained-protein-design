"""Telling a real difference from seed noise.

These guard the claim-making machinery: a benchmark that ranks methods without
checking separation will happily invent a winner out of noise.
"""

import math

import pytest

from cpd.metrics import (
    compare_groups,
    compare_to_constant,
    holm_adjust,
    rank_with_ties,
)


def test_clearly_different_groups_are_separated():
    better = [-3.0, -3.1, -2.9, -3.05, -2.95]
    worse = [-1.0, -1.1, -0.9, -1.05, -0.95]
    result = compare_groups(better, worse)

    assert result.separated
    assert result.p_value < 0.01
    assert result.gap == pytest.approx(2.0, abs=0.05)  # worse minus better
    assert result.mean_a < result.mean_b
    assert (result.n_a, result.n_b) == (5, 5)


def test_overlapping_groups_are_not_separated():
    """The real case from this benchmark: a visible gap that is still noise."""
    a = [-3.21, -2.60, -3.90, -2.95, -3.40]
    b = [-2.95, -2.40, -3.60, -2.70, -3.10]
    result = compare_groups(a, b)

    assert not result.separated
    assert result.p_value > 0.05
    assert result.gap > 0  # a looks better on the mean...
    # ...but the spread across seeds swallows it, so no claim may be made.


def test_not_separated_is_not_the_same_as_equal():
    identical = [1.0, 1.0, 1.0, 1.0]
    result = compare_groups(identical, [1.0, 1.0, 1.0, 1.0])
    assert not result.separated
    assert result.gap == pytest.approx(0.0)


def test_nans_are_dropped_and_counted():
    """A NaN means a seed returned nothing feasible; the n must reveal that."""
    partial = [-3.0, float("nan"), -3.1, float("nan"), -2.9]
    full = [-1.0, -1.1, -0.9, -1.05, -0.95]
    result = compare_groups(partial, full)

    assert result.n_a == 3  # two seeds failed outright
    assert result.n_b == 5
    assert result.separated


def test_too_few_usable_seeds_refuses_to_decide():
    result = compare_groups([-3.0], [-1.0, -1.1, -0.9])
    assert not result.separated
    assert math.isnan(result.p_value)
    assert result.n_a == 1

    empty = compare_groups([float("nan")] * 4, [-1.0, -1.1, -0.9])
    assert not empty.separated
    assert empty.n_a == 0
    assert math.isnan(empty.mean_a)


def test_alpha_is_respected():
    a = [-3.0, -2.8, -3.2, -2.9, -3.1]
    b = [-2.6, -2.4, -2.8, -2.5, -2.7]
    assert compare_groups(a, b, alpha=0.05).separated
    assert not compare_groups(a, b, alpha=1e-9).separated


def test_rank_with_ties_orders_best_first_and_flags_the_tie():
    scores = {
        "lagrangian": [-1.82, -1.90, -1.70, -1.85, -1.80],
        "fixed_penalty": [-1.77, -1.85, -1.65, -1.80, -1.75],
        "sweep": [-1.23, -1.30, -1.15, -1.25, -1.20],
    }
    ranked = rank_with_ties(scores)
    names = [name for name, _, _ in ranked]
    assert names[0] == "lagrangian"  # lowest mean wins

    flags = dict((name, sep) for name, _, sep in ranked)
    assert flags["lagrangian"] is False  # never separated from itself
    assert flags["fixed_penalty"] is False  # ties the leader; must not be called beaten
    assert flags["sweep"] is True  # genuinely worse


def test_rank_with_ties_handles_an_empty_input():
    assert rank_with_ties({}) == []


# --------------------------------------------------------------------------
# The ranking is a family of tests, and is corrected as one
# --------------------------------------------------------------------------


def _marginal_family():
    """A leader plus four challengers, one of them marginal.

    Built so the marginal challenger clears an uncorrected 0.05 and fails a
    corrected one -- which is the whole situation the correction exists for.
    """
    return {
        # Spreads are realistic for five seeds, so "marginal" lands at an
        # uncorrected p = 0.020 and a Holm-adjusted p = 0.060.
        "leader": [-3.30, -2.70, -3.10, -2.90, -3.00],
        "close_a": [-3.22, -2.66, -3.04, -2.84, -2.99],
        "close_b": [-3.18, -2.60, -3.00, -2.80, -2.92],
        "marginal": [-2.89, -2.29, -2.69, -2.49, -2.59],
        "clear": [-1.45, -0.95, -1.30, -1.10, -1.20],
    }


def test_the_ranking_corrects_for_multiple_comparisons_by_default():
    """Five rules means four tests against one leader, not four separate
    experiments. The default has to account for that."""
    scores = _marginal_family()
    default = dict((row.name, row.separated) for row in rank_with_ties(scores))
    holm = dict(
        (row.name, row.separated)
        for row in rank_with_ties(scores, correction="holm")
    )
    assert default == holm, "the default must be the corrected verdict"


def test_the_correction_can_only_retract_a_win_never_create_one():
    """Holm is strictly more conservative, so no tie may become a separation."""
    scores = _marginal_family()
    raw = {r.name: r.separated for r in rank_with_ties(scores, correction="none")}
    holm = {r.name: r.separated for r in rank_with_ties(scores, correction="holm")}
    for name in raw:
        if holm[name]:
            assert raw[name], (
                f"{name} is separated after correction but not before, which "
                "Holm cannot do"
            )


def test_the_correction_actually_bites_on_a_marginal_challenger():
    scores = _marginal_family()
    raw = {r.name: r.separated for r in rank_with_ties(scores, correction="none")}
    holm = {r.name: r.separated for r in rank_with_ties(scores, correction="holm")}
    assert raw["marginal"] and not holm["marginal"]
    # The unambiguous one survives either way, or the test proves nothing.
    assert raw["clear"] and holm["clear"]


def test_the_leader_is_never_separated_from_itself_under_either_mode():
    scores = _marginal_family()
    for correction in ("none", "holm"):
        ranked = rank_with_ties(scores, correction=correction)
        assert ranked[0].separated is False


def test_ranking_rows_still_unpack_as_three_tuples():
    """Callers destructure these; the shape is part of the contract."""
    ranked = rank_with_ties(_marginal_family())
    for name, mean, separated in ranked:
        assert isinstance(name, str)
        assert isinstance(mean, float)
        assert isinstance(separated, bool)
    assert ranked[0].name == "leader"
    assert ranked[0].mean == pytest.approx(-3.0)


def test_a_two_rule_ranking_is_one_test_so_the_correction_is_inert():
    """Holm on a family of one adjusts nothing, so the two modes must agree."""
    scores = {
        "leader": [-3.00, -3.10, -2.90, -3.05, -2.95],
        "other": [-1.20, -1.30, -1.10, -1.25, -1.15],
    }
    assert (
        rank_with_ties(scores, correction="none")
        == rank_with_ties(scores, correction="holm")
    )


def test_an_unknown_correction_is_refused():
    with pytest.raises(ValueError, match="bonferroni"):
        rank_with_ties(_marginal_family(), correction="bonferroni")


def test_zero_variance_groups_are_decided_on_their_means():
    """A rule that fails identically on every seed still has to be comparable."""
    constant_bad = [0.0, 0.0, 0.0, 0.0]
    constant_good = [-2.0, -2.0, -2.0, -2.0]
    result = compare_groups(constant_good, constant_bad)
    assert result.separated
    assert result.p_value == pytest.approx(0.0)
    assert result.gap == pytest.approx(2.0)


# --------------------------------------------------------------------------
# Comparing against a deterministic baseline
# --------------------------------------------------------------------------


def test_a_search_clearly_beating_a_constant_baseline_is_separated():
    search = [-3.9, -4.1, -3.8, -4.0, -3.95]
    result = compare_to_constant(search, -2.1)
    assert result.separated
    assert result.p_value < 0.01
    assert result.gap > 0  # the search scored lower, so better
    assert (result.n_a, result.n_b) == (5, 1)


def test_a_search_losing_to_a_constant_baseline_reports_a_negative_gap():
    search = [-1.80, -1.90, -1.70, -1.85, -1.75]
    result = compare_to_constant(search, -2.20)
    assert result.separated
    assert result.gap < 0  # the baseline is better; the sign must reveal it


def test_a_search_straddling_the_baseline_is_not_separated():
    search = [-2.6, -1.8, -2.9, -1.9, -2.4]
    assert not compare_to_constant(search, -2.3).separated


@pytest.mark.filterwarnings("ignore:Precision loss")
def test_one_sample_matches_welch_against_the_replicated_constant():
    """The clearer spelling must not change the answer."""
    search = [-3.21, -2.60, -3.90, -2.95, -3.40]
    constant = -2.579
    one = compare_to_constant(search, constant)
    welch = compare_groups(search, [constant] * len(search))
    assert one.p_value == pytest.approx(welch.p_value, rel=1e-9)
    assert one.gap == pytest.approx(welch.gap)


def test_a_constant_search_is_decided_on_equality():
    assert not compare_to_constant([-2.0] * 4, -2.0).separated
    assert compare_to_constant([-2.0] * 4, -1.0).separated


def test_too_few_seeds_refuses_to_decide_against_a_constant():
    result = compare_to_constant([-3.0], -2.0)
    assert not result.separated
    assert math.isnan(result.p_value)

    nan_baseline = compare_to_constant([-3.0, -3.1, -2.9], float("nan"))
    assert not nan_baseline.separated
    assert math.isnan(nan_baseline.p_value)


# --------------------------------------------------------------------------
# The degenerate case reports what it can actually support
# --------------------------------------------------------------------------


def test_zero_variance_carries_an_exact_bound_not_just_the_convention():
    """``p_value`` stays 0.0 for compatibility; ``exact_p`` says what n buys.

    Every seed identical and better than the baseline is the window regime's
    normal outcome, and it is where ``p = 0.0000`` appears in the README. The
    honest ceiling on that evidence is the one-sided sign test.
    """
    result = compare_to_constant([-2.0] * 5, -1.0)
    assert result.separated
    assert result.p_value == 0.0
    assert result.exact_p == pytest.approx(2.0 ** -5)  # 0.03125

    # Weaker with fewer seeds, and it does not clear 0.05 at n = 4.
    assert compare_to_constant([-2.0] * 4, -1.0).exact_p == pytest.approx(0.0625)


def test_exact_bound_is_absent_when_a_real_test_ran():
    spread = compare_to_constant([-2.0, -2.1, -1.9, -2.05, -1.95], -1.0)
    assert spread.p_value > 0.0
    assert math.isnan(spread.exact_p)

    # Matching the baseline exactly leaves no direction to test.
    assert math.isnan(compare_to_constant([-2.0] * 5, -2.0).exact_p)


def test_exact_bound_strengthens_monotonically_with_seeds():
    bounds = [compare_to_constant([-2.0] * n, -1.0).exact_p for n in range(2, 9)]
    assert all(later < earlier for earlier, later in zip(bounds, bounds[1:]))


# --------------------------------------------------------------------------
# Holm correction over a family of tests
# --------------------------------------------------------------------------


def test_holm_matches_a_worked_example():
    adjusted, reject = holm_adjust([0.01, 0.02, 0.03, 0.04, 0.05])
    assert adjusted == pytest.approx((0.05, 0.08, 0.09, 0.09, 0.09))
    assert reject == (True, False, False, False, False)


def test_holm_preserves_input_order():
    shuffled, _ = holm_adjust([0.05, 0.01, 0.03])
    in_order, _ = holm_adjust([0.01, 0.03, 0.05])
    assert shuffled[1] == pytest.approx(in_order[0])
    assert shuffled[2] == pytest.approx(in_order[1])
    assert shuffled[0] == pytest.approx(in_order[2])


def test_holm_is_monotone_in_the_sorted_p_values():
    """Adjusted values must not cross, or the rejection set would not nest."""
    raw = [0.001, 0.049, 0.05, 0.3, 0.9]
    adjusted, _ = holm_adjust(raw)
    ordered = [adjusted[i] for i in sorted(range(len(raw)), key=lambda i: raw[i])]
    assert all(b >= a for a, b in zip(ordered, ordered[1:]))


def test_holm_sits_between_uncorrected_and_bonferroni():
    raw = [0.004, 0.011, 0.02, 0.04]
    _, holm = holm_adjust(raw, alpha=0.05)
    uncorrected = [p < 0.05 for p in raw]
    bonferroni = [p < 0.05 / len(raw) for p in raw]
    assert sum(bonferroni) <= sum(holm) <= sum(uncorrected)


def test_holm_on_a_single_test_changes_nothing():
    adjusted, reject = holm_adjust([0.04])
    assert adjusted[0] == pytest.approx(0.04)
    assert reject == (True,)


def test_holm_never_exceeds_one():
    adjusted, _ = holm_adjust([0.6, 0.7, 0.8])
    assert all(value <= 1.0 for value in adjusted)


def test_holm_excludes_tests_that_could_not_run():
    """A NaN is a comparison nobody made; it must not shrink the real ones."""
    with_nan, reject = holm_adjust([0.01, float("nan"), 0.02])
    without, _ = holm_adjust([0.01, 0.02])
    assert math.isnan(with_nan[1])
    assert not reject[1]
    assert with_nan[0] == pytest.approx(without[0])
    assert with_nan[2] == pytest.approx(without[1])


def test_holm_handles_degenerate_input():
    assert holm_adjust([]) == ((), ())
    adjusted, reject = holm_adjust([float("nan")])
    assert math.isnan(adjusted[0])
    assert reject == (False,)
