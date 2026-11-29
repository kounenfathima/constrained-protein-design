"""Every figure the README quotes must match the record the code produced.

This file exists because the README drifted and nothing caught it. Three
reported figures came from a parameter setting the committed code no longer
used, and one was copied from a script that was never committed. The prose was
the only place those numbers lived, so there was nothing to disagree with.

Now ``experiments/reported.py`` writes ``reported_numbers.json`` from
``results/``, and these tests parse the README and compare. Drift fails in
both directions: regenerate the record after a code change and these fail
until the prose is updated; hand-edit a number in the prose and they fail at
once.

They need no data and no network -- both the README and the record are
committed.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
README = ROOT / "README.md"
RECORD = ROOT / "reported_numbers.json"

#: README prose uses a typographic minus; the record uses ASCII.
MINUS = "−"

#: A README figure is printed to 2 or 3 decimals, so it may differ from the
#: stored value by up to half of the last place shown.
TOLERANCE = 0.0051


@pytest.fixture(scope="module")
def record() -> dict:
    assert RECORD.exists(), (
        f"{RECORD.name} is missing; run `python experiments/reported.py` to write it"
    )
    return json.loads(RECORD.read_text(encoding="utf-8"))


#: Prose lives in the README and in docs/. These tests guard the *claims*, not
#: the file they happen to sit in, so a section moved out of the README to keep
#: it readable must not silently escape its drift check. The fixture is still
#: called ``readme`` because that is what every test below reads it as.
DOCS = ROOT / "docs"


#: Excluded from the prose fixture below. ``claims.md`` is a registry *about*
#: claims, so it quotes the ones it rejects in order to mark them rejected --
#: C4 spells out "costs GB1 1.4 and GRB2-SH3 7.1 kcal/mol" precisely to label
#: it wrong. Several tests here ban a phrase from the prose; run against the
#: ledger they would fire on the rejection itself. The prose asserts claims,
#: the ledger records them, and only the first is checked for what it asserts.
LEDGER = "claims.md"


@pytest.fixture(scope="module")
def readme() -> str:
    parts = [README.read_text(encoding="utf-8")]
    if DOCS.is_dir():
        parts += [
            path.read_text(encoding="utf-8")
            for path in sorted(DOCS.glob("*.md"))
            if path.name != LEDGER
        ]
    return "\n\n".join(parts)


def _number(cell: str) -> float | None:
    """Pull a signed float out of one markdown table cell, or None if absent."""
    text = cell.replace(MINUS, "-").replace("**", "").replace("`", "").strip()
    match = re.search(r"[-+]?\d+\.\d+", text)
    return float(match.group()) if match else None


def _table_rows(text: str, first_header: str) -> dict[str, list[str]]:
    """Rows of the markdown table whose header line starts with ``first_header``.

    Returns a mapping from the first cell to the remaining cells.
    """
    rows: dict[str, list[str]] = {}
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if not line.startswith(f"| {first_header} |"):
            continue
        for body in lines[i + 2:]:
            if not body.startswith("|"):
                break
            cells = [c.strip() for c in body.strip().strip("|").split("|")]
            if cells and not set(cells[0]) <= {"-", ":"}:
                rows[cells[0]] = cells[1:]
        break
    return rows


# --------------------------------------------------------------------------
# Settings quoted in prose
# --------------------------------------------------------------------------


def test_the_readme_quotes_the_budget_the_results_were_made_with(readme, record):
    budget = record["settings"]["budget"]
    assert f"{budget} oracle calls" in readme, (
        f"the README should say '{budget} oracle calls'; the results were produced "
        "at that budget. This is the exact mismatch that made the documented "
        "commands irreproducible once before."
    )
    # Scripts deliberately use different budgets, but the README must not
    # advertise one that nothing was actually run at.
    allowed = {str(b) for b in record["settings"]["budgets_used"]}
    quoted = set(re.findall(r"(\d{2,5}) oracle calls", readme))
    assert quoted <= allowed, (
        f"README quotes budgets nothing was run at: {sorted(quoted - allowed)}; "
        f"results exist for {sorted(allowed)}"
    )


def test_the_readme_quotes_the_seed_count_that_was_run(readme, record):
    assert f"{record['settings']['n_seeds']} seeds" in readme


def test_the_readme_quotes_the_number_of_designs_returned(readme, record):
    # The prose wraps, so compare on whitespace-normalised text.
    flat = " ".join(readme.split())
    assert f"{record['settings']['n_designs_returned']} designs returned" in flat


# --------------------------------------------------------------------------
# The baselines table
# --------------------------------------------------------------------------


def test_every_domain_in_the_record_has_a_row_in_the_baselines_table(readme, record):
    rows = _table_rows(readme, "domain")
    assert rows, "could not find the baselines table in the README"
    for domain in record["baselines"]["additive"]:
        assert domain in rows, f"{domain} is in the record but has no README row"


@pytest.mark.parametrize("domain", ["GB1", "GRB2-SH3", "PSD95-PDZ3"])
def test_the_baselines_table_matches_the_record(readme, record, domain):
    """Column by column, the prose must equal what the code emitted."""
    stored = record["baselines"]["additive"][domain]
    cells = _table_rows(readme, "domain")[domain]
    # exact optimum | rank once | forward | best rule | gap | p | verdict
    expected = [
        ("exact optimum", stored["exact_optimum"]),
        ("greedy rank-once", stored["greedy"]),
        ("greedy forward", stored["forward"]),
        ("best rule", stored["best_rule_mean"]),
        ("gap", stored["gap"]),
        ("p value", stored["p_value"]),
    ]
    for index, (label, want) in enumerate(expected):
        got = _number(cells[index])
        assert got is not None, f"{domain}: no number in the {label} cell"
        assert abs(got - want) <= TOLERANCE, (
            f"{domain} {label}: README says {got}, the record says {want}. "
            "Re-run experiments/reported.py and update the README."
        )


def test_the_verdict_wording_matches_the_significance_result(readme, record):
    """A domain the sort wins must not be described as tied, or vice versa."""
    rows = _table_rows(readme, "domain")
    for domain, stored in record["baselines"]["additive"].items():
        verdict = rows[domain][-1].lower()
        if stored["loses_to_greedy"]:
            assert "sort wins" in verdict, (
                f"{domain}: the sort beats the search (p = {stored['p_value']}) "
                f"but the README says {verdict!r}"
            )
        elif stored["beats_greedy"]:
            assert "search" in verdict
        else:
            assert "tied" in verdict or "not separated" in verdict, (
                f"{domain}: not separated, but the README says {verdict!r}"
            )


# --------------------------------------------------------------------------
# The synthetic block
# --------------------------------------------------------------------------


def _labelled(readme: str, label: str) -> float:
    match = re.search(rf"{re.escape(label)}\s+(-?\d+\.\d+)", readme)
    assert match, f"could not find {label!r} in the README"
    return float(match.group(1))


#: Rule keys as the prose spells them.
RULE_DISPLAY = {
    "lagrangian": "Lagrangian",
    "fixed_penalty": "Fixed penalty",
    "scalarization_w0.5": "Scalarization (w=0.5)",
    "scalarization_sweep": "Scalarization",
    "optimize_then_reject": "Optimize-then-reject",
    "nsga2": "NSGA-II",
}


def test_the_synthetic_block_matches_the_record(readme, record):
    stored = record["baselines"]["synthetic"]["synthetic"]
    # The winning rule is read from the record, not hardcoded, so a change of
    # winner shows up as a prose mismatch rather than silently passing.
    label = f"best rule ({RULE_DISPLAY[stored['best_rule']]})"
    assert _labelled(readme, label) == pytest.approx(
        stored["best_rule_mean"], abs=TOLERANCE
    )
    assert _labelled(readme, "greedy, rank once") == pytest.approx(
        stored["greedy"], abs=TOLERANCE
    )
    assert _labelled(readme, "greedy, forward") == pytest.approx(
        stored["forward"], abs=TOLERANCE
    )

    gap = re.search(r"gap \+(\d+\.\d+) kcal/mol, p = (\d+\.\d+)", readme)
    assert gap, "could not find the synthetic gap/p line in the README"
    assert float(gap.group(1)) == pytest.approx(stored["gap"], abs=TOLERANCE)
    assert float(gap.group(2)) == pytest.approx(stored["p_value"], abs=TOLERANCE)


#: Words that would oversell a p = 0.05 result, and words that honestly hedge it.
OVERSTATED = ("decisive", "decisively", "comfortably", "convincingly", "robustly")
HEDGED = ("marginal", "only just", "slim", "by a hair", "barely", "narrow")


def _section(readme: str, heading: str) -> str:
    """The text under one heading, up to the next heading of any level."""
    lines = readme.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == heading:
            out = []
            for body in lines[i + 1:]:
                if body.startswith("#"):
                    break
                out.append(body)
            return chr(10).join(out)
    raise AssertionError(f"heading {heading!r} not found in the README")


def test_the_synthetic_claim_is_not_overstated(readme, record):
    """The one place the search wins is marginal; that section has to say so.

    Scoped to the section that makes the claim, not the whole document. A
    document-wide keyword search passes as soon as any hedge word appears
    anywhere, which is not the same as hedging the claim in question -- it let
    an edit from "only just" to "decisively" through unnoticed.
    """
    stored = record["baselines"]["synthetic"]["synthetic"]
    assert stored["beats_greedy"], "the record no longer shows a synthetic win"
    if stored["p_value"] <= 0.01:
        return
    body = _section(readme, "### The cause is the oracle, not the rules").lower()
    assert any(word in body for word in HEDGED), (
        f"the synthetic win is p = {stored['p_value']}, which is marginal, but the "
        "section claiming it uses none of: " + ", ".join(HEDGED)
    )
    overstated = [word for word in OVERSTATED if word in body]
    assert not overstated, (
        f"the synthetic win is p = {stored['p_value']}, but the section describes "
        f"it as {overstated}"
    )


# --------------------------------------------------------------------------
# The record itself
# --------------------------------------------------------------------------


def test_the_record_is_sorted_and_diffable():
    """A reviewer should see which figures a change moved, in one git diff."""
    raw = RECORD.read_text(encoding="utf-8")
    assert raw == json.dumps(json.loads(raw), indent=2, sort_keys=True) + "\n", (
        "reported_numbers.json is not in canonical form; "
        "re-run experiments/reported.py"
    )


# --------------------------------------------------------------------------
# The two-regime window table
# --------------------------------------------------------------------------

WINDOW_HEADER = (
    "| domain | window | width | widened | regime | best rule | greedy | gap "
    "| *p* | verdict |"
)

#: The table comparing the superseded window rule against the corrected one.
WINDOW_RULE_HEADER = (
    "| domain | old window | width | widened | new window | width | widened |"
)


def _window_table(readme: str) -> dict[tuple[str, str], list[str]]:
    """Rows of the window table, keyed by (domain, regime).

    The table repeats the domain only on its first row, so the domain carries
    down until the next one names itself.
    """
    lines = readme.splitlines()
    start = lines.index(WINDOW_HEADER)
    rows: dict[tuple[str, str], list[str]] = {}
    domain = ""
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        if cells[0]:
            domain = cells[0]
        regime = cells[4].replace("**", "").strip()
        rows[(domain, regime)] = cells
    return rows


def test_the_window_table_lists_every_domain_in_the_record(readme, record):
    rows = _window_table(readme)
    for domain in record["windows"]:
        for regime in ("unbounded", "window"):
            assert (domain, regime) in rows, f"{domain}/{regime} missing from the window table"


@pytest.mark.parametrize("domain", ["GB1", "GRB2-SH3", "PSD95-PDZ3", "synthetic"])
def test_the_window_table_matches_the_record(readme, record, domain):
    stored = record["windows"][domain]
    rows = _window_table(readme)

    # The window, its width and the widening count, stated once per domain.
    first = rows[(domain, "unbounded")]
    bounds = re.findall(r"[-+]?\d+\.\d+", first[1].replace(MINUS, "-"))
    assert len(bounds) == 2, f"{domain}: could not read the window bounds"
    assert float(bounds[0]) == pytest.approx(stored["window_lo"], abs=TOLERANCE)
    assert float(bounds[1]) == pytest.approx(stored["window_hi"], abs=TOLERANCE)
    assert _number(first[2]) == pytest.approx(stored["window_width"], abs=TOLERANCE)
    assert first[3].rstrip("x×") == str(stored["widenings"])

    for regime, key in (("unbounded", "minimize"), ("window", "window")):
        cells = rows[(domain, regime)]
        want = stored[key]
        for index, name in ((5, "best_rule_cost"), (6, "greedy_cost"), (7, "gap"), (8, "p_value")):
            got = _number(cells[index])
            assert got is not None, f"{domain}/{regime}: no number in the {name} cell"
            assert abs(got - want[name]) <= TOLERANCE, (
                f"{domain}/{regime} {name}: README says {got}, record says {want[name]}"
            )


def test_the_window_verdicts_match_the_significance_results(readme, record):
    rows = _window_table(readme)
    for domain, stored in record["windows"].items():
        for regime, key in (("unbounded", "minimize"), ("window", "window")):
            verdict = rows[(domain, regime)][-1].replace("**", "").lower()
            if stored[key]["beats_greedy"]:
                assert "search wins" in verdict, (
                    f"{domain}/{regime}: the search separates "
                    f"(p = {stored[key]['p_value']}) but the README says {verdict!r}"
                )
            else:
                assert "search wins" not in verdict, (
                    f"{domain}/{regime}: not separated "
                    f"(p = {stored[key]['p_value']}) but the README claims a win"
                )


MEASURED = ("GB1", "GRB2-SH3", "PSD95-PDZ3")


def _flipped(record) -> list[str]:
    """"Flips" means a specific thing: not separated unbounded, separated windowed."""
    return [
        d for d in MEASURED
        if not record["windows"][d]["minimize"]["beats_greedy"]
        and record["windows"][d]["window"]["beats_greedy"]
    ]


def _claimed(readme: str, label: str) -> list[str]:
    """The domains the README names after ``label``, in its summary line."""
    match = re.search(rf"\*\*{label}:\*\* ([^.]*)\.", readme)
    assert match, f"the window section states no {label!r} line"
    return [d.strip() for d in match.group(1).split(",") if d.strip()]


def test_the_window_rescues_exactly_the_domains_the_prose_claims(readme, record):
    """The prose names which domains flip; the record decides which ones do.

    An earlier version of this test asserted that all three flip. That made
    it a test of the result rather than of agreement between the prose and
    the record, so correcting the window-selection rule broke the test
    instead of the claim.
    """
    flipped = _flipped(record)
    held = [d for d in MEASURED if d not in flipped]
    assert sorted(_claimed(readme, "Flips on")) == sorted(flipped), (
        f"the record says {flipped} flip"
    )
    assert sorted(_claimed(readme, "Does not flip on")) == sorted(held), (
        f"the record says {held} do not flip"
    )


def _rule_table(readme: str) -> dict[str, list[str]]:
    """Rows of the old-rule/new-rule comparison, keyed by domain, cells intact."""
    lines = readme.splitlines()
    start = lines.index(WINDOW_RULE_HEADER)
    rows: dict[str, list[str]] = {}
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        rows[cells[0]] = cells
    return rows


def test_the_window_rule_comparison_matches_the_record(readme, record):
    """Both rules are reported, so both have to agree with what was run."""
    rows = _rule_table(readme)
    for domain, stored in record["windows"].items():
        assert domain in rows, f"{domain} missing from the window-rule comparison"
        cells = rows[domain]
        for offset, entry in ((1, stored["naive"]), (4, stored)):
            bounds = re.findall(r"[-+]?\d+\.\d+", cells[offset].replace(MINUS, "-"))
            assert len(bounds) == 2, f"{domain}: unreadable window in column {offset}"
            assert float(bounds[0]) == pytest.approx(entry["window_lo"], abs=TOLERANCE)
            assert float(bounds[1]) == pytest.approx(entry["window_hi"], abs=TOLERANCE)
            assert _number(cells[offset + 1]) == pytest.approx(
                entry["window_width"], abs=TOLERANCE
            )
            assert cells[offset + 2].replace("**", "").rstrip("x×") == str(
                entry["widenings"]
            )


def test_a_track_that_widened_cannot_be_claimed_as_one_that_did_not(readme, record):
    """The positive direction is in the declared-once table; this is the other.

    Stated as an absence rather than a presence, because the phrase to look
    for only exists while the claim is true: a conditional guard that reads
    ``if phrase in readme`` passes the moment the phrase is reworded.
    """
    widened = {d: e["widenings"] for d, e in record["windows"].items()
               if e["widenings"]}
    if not widened:
        return
    flat = " ".join(readme.split())
    assert "needed it" not in flat or "0×" not in flat, (
        f"{widened} needed widening; the README must not claim none did"
    )


def test_a_superseded_rule_stays_checkable(readme):
    """A correction has to be verifiable, not merely announced.

    This used to also require the prose to narrate its own revision history
    ("an earlier version of this section said..."). That was the wrong guard.
    The repository has never been public, so there is no published claim for a
    note to correct, and git history already records what changed. What
    actually matters is that the superseded rule is still runnable and its
    numbers are still in the table, so a reader can reproduce both placements
    and check the correction rather than take it on trust. Revision history
    belongs in commit messages and `docs/claims.md`.
    """
    assert "--rule naive" in readme, (
        "the superseded window rule must stay runnable for the correction to "
        "be checkable"
    )
    flat = " ".join(readme.split())
    assert "`naive` columns" in flat, (
        "the superseded rule's numbers must stay in the table beside the "
        "corrected ones"
    )


# --------------------------------------------------------------------------
# The uncertainty table
# --------------------------------------------------------------------------

UNCERTAINTY_HEADER = "| rule | GB1 | GRB2-SH3 | PSD95-PDZ3 |"
DISPLAY_TO_KEY = {
    "Optimize-then-reject": "optimize_then_reject",
    "Fixed penalty": "fixed_penalty",
    "Lagrangian": "lagrangian",
    "Scalarization (`w`=0.5)": "scalarization_w0.5",
    "Scalarization (sweep)": "scalarization_sweep",
    "NSGA-II": "nsga2",
}


def _uncertainty_table(readme: str) -> dict[str, list[str]]:
    lines = readme.splitlines()
    start = lines.index(UNCERTAINTY_HEADER)
    rows = {}
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        rows[cells[0]] = cells[1:]
    return rows


def _percents(cell: str) -> list[float]:
    """The nominal -> expected -> confident triple from one cell, as fractions."""
    text = cell.replace("**", "")
    return [int(v) / 100.0 for v in re.findall(r"(\d+)%", text)]


@pytest.mark.parametrize("display,key", list(DISPLAY_TO_KEY.items()))
def test_the_uncertainty_table_matches_the_record(readme, record, display, key):
    rows = _uncertainty_table(readme)
    assert display in rows, f"{display} has no row in the uncertainty table"
    for column, domain in enumerate(("GB1", "GRB2-SH3", "PSD95-PDZ3")):
        stored = record["uncertainty"][domain][key]
        got = _percents(rows[display][column])
        assert len(got) == 3, f"{display}/{domain}: expected three percentages, got {got}"
        for value, name in zip(got, ("nominal", "expected", "confident_0.05")):
            # The README rounds to whole percent, so half a point of slack,
            # plus a hair so an exact 0.005 does not fail on binary rounding.
            assert abs(value - stored[name]) <= TOLERANCE, (
                f"{display}/{domain} {name}: README says {value:.1%}, "
                f"record says {stored[name]:.1%}"
            )


def test_the_prose_names_the_rule_that_actually_degrades_most(readme, record):
    """The headline claim must follow the data, not the other way round."""
    worst = {}
    for domain, rules in record["uncertainty"].items():
        # Among rules that report a high nominal rate, which keeps least of it?
        candidates = {r: v for r, v in rules.items() if v["nominal"] >= 0.9}
        worst[domain] = min(candidates, key=lambda r: candidates[r]["confident_0.05"])
    assert worst["GB1"] == "optimize_then_reject"
    assert worst["PSD95-PDZ3"] == "optimize_then_reject"
    flat = " ".join(readme.split())
    assert "Optimize-then-reject reports a perfect 100% on all three domains" in flat

    otr = record["uncertainty"]
    low = sorted(
        otr[d]["optimize_then_reject"]["confident_0.05"] for d in ("GB1", "PSD95-PDZ3")
    )
    assert f"{low[0] * 100:.0f}–{low[1]:.0%} of it on two of them" in flat, (
        "the range quoted for optimize-then-reject no longer matches the record"
    )


def test_the_independence_assumption_is_stated(readme):
    """A propagated error that assumes independence has to say so."""
    flat = " ".join(readme.split())
    assert "quadrature, which treats them as independent" in flat
    assert "lower bound on the real ones" in flat


# --------------------------------------------------------------------------
# The diversity table
# --------------------------------------------------------------------------

DIVERSITY_RULES = {
    "Lagrangian": "lagrangian",
    "Fixed penalty": "fixed_penalty",
    "Scalarization (`w`=0.5)": "scalarization_w0.5",
    "Scalarization (sweep)": "scalarization_sweep",
    "Optimize-then-reject": "optimize_then_reject",
    "NSGA-II": "nsga2",
}


def _diversity_table(readme: str) -> dict[str, list[str]]:
    """The diversity table, distinguished from the uncertainty one by its cells.

    Both tables share a header, so the diversity table is the one whose cells
    hold a bare number rather than a percentage triple.
    """
    lines = readme.splitlines()
    for start, line in enumerate(lines):
        if line != UNCERTAINTY_HEADER:
            continue
        rows = {}
        for body in lines[start + 2:]:
            if not body.startswith("|"):
                break
            cells = [c.strip() for c in body.strip().strip("|").split("|")]
            rows[cells[0]] = cells[1:]
        if not any("%" in c for cells in rows.values() for c in cells):
            return rows
    raise AssertionError("could not find the diversity table in the README")


@pytest.mark.parametrize("display,key", list(DIVERSITY_RULES.items()))
def test_the_diversity_table_matches_the_record(readme, record, display, key):
    rows = _diversity_table(readme)
    assert display in rows, f"{display} has no row in the diversity table"
    for column, domain in enumerate(("GB1", "GRB2-SH3", "PSD95-PDZ3")):
        stored = record["diversity"][domain][key]["feasible_mean_distance"]
        cell = rows[display][column].replace("**", "").strip()
        if stored is None:
            assert cell in ("\u2014", "-", "none"), (
                f"{display}/{domain}: no feasible designs, so the cell must be a dash"
            )
            continue
        got = _number(cell)
        assert got is not None, f"{display}/{domain}: no number in the cell"
        assert abs(got - stored) <= 0.0051, (
            f"{display}/{domain}: README says {got}, record says {stored}"
        )


def test_the_prose_names_the_domains_where_the_suspicion_held(readme, record):
    """Whether optimize-then-reject concentrates is a finding, not an assumption."""
    peers = ("lagrangian", "fixed_penalty", "scalarization_w0.5")
    concentrates = []
    for domain, rules in record["diversity"].items():
        mine = rules["optimize_then_reject"]["feasible_mean_distance"]
        theirs = [rules[r]["feasible_mean_distance"] for r in peers]
        if mine is not None and all(t is not None for t in theirs):
            if mine < sum(theirs) / len(theirs):
                concentrates.append(domain)
    assert concentrates == ["GRB2-SH3"], (
        f"which domains optimize-then-reject concentrates on has changed: "
        f"{concentrates}; the README says GRB2-SH3 only"
    )
    flat = " ".join(readme.split())
    assert "On GRB2-SH3, yes." in flat
    assert "On GB1 and PSD95-PDZ3, no." in flat


# --------------------------------------------------------------------------
# The additivity bound
# --------------------------------------------------------------------------

ADDITIVITY_HEADER = "| domain | assay | doubles | ρ |"


def test_the_additivity_table_matches_the_record(readme, record):
    lines = readme.splitlines()
    start = lines.index(ADDITIVITY_HEADER)
    seen = set()
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        domain, assay = cells[0], cells[1]
        stored = record["additivity"][domain][assay]
        seen.add((domain, assay))
        n = int(cells[2].replace(",", ""))
        assert n == stored["n_doubles"], f"{domain}/{assay}: double count differs"
        rho = _number(cells[3])
        assert rho is not None and abs(rho - stored["rho_agreement"]) <= TOLERANCE, (
            f"{domain}/{assay}: README says rho={rho}, record says "
            f"{stored['rho_agreement']}"
        )
    expected = {(d, a) for d, assays in record["additivity"].items() for a in assays}
    assert seen == expected, f"table and record disagree on rows: {seen ^ expected}"


def _headline_domain(readme: str) -> str:
    """Which domain the headline figure is drawn on, from the figure it embeds.

    Read out of the README rather than hardcoded, so that pointing the
    headline at another domain moves this check with it.
    """
    match = re.search(r"figures/headline_tau_sweep_additive_([A-Za-z0-9-]+)\.png",
                      readme)
    assert match, "no headline figure in the README to read a domain from"
    return match.group(1)


WEAKEST_CLAIM = "The headline domain is the weakest one"


def test_the_readme_admits_the_headline_domain_is_the_weakest(readme, record):
    """Consistency, not a fixed answer.

    An earlier version asserted that the weakest pair *is* GRB2-SH3 binding,
    which made it a test of the result: a record where some other pair came
    out weakest would fail the test rather than contradict the prose. It now
    requires the claim exactly when the record supports it, and forbids it
    otherwise -- the flattering direction is the one worth guarding.
    """
    worst = min(
        ((d, a, v["rho_agreement"]) for d, assays in record["additivity"].items()
         for a, v in assays.items()),
        key=lambda row: row[2],
    )
    flat = " ".join(readme.split())
    claimed = WEAKEST_CLAIM in flat
    holds = worst[:2] == (_headline_domain(readme), "Binding")
    if holds:
        assert claimed, (
            f"{worst[0]}/{worst[1]} is the weakest pair in the record and it is "
            "the headline domain; the README has to say so"
        )
    else:
        assert not claimed, (
            f"the weakest pair is now {worst[0]}/{worst[1]}, not the headline "
            "domain; the README still claims otherwise"
        )


def test_the_readme_says_the_bound_stops_at_doubles(readme):
    """Overclaiming the scope of this bound would be the easy mistake."""
    flat = " ".join(readme.split())
    assert "Table S6 stops at doubles" in flat
    assert "nothing here measures it at three or four" in flat


# --------------------------------------------------------------------------
# The documentation has to render
# --------------------------------------------------------------------------
#
# Every test above reads the prose as text, so a table can be checked for the
# right numbers while being structurally broken on the page. That happened: an
# edit that replaced a section searched for the next "---" to find its end,
# matched the table's own |---|---| separator instead of the section rule, and
# left eight orphaned rows rendering as literal text. A separate edit appended
# a ledger row after a blank line, detaching it from its table. Neither is
# visible to a test that only reads values.


def _markdown_files():
    return [README] + sorted(DOCS.glob("*.md")) if DOCS.is_dir() else [README]


def _table_defects(path: Path) -> list[str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    defects, in_fence = [], False
    for i, line in enumerate(lines, start=1):
        if line.strip().startswith("```"):
            in_fence = not in_fence
        if in_fence:
            continue
        stripped = line.strip()
        previous = lines[i - 2].strip() if i >= 2 else ""
        following = lines[i].strip() if i < len(lines) else ""

        # A separator row. A bare "---" is a horizontal rule, so require a pipe.
        if "|" in stripped and re.fullmatch(
            r"\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?", stripped
        ):
            if not previous.startswith("|"):
                defects.append(f"{path.name}:{i} separator row with no header above it")
            elif stripped.count("|") != previous.count("|"):
                defects.append(
                    f"{path.name}:{i} separator has {stripped.count('|')} columns, "
                    f"header has {previous.count('|')}"
                )

        # A row with no table on either side renders as a paragraph of pipes.
        if stripped.startswith("|") and stripped.endswith("|") and len(stripped) > 2:
            if not previous.startswith("|") and not following.startswith("|"):
                defects.append(f"{path.name}:{i} table row detached from its table")
    return defects


@pytest.mark.parametrize(
    "path", _markdown_files(), ids=lambda p: p.name
)
def test_every_markdown_table_is_well_formed(path):
    """A table can hold the right numbers and still be broken on the page."""
    defects = _table_defects(path)
    assert not defects, "malformed markdown tables:\n  " + "\n  ".join(defects)


# --------------------------------------------------------------------------
# What the additive surrogate costs a search
# --------------------------------------------------------------------------
#
# This section makes the one claim in the repo that connects a surrogate
# measurement to an optimizer outcome, so it is the easiest place to overstate
# something. Two specific overstatements are guarded: transferring the synthetic
# kcal/mol cost to a real domain, and claiming a threshold the sample size
# cannot locate.

COUPLING_HEADER = "| interaction residual | objective regret | 95% CI | false feasibility |"


def test_the_coupling_cost_table_matches_the_record(readme, record):
    rows = record.get("coupling_cost", {}).get("by_interaction_share", {})
    assert rows, (
        "no coupling record; run `python experiments/coupling_threshold.py` "
        "then `python experiments/reported.py`"
    )
    lines = readme.splitlines()
    start = lines.index(COUPLING_HEADER)
    seen = 0
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        share = cells[0].replace("**", "").strip()
        assert share in rows, (
            f"the README quotes an interaction share of {share} that the record "
            f"does not contain; it has {sorted(rows)}"
        )
        stored = rows[share]
        seen += 1

        regret = _number(cells[1])
        assert regret is not None and abs(
            regret - stored["objective_regret"]
        ) <= 0.011, (
            f"share {share}: README regret {regret}, record "
            f"{stored['objective_regret']}"
        )
        if "—" not in cells[2] and "-" != cells[2]:
            lo, hi = _interval(cells[2])
            assert abs(lo - stored["regret_lo"]) <= 0.011
            assert abs(hi - stored["regret_hi"]) <= 0.011
        false_feas = _number(cells[3])
        assert false_feas is not None and abs(
            false_feas - stored["false_feasibility"]
        ) <= TOLERANCE
    assert seen >= 3, "the cost table should quote more than a couple of rows"


def test_the_synthetic_cost_is_not_transferred_to_a_real_domain(readme):
    """The regret is measured on one synthetic landscape.

    Its kcal/mol value says nothing about GB1 or GRB2-SH3, whose coupling
    structure, energy scale and design space all differ. The share is on a
    shared scale; the cost is not. The README has to say so.
    """
    flat = " ".join(readme.split())
    assert "not** transferable" in flat or "not transferable" in flat, (
        "the README must state that the synthetic kcal/mol cost does not "
        "transfer to the measured domains"
    )
    for overreach in (
        "the additive assumption costs grb2-sh3",
        "costs gb1 1.4",
        "grb2-sh3 loses 7.1",
    ):
        assert overreach not in flat.lower(), (
            f"{overreach!r} transfers a synthetic cost onto a real domain"
        )


def test_no_threshold_is_claimed_while_the_verdict_is_seed_unstable(readme, record):
    """The negative result has to stay negative.

    The intended headline was a coupling threshold at which the benchmark's
    verdict changes. The truth-driven separated set is not stable to dropping
    one seed -- at coupling zero included, where the surrogate *is* the truth
    -- so no threshold is identifiable. If that ever becomes stable, this test
    stops requiring the disclaimer.
    """
    coupling = record.get("coupling_cost", {})
    if not coupling or coupling.get("verdict_stable_to_one_seed") is None:
        return
    flat = " ".join(readme.split())
    if not coupling["verdict_stable_to_one_seed"]:
        assert "cannot be answered at five seeds" in flat, (
            "the verdict is not stable to one seed, so the README must say the "
            "threshold question is unanswered rather than report a threshold"
        )
        # Scoped to an asserted NUMERIC threshold on coupling or interaction.
        # A blanket ban on the word catches unrelated prose -- the related-work
        # section says a method is "useful when the threshold is unknown",
        # which is a different subject entirely.
        asserted = re.findall(
            r"(?:coupling|interaction)[^.]{0,40}threshold[^.]{0,20}?\b0\.\d+"
            r"|threshold[^.]{0,30}(?:coupling|interaction)[^.]{0,20}?\b0\.\d+"
            r"|verdict (?:changes|breaks|flips)[^.]{0,20}\b0\.\d+",
            flat.lower(),
        )
        assert not asserted, (
            f"{asserted!r} asserts a coupling threshold the sample size cannot "
            "locate"
        )


def test_the_decomposition_self_check_is_reported(readme):
    """The controlled validation is the strongest evidence the module works;
    leaving it out of the prose would waste it."""
    flat = " ".join(readme.split())
    # The table header specifically, not a loose mention: "coupling variance"
    # appears in the surrounding prose too, so an `or` on it would make this
    # test pass without the check being reported at all.
    assert "| coupling variance / total |" in flat, (
        "the README should report the zero-noise check that the residual "
        "equals the coupling variance, as its own column"
    )


# --------------------------------------------------------------------------
# The ranking table
# --------------------------------------------------------------------------
#
# This table went stale and nothing caught it. NSGA-II was added to the
# comparison, the code's ranking changed on all three domains, and the prose
# kept the old five-rule ordering for three commits. Every *number* in the
# README was still right; the drift was in the `=` and `>` between the rule
# names, which no number-checking test could see. These parse the relations.

RANKING_HEADER = "| domain | ranking at the tightest tau |"

#: README display name -> the rule name the code uses. Note this is the
#: inverse of RULE_DISPLAY above, which goes code name -> display name.
RANKING_RULE_NAMES = {
    "NSGA-II": "nsga2",
    "optimize-then-reject": "optimize_then_reject",
    "fixed penalty": "fixed_penalty",
    "Lagrangian": "lagrangian",
    "scalarization": "scalarization_w0.5",
    "sweep": "scalarization_sweep",
}


def _parse_ranking(cell: str) -> str:
    """Turn a README ranking cell into the code's own relational string."""
    text = cell.replace("**", "").strip()
    tokens = re.split(r"\s+([=>])\s+", text)
    out = []
    for i, token in enumerate(tokens):
        if token in ("=", ">"):
            out.append(token)
            continue
        name = token.strip()
        assert name in RANKING_RULE_NAMES, (
            f"{name!r} in the README ranking table is not a known rule display "
            f"name; known: {sorted(RANKING_RULE_NAMES)}"
        )
        out.append(RANKING_RULE_NAMES[name])
    return " ".join(out)


def test_the_ranking_table_matches_the_record(readme, record):
    """The relations, not just the numbers."""
    rankings = record.get("rankings", {}).get("additive", {})
    assert rankings, (
        "no ranking record; run `python experiments/replication.py` then "
        "`python experiments/reported.py`"
    )
    lines = readme.splitlines()
    start = lines.index(RANKING_HEADER)
    seen = set()
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        domain = cells[0]
        stored = rankings[domain]
        seen.add(domain)
        assert _parse_ranking(cells[1]) == stored["ranking_holm"], (
            f"{domain}: the README ranking is\n  {_parse_ranking(cells[1])}\n"
            f"but the code produces\n  {stored['ranking_holm']}"
        )
    assert seen == set(rankings), (
        f"table and record disagree on domains: {seen ^ set(rankings)}"
    )


def test_every_rule_in_the_comparison_appears_in_every_ranking_row(readme, record):
    """The exact failure that went unnoticed: a rule joined the comparison and
    the prose did not list it."""
    rankings = record.get("rankings", {}).get("additive", {})
    lines = readme.splitlines()
    start = lines.index(RANKING_HEADER)
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        domain = cells[0]
        listed = [t for t in _parse_ranking(cells[1]).split() if t not in ("=", ">")]
        assert len(listed) == rankings[domain]["n_rules"], (
            f"{domain}: the comparison runs {rankings[domain]['n_rules']} rules "
            f"but the README row lists {len(listed)}"
        )
        assert len(set(listed)) == len(listed), f"{domain}: a rule is listed twice"


def test_the_tie_claim_matches_how_many_actually_tie(readme, record):
    """"The top three are indistinguishable" was true before NSGA-II joined
    and false afterwards. Pin the count to the record."""
    rankings = record.get("rankings", {}).get("additive", {})
    if not rankings:
        return
    fewest = min(v["n_tied_with_leader"] for v in rankings.values())
    flat = " ".join(readme.split())
    words = {"two": 2, "three": 3, "four": 4, "five": 5, "six": 6}

    # Only "top N ... indistinguishable" is a tie claim. "the gap between the
    # top two rules" is a different sentence about a different thing, and a
    # blanket ban on the phrase would fail on it.
    claims = re.findall(
        r"top (two|three|four|five|six)\b[^.]*?indistinguishable",
        flat.lower(),
    )
    assert claims, "the README should state how many rules tie with the leader"
    for word in claims:
        assert words[word] == fewest, (
            f"the README claims the top {word} are indistinguishable, but the "
            f"fewest tied with a leader in any domain is {fewest}"
        )


def test_a_rule_is_only_called_reliably_worst_if_it_separates_everywhere(
    readme, record
):
    """The claim the correction retracted.

    The weight sweep was described as separated from the leader in all three
    domains. After correcting the family it is not, and the README must not
    say so again.
    """
    rankings = record.get("rankings", {}).get("additive", {})
    if not rankings:
        return
    everywhere = set.intersection(*(
        set(v["separated_from_leader"]) for v in rankings.values()
    )) if rankings else set()
    flat = " ".join(readme.split())
    claim = "Separated from the leader at p < 0.05 in all three domains"
    if "scalarization_sweep" not in everywhere:
        assert claim not in flat, (
            "the weight sweep does not separate from the leader in every "
            f"domain (it does in {sorted(everywhere) or 'none'}), so the "
            "README cannot claim it does"
        )


def test_the_readme_states_the_family_size_correctly(readme, record):
    """It said "four pairwise tests" while six rules were in the comparison."""
    rankings = record.get("rankings", {}).get("additive", {})
    if not rankings:
        return
    n_rules = max(v["n_rules"] for v in rankings.values())
    flat = " ".join(readme.split())
    words = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
    expected = words[n_rules - 1]
    for count, word in words.items():
        phrase = f"{word} non-leaders"
        if count == n_rules - 1:
            continue
        assert phrase not in flat, (
            f"the README says {phrase!r}; with {n_rules} rules each domain "
            f"tests {expected} non-leaders against the leader"
        )
    assert f"{expected} non-leaders" in flat or f"family of {expected}" in flat, (
        f"the README should state that each domain tests {expected} "
        "non-leaders against its leader"
    )


# --------------------------------------------------------------------------
# Where the order-2 error goes
# --------------------------------------------------------------------------
#
# A single rank correlation pools three different things, and they do not cost
# the same. The decomposition splits them, which creates two new ways for the
# prose to drift: a share can be restated wrongly, and -- the one that would
# actually mislead -- a floored zero can be written up as an absence. These
# pin both to the record.

EPISTASIS_HEADER = "| domain | assay | explained | interaction | 95% CI |"


def _interval(cell: str) -> tuple[float, float]:
    """Both bounds out of a ``[lo, hi]`` markdown cell."""
    text = cell.replace(MINUS, "-").replace("**", "").replace("`", "")
    found = re.findall(r"[-+]?\d+\.\d+", text)
    assert len(found) == 2, f"expected two bounds in {cell!r}, found {found}"
    return float(found[0]), float(found[1])


def test_the_epistasis_table_matches_the_record(readme, record):
    lines = readme.splitlines()
    start = lines.index(EPISTASIS_HEADER)
    seen = set()
    for body in lines[start + 2:]:
        if not body.startswith("|"):
            break
        cells = [c.strip() for c in body.strip().strip("|").split("|")]
        domain, assay = cells[0], cells[1]
        stored = record["epistasis"][domain][assay]
        seen.add((domain, assay))

        explained = _number(cells[2])
        assert explained is not None and abs(
            explained - stored["frac_explained"]
        ) <= TOLERANCE, f"{domain}/{assay}: explained share differs"

        interaction = _number(cells[3])
        assert interaction is not None and abs(
            interaction - stored["frac_interaction"]
        ) <= TOLERANCE, f"{domain}/{assay}: interaction share differs"

        lo, hi = _interval(cells[4])
        assert abs(lo - stored["interaction_lo"]) <= TOLERANCE, (
            f"{domain}/{assay}: README lower bound {lo}, record "
            f"{stored['interaction_lo']}"
        )
        assert abs(hi - stored["interaction_hi"]) <= TOLERANCE, (
            f"{domain}/{assay}: README upper bound {hi}, record "
            f"{stored['interaction_hi']}"
        )

    expected = {(d, a) for d, assays in record["epistasis"].items() for a in assays}
    assert seen == expected, f"table and record disagree on rows: {seen ^ expected}"


def test_a_floored_zero_is_never_written_up_as_an_absence(readme, record):
    """The one misreading that would matter.

    An interaction share of 0.000 means the assay cannot resolve it, not
    that there is none. Wherever the record carries a cell at the detection
    limit, the prose has to say so in those terms and quote the limit.
    """
    floored = [
        (d, a, v) for d, assays in record["epistasis"].items()
        for a, v in assays.items() if v["below_detection_limit"]
    ]
    flat = " ".join(readme.split())
    if not floored:
        return
    assert "detection limit" in flat, (
        "the record has a cell at the assay's detection limit; the README has "
        "to frame it as a limit rather than as an absence"
    )
    for domain, assay, value in floored:
        assert f"{value['resolution_floor']:.3f}" in flat, (
            f"{domain}/{assay} sits at the detection limit; the README has to "
            f"quote that limit ({value['resolution_floor']:.3f}) rather than "
            "leave a bare 0.000"
        )
    for banned in ("no epistasis", "zero epistasis", "no interaction"):
        assert banned not in flat.lower(), (
            f"{banned!r} reads as an absence; the record only supports a bound"
        )


def test_claims_that_rest_on_an_interval_match_whether_it_excludes_zero(readme, record):
    """A cell consistent with zero must not be described as detected.

    This is the check that would have caught the first write-up of this
    analysis, which called PSD95-PDZ3 binding a detected interaction on the
    strength of a point estimate whose interval includes zero.
    """
    flat = " ".join(readme.split())
    for domain, assays in record["epistasis"].items():
        for assay, value in assays.items():
            if "excludes_zero" not in value:
                continue
            sentence = f"{domain} {assay.lower()} carries measurable interaction"
            if sentence in flat:
                assert value["excludes_zero"], (
                    f"{domain}/{assay} is called measurable, but its interval "
                    f"[{value['interaction_lo']}, {value['interaction_hi']}] includes zero"
                )


def test_the_paired_contrast_is_reported_at_its_real_strength(readme, record):
    """Established where the paired interval excludes zero, suggestive where not."""
    paired = record.get("epistasis_paired", {})
    flat = " ".join(readme.split())
    for domain, value in paired.items():
        if not value.get("testable"):
            # A domain with one assay cannot take the test, and the README
            # must not imply it did.
            assert f"{domain} cannot take this test" in flat or (
                f"{domain}" in flat
            ), f"{domain} is untestable and unmentioned"
            continue
        if value["excludes_zero"]:
            assert f"{value['diff_lo']:.3f}" in flat, (
                f"{domain}'s paired interval excludes zero; the README should "
                "quote its lower bound"
            )
        else:
            assert "suggestive" in flat.lower(), (
                f"{domain}'s paired interval includes zero, so the README has "
                "to mark that contrast as unestablished"
            )


def test_the_saturation_hedge_is_gone(readme):
    """The README used to explain a weak rho as partly an assay artefact.

    Trimming the saturated tails lowers rho at every depth on every cell, so
    that explanation is unsupported. It must not come back, and the
    replacement must not overcorrect into a mechanism this measures nothing
    about.
    """
    flat = " ".join(readme.split())
    assert "partly an artefact of the assay" not in flat, (
        "the withdrawn saturation hedge is back in the README"
    )
    assert "does not account for" in flat or "not explained by saturation" in flat, (
        "the README should state what the trimming test found"
    )
    for overreach in (
        "saturation is not present",
        "the assay does not saturate",
    ):
        assert overreach not in flat.lower(), (
            f"{overreach!r} claims more than the trimming test can show"
        )


def test_the_epistasis_analysis_declares_its_own_scope(readme):
    """Fitness space, order 2, and no energy validation at higher order."""
    flat = " ".join(readme.split())
    for required in (
        "fitness space",
        "does not validate",
    ):
        assert required in flat.lower(), (
            f"the epistasis section has to state {required!r}"
        )


# --------------------------------------------------------------------------
# The scope of the hyperparameter-robustness claim
# --------------------------------------------------------------------------
#
# This is the one claim in the README that survived the baseline result, so
# it is the one most worth overstating. It compares three rules that take a
# knob. NSGA-II takes none, and runs in the same comparison, so an unscoped
# version of the claim -- "treat the constraint as a constraint and you get
# indifference to a hyperparameter" -- is answered by "or use a rule that has
# no hyperparameter". The scope has to be stated, and these pin it to the
# code rather than to prose.


def _feasible_fraction(record, rule: str) -> list[float]:
    """Share of the returned set that clears tau, per domain, for one rule."""
    returned = record["settings"]["n_designs_returned"]
    return [
        round(entry[rule]["n_feasible"] / returned, 2)
        for entry in record["diversity"].values()
        if rule in entry
    ]


def test_the_tuning_claim_is_scoped_to_rules_that_have_a_knob(readme):
    """Any benchmarked rule the sweep does not cover forces the qualifier.

    The second assertion asks for a subsection that names the alternative,
    rather than pinning one sentence inside it. A guard that matches an exact
    phrasing passes the moment that phrasing is reworded, which is the failure
    mode this file exists to avoid -- so where a claim cannot be reduced to a
    figure, check its shape and let the wording move.
    """
    from cpd.methods import default_methods

    from experiments.tuning_cost import SWEEPS

    uncovered = sorted(set(default_methods()) - set(SWEEPS) - {"scalarization_w0.5"})
    if not uncovered:
        return
    flat = " ".join(readme.split())
    assert "Among the rules that take a knob" in flat, (
        f"{uncovered} are benchmarked but have no knob to sweep, so the "
        "hyperparameter-robustness claim cannot be stated over all the rules"
    )
    subheadings = [l for l in readme.splitlines() if l.startswith("####")]
    assert any("NSGA-II" in h for h in subheadings), (
        "the qualifier needs a subsection naming the rule that sidesteps the "
        "problem by construction; hedging the claim without saying what beats "
        "it leaves the reader to work that out"
    )


NUMBER_WORDS = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}


def _declared_once(record) -> dict[str, str]:
    """Each guarded figure, and the single string the README may state it in.

    A figure stated in two places is two surfaces that can drift apart, and
    a guard over the second one only ever proves that *that copy* still
    matches -- it says nothing about a reworded sentence beside it. So the
    README declares each of these once, in the section that owns it, and
    links to that section everywhere else. These tests fail on a second
    occurrence as well as on a wrong one, which is what keeps the number of
    surfaces from growing back.
    """
    nsga2 = _feasible_fraction(record, "nsga2")
    penalty = _feasible_fraction(record, "fixed_penalty")
    widths = [e["naive"]["window_width"] for e in record["windows"].values()]
    rhos = [v["rho_agreement"] for assays in record["additivity"].values()
            for v in assays.values()]
    flipped = _flipped(record)
    held = [d for d in MEASURED if d not in flipped]
    tracks = len(record["windows"])

    claims = {
        "which domains the window rescues": (
            f"**Flips on:** {', '.join(flipped) or 'none'}. "
            f"**Does not flip on:** {', '.join(held) or 'none'}."
        ),
        "NSGA-II feasibility range": (
            f"{100 * min(nsga2):.0f}\N{EN DASH}{100 * max(nsga2):.0f}% feasible"
        ),
        "fixed-penalty feasibility range": (
            f"{100 * min(penalty):.0f}\N{EN DASH}{100 * max(penalty):.0f}% "
            "for the fixed penalty"
        ),
        "worst unusable share": (
            f"{100 * (1 - min(nsga2)):.0f}% unusable at worst"
        ),
        "width disparity the correction removed": (
            f"{max(widths) / min(widths):.0f}\N{MULTIPLICATION SIGN} wider"
        ),
        "additivity rank-fidelity range": (
            f"\N{GREEK SMALL LETTER RHO} = {min(rhos):.2f}"
            f"\N{EN DASH}{max(rhos):.2f} at order 2"
        ),
    }
    if not any(e["widenings"] for e in record["windows"].values()):
        claims["widening under the corrected rule"] = (
            f"0\N{MULTIPLICATION SIGN} on all {NUMBER_WORDS[tracks]} tracks"
        )
    return claims


@pytest.mark.parametrize("label", sorted(_declared_once(
    json.loads(RECORD.read_text(encoding="utf-8"))
)))
def test_every_guarded_figure_is_declared_exactly_once(readme, record, label):
    """Right number, stated once. A restatement fails as loudly as a wrong one."""
    claim = _declared_once(record)[label]
    found = " ".join(readme.split()).count(claim)
    assert found == 1, (
        f"{label}: the record makes this {claim!r}, and the README states it "
        f"{found} times. It belongs exactly once, in the section that owns "
        "it, with every other mention a link to there"
    )
