"""Unit tests for the disproportionality maths and the signal rule.

These exist because every number in the README depends on them. A silent
arithmetic error here would make the whole result wrong but still plausible.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pytest
from ror import cells, ror, ci, is_signal, MIN_CASES


def test_cells_reconstruct_marginals():
    a, b, c, d = cells(a=10, n_drug=100, n_event=200, n_total=10_000)
    assert a + b == 100           # all reports naming the drug
    assert a + c == 200           # all reports naming the event
    assert a + b + c + d == 10_000


def test_ror_hand_computed():
    # a=10 b=90 c=190 d=9710 -> (10*9710)/(90*190)
    assert ror(10, 90, 190, 9710) == pytest.approx(97100 / 17100)


def test_ror_is_one_when_odds_match():
    # a/b == c/d  =>  ROR == 1 exactly
    assert ror(10, 90, 100, 900) == pytest.approx(1.0)


def test_ci_brackets_the_point_estimate():
    lo, hi = ci(10, 90, 190, 9710)
    assert lo < ror(10, 90, 190, 9710) < hi


def test_ci_narrows_as_counts_grow():
    lo1, hi1 = ci(10, 90, 190, 9710)
    lo2, hi2 = ci(1000, 9000, 19000, 971000)   # same odds, 100x the data
    assert (hi2 / lo2) < (hi1 / lo1)


def test_no_signal_when_odds_match():
    assert not is_signal(10, 90, 100, 900)


def test_signal_when_strongly_disproportionate():
    assert is_signal(200, 800, 100, 99_000)


def test_case_floor_blocks_small_counts():
    # Engineered so the CI lower bound clears 1 but a is below the floor.
    a, b, c, d = 2, 10, 2, 10_000
    assert ci(a, b, c, d)[0] > 1
    assert not is_signal(a, b, c, d)
    assert is_signal(a, b, c, d, min_cases=1)


def test_min_cases_is_three():
    assert MIN_CASES == 3
