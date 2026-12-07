"""The claims of the paper, as tests a reviewer can run."""

import math

import pytest

from snooker21 import load_witness, replay, scan, intervals, witness_metadata

N_BALLS = 21
N_EVENTS = 62
LAST_POT = 5.0484


def test_witness_loads():
    shot = load_witness()
    assert len(shot.balls) == N_BALLS
    assert shot.v0 == 12.0


def test_double_precision_clearance():
    r = replay()
    assert r.is_clearance
    assert r.n_pocketed == N_BALLS
    assert r.events == N_EVENTS
    assert max(t for t, *_ in r.pocketed) == pytest.approx(LAST_POT, abs=1e-3)


def test_every_ball_pocketed_once():
    r = replay()
    names = [name for _, name, _, _ in r.pocketed]
    assert sorted(names) == sorted(f"b{i}" for i in range(1, N_BALLS + 1))


def test_cue_ball_survives():
    """The cue ball must stay on the table: a clearance, not a foul."""
    r = replay()
    assert "cue" not in [name for _, name, _, _ in r.pocketed]


@pytest.mark.slow
def test_high_precision_agrees():
    from snooker21 import verify

    runs = verify()
    d, m = runs["double"], runs["mp"]
    assert m.is_clearance
    assert d.events == m.events
    assert [n for _, n, _, _ in d.pocketed] == [n for _, n, _, _ in m.pocketed]
    # The two runs integrate the same dynamics but not the same arithmetic:
    # the double run also carries a post-event separation nudge (EPS_SEP),
    # which the 80-digit run sets to zero. Over 62 events the pot times drift
    # apart by about 1e-5 s, four orders of magnitude below the gaps between
    # pots, so the order is unaffected.
    assert max(abs(a[0] - b[0]) for a, b in zip(d.pocketed, m.pocketed)) < 1e-4


def test_clearance_is_not_forced():
    """A large perturbation must break it, or the test above proves nothing."""
    shot = load_witness()
    broken = replay(shot.perturbed(dphi=5e-3))
    assert not broken.is_clearance


def test_angle_window_contains_the_recorded_one():
    meta = witness_metadata()
    lo, hi = meta["window_double"]
    mid = 0.5 * (lo + hi)
    assert replay(load_witness().perturbed(dphi=lo)).is_clearance
    assert replay(load_witness().perturbed(dphi=mid)).is_clearance
    assert replay(load_witness().perturbed(dphi=hi)).is_clearance


def test_scan_reports_an_interval():
    values = [i * 1e-4 for i in range(0, 11)]
    result = scan("dphi", values)
    runs = intervals(result, N_BALLS)
    assert runs, "no sampled angle cleared the table"
    a, b = runs[0]
    assert b - a > 5e-4
