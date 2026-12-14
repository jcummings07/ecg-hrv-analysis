"""Checks the HRV measures on made-up beat sequences whose answers are known.

Run from the project folder with:  python -m pytest
"""

import numpy as np
import pytest

from hrv import frequency_domain, normal_interval_mask, rr_intervals, time_domain


def keep_all(rr):
    """A mask that keeps every interval (for sequences with nothing to remove)."""
    return np.ones(len(rr), dtype=bool)


# ---------------------------------------------------------------------------
# From beats to intervals
# ---------------------------------------------------------------------------

def test_rr_intervals_from_sample_indices():
    times, rr = rr_intervals([0, 360, 720, 1260], fs=360)
    np.testing.assert_allclose(rr, [1.0, 1.0, 1.5])
    np.testing.assert_allclose(times, [1.0, 2.0, 3.5])  # time each interval ends


# ---------------------------------------------------------------------------
# Time-domain measures
# ---------------------------------------------------------------------------

def test_perfectly_steady_heart_has_zero_variability():
    rr = np.full(100, 0.8)  # 0.8 s every beat = 75 bpm
    td = time_domain(rr, keep_all(rr))
    assert td["mean_hr_bpm"] == pytest.approx(75)
    assert td["sdnn_ms"] == pytest.approx(0)
    assert td["rmssd_ms"] == pytest.approx(0)
    assert td["pnn50_pct"] == 0


def test_alternating_intervals():
    # 800, 900, 800, 900 ... ms: every successive difference is 100 ms,
    # so RMSSD = 100 ms and all differences exceed 50 ms.
    rr = np.tile([0.8, 0.9], 50)
    td = time_domain(rr, keep_all(rr))
    assert td["rmssd_ms"] == pytest.approx(100)
    assert td["pnn50_pct"] == 100
    assert td["mean_nn_ms"] == pytest.approx(850)


def test_pnn50_counts_only_differences_above_50ms():
    # Successive differences: +40, -40, +60, -60 ms -> half exceed 50 ms.
    rr = np.array([0.80, 0.84, 0.80, 0.86, 0.80])
    td = time_domain(rr, keep_all(rr))
    assert td["pnn50_pct"] == pytest.approx(50)


def test_successive_differences_never_bridge_a_removed_interval():
    # Steady 800 ms with one removed 1600 ms interval (a missed beat).
    # 800 -> 1600 and 1600 -> 800 must not count, and neither must the
    # 800 -> 800 jump "across" the gap.
    rr = np.array([0.8, 0.8, 1.6, 0.8, 0.8])
    keep = np.array([True, True, False, True, True])
    td = time_domain(rr, keep)
    assert td["rmssd_ms"] == pytest.approx(0)
    assert td["sdnn_ms"] == pytest.approx(0)


# ---------------------------------------------------------------------------
# Cleaning: which intervals count as normal-to-normal
# ---------------------------------------------------------------------------

def test_steady_rhythm_keeps_everything():
    rr = np.full(30, 0.8)
    assert normal_interval_mask(rr).all()


def test_pvc_short_long_pair_is_removed():
    # A PVC comes early (short interval), then the heart pauses (long one).
    rr = np.full(30, 0.8)
    rr[15], rr[16] = 0.5, 1.1
    keep = normal_interval_mask(rr)
    assert not keep[15] and not keep[16]
    assert keep[:15].all() and keep[17:].all()


def test_impossible_intervals_are_removed():
    rr = np.full(30, 0.8)
    rr[5] = 0.2   # 300 bpm: two detections on one beat
    rr[20] = 2.5  # 24 bpm: a long run of missed beats
    keep = normal_interval_mask(rr)
    assert not keep[5] and not keep[20]
    assert keep.sum() == 28


def test_gradual_heart_rate_change_is_kept():
    # Exercise: heart rate rising smoothly from 60 to 120 bpm. Each interval
    # is close to its neighbours, so nothing should be removed.
    rr = np.linspace(1.0, 0.5, 200)
    assert normal_interval_mask(rr).all()


# ---------------------------------------------------------------------------
# Frequency-domain measures
# ---------------------------------------------------------------------------

def beats_with_modulation(freq_hz, duration_s=600, mean_rr=0.8, depth=0.05):
    """Simulate beat times whose interval rises and falls at freq_hz."""
    times, rr = [], []
    t = 0.0
    while t < duration_s:
        interval = mean_rr + depth * np.sin(2 * np.pi * freq_hz * t)
        t += interval
        times.append(t)
        rr.append(interval)
    return np.array(times), np.array(rr)


def test_breathing_rate_oscillation_lands_in_hf_band():
    # 0.25 Hz = 15 breaths per minute, inside HF (0.15-0.40 Hz).
    times, rr = beats_with_modulation(0.25)
    fd = frequency_domain(times, rr, keep_all(rr))
    assert fd["hf_ms2"] > 10 * fd["lf_ms2"]
    assert fd["freqs"][np.argmax(fd["psd"])] == pytest.approx(0.25, abs=0.01)


def test_slow_oscillation_lands_in_lf_band():
    # 0.1 Hz = a 10 s cycle, inside LF (0.04-0.15 Hz).
    times, rr = beats_with_modulation(0.1)
    fd = frequency_domain(times, rr, keep_all(rr))
    assert fd["lf_ms2"] > 10 * fd["hf_ms2"]
    assert fd["freqs"][np.argmax(fd["psd"])] == pytest.approx(0.1, abs=0.01)


def test_total_power_matches_variance():
    # A sine of amplitude 50 ms has variance 50^2 / 2 = 1250 ms^2; the area
    # under the spectrum should add up to about the same.
    times, rr = beats_with_modulation(0.25, depth=0.05)
    fd = frequency_domain(times, rr, keep_all(rr))
    total = np.trapezoid(fd["psd"], fd["freqs"])
    assert total == pytest.approx(1250, rel=0.15)
