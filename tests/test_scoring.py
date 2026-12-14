"""Checks that beat-detection scoring counts hits, misses and false alarms correctly.

Run from the project folder with:  python -m pytest

Most tests use small made-up beat lists, so they run without any downloaded
data. The last test checks the real detector on MIT-BIH record 100 and is
skipped if that record hasn't been downloaded (python download_data.py).
"""

import numpy as np
import pytest

from ecg_processing import bandpass_filter, detect_r_peaks, evaluate_detections
from evaluate_records import make_row, totals_row
from mitdb import DATA_DIR, load_record

FS = 360  # samples per second, as in MIT-BIH
# Ten reference beats, one per second.
REFERENCE = np.arange(1, 11) * FS
# The 150 ms matching tolerance at 360 Hz is exactly 54 samples.
TOLERANCE_SAMPLES = 54


def ms_to_samples(ms):
    return int(ms / 1000 * FS)


# ---------------------------------------------------------------------------
# evaluate_detections: counting true positives, misses and false alarms
# ---------------------------------------------------------------------------

def test_perfect_detection_scores_100_percent():
    scores = evaluate_detections(REFERENCE, REFERENCE, FS)
    assert scores["true_positives"] == 10
    assert scores["false_negatives"] == 0
    assert scores["false_positives"] == 0
    assert scores["sensitivity"] == 1.0
    assert scores["ppv"] == 1.0


def test_dropped_beats_count_as_misses():
    detected = np.delete(REFERENCE, [2, 7])  # remove 2 of the 10 beats
    scores = evaluate_detections(detected, REFERENCE, FS)
    assert scores["true_positives"] == 8
    assert scores["false_negatives"] == 2
    assert scores["false_positives"] == 0
    assert scores["sensitivity"] == pytest.approx(8 / 10)
    assert scores["ppv"] == 1.0


def test_extra_detections_count_as_false_alarms():
    fakes = REFERENCE[:3] + ms_to_samples(400)  # 3 detections between real beats
    detected = np.sort(np.concatenate([REFERENCE, fakes]))
    scores = evaluate_detections(detected, REFERENCE, FS)
    assert scores["true_positives"] == 10
    assert scores["false_negatives"] == 0
    assert scores["false_positives"] == 3
    assert scores["ppv"] == pytest.approx(10 / 13)


def test_detection_exactly_at_tolerance_matches():
    # 54 samples = exactly 150 ms late: still counts as a match.
    detected = REFERENCE + TOLERANCE_SAMPLES
    scores = evaluate_detections(detected, REFERENCE, FS)
    assert scores["true_positives"] == 10


def test_detection_just_outside_tolerance_is_a_miss_and_a_false_alarm():
    # 55 samples = 152.8 ms late: too far to match, so each real beat is
    # missed AND each detection is a false alarm.
    detected = REFERENCE + TOLERANCE_SAMPLES + 1
    scores = evaluate_detections(detected, REFERENCE, FS)
    assert scores["true_positives"] == 0
    assert scores["false_negatives"] == 10
    assert scores["false_positives"] == 10


def test_tolerance_works_in_both_directions():
    early = evaluate_detections(REFERENCE - ms_to_samples(100), REFERENCE, FS)
    late = evaluate_detections(REFERENCE + ms_to_samples(100), REFERENCE, FS)
    assert early["true_positives"] == late["true_positives"] == 10


def test_each_reference_beat_can_only_be_matched_once():
    # Two detections 20 ms apart around the same beat: one is a hit,
    # the other must be a false alarm, not a second hit.
    detected = np.sort(np.concatenate([REFERENCE, REFERENCE[:1] + ms_to_samples(20)]))
    scores = evaluate_detections(detected, REFERENCE, FS)
    assert scores["true_positives"] == 10
    assert scores["false_positives"] == 1


def test_no_detections_at_all():
    # E.g. an electrode fell off. Must not crash. Sensitivity is 0 (every
    # beat missed); PPV is undefined (no detections to judge), so NaN.
    scores = evaluate_detections(np.array([], dtype=int), REFERENCE, FS)
    assert scores["true_positives"] == 0
    assert scores["false_negatives"] == 10
    assert scores["sensitivity"] == 0.0
    assert np.isnan(scores["ppv"])


# ---------------------------------------------------------------------------
# Results table: per-record rows and the overall totals
# ---------------------------------------------------------------------------

def test_row_percentages():
    row = make_row("x", tp=95, fn=5, fp=1)
    assert row["reference_beats"] == 100
    assert row["detected_beats"] == 96
    assert row["sensitivity_pct"] == 95.0
    assert row["ppv_pct"] == pytest.approx(98.96, abs=0.01)


def test_totals_pool_beats_rather_than_averaging_percentages():
    # A big perfect record and a tiny bad one. Pooling the beats gives
    # 1050/1100 = 95.45%; averaging the two percentages would give 75%.
    rows = [make_row("big", tp=1000, fn=0, fp=0),
            make_row("small", tp=50, fn=50, fp=0)]
    total = totals_row(rows)
    assert total["true_positives"] == 1050
    assert total["false_negatives"] == 50
    assert total["sensitivity_pct"] == pytest.approx(95.45, abs=0.01)


# ---------------------------------------------------------------------------
# Real data: the detector on record 100
# ---------------------------------------------------------------------------

@pytest.mark.skipif(not (DATA_DIR / "100.hea").exists(),
                    reason="record 100 not downloaded; run download_data.py")
def test_record_100_all_beats_found_and_accurately_timed():
    raw, fs, reference = load_record("100")
    clean = bandpass_filter(raw, fs, 0.5, 40)
    detected = detect_r_peaks(clean, fs)["r_peaks"]

    scores = evaluate_detections(detected, reference, fs)
    assert scores["false_negatives"] == 0
    assert scores["false_positives"] == 0

    # Timing: every detection within 10 ms of its expert label. This guards
    # the stage-6 fix: taking only the highest point put the record's one
    # downward-pointing PVC 75 ms late.
    nearest = np.array([detected[np.argmin(np.abs(detected - r))] for r in reference])
    offsets_ms = np.abs(nearest - reference) / fs * 1000
    assert offsets_ms.max() <= 10
