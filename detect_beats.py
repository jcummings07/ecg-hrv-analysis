"""Filter MIT-BIH record 100, detect every heartbeat, and check against expert labels.

Steps:
    1. Load the full 30-minute record (lead MLII) and its beat annotations.
    2. Band-pass filter 0.5-40 Hz to remove baseline wander and noise.
    3. Detect R-peaks with the Pan-Tompkins approach (see ecg_processing.py).
    4. Score the detections against the cardiologists' annotations.
    5. Save a two-panel figure: raw vs filtered ECG with detected beats, first 10 s.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw straight to a file, no window needed
import matplotlib.pyplot as plt
import numpy as np
import wfdb

from ecg_processing import bandpass_filter, detect_r_peaks, evaluate_detections

ROOT = Path(__file__).parent
RECORD_PATH = ROOT / "data" / "mitdb" / "100"
OUTPUT_PATH = ROOT / "figures" / "r_peak_detection_record100_first10s.png"

LEAD = "MLII"          # upright R waves, the standard lead for beat detection
LOW_CUTOFF_HZ = 0.5    # below this: baseline wander from breathing and movement
HIGH_CUTOFF_HZ = 40.0  # above this: muscle noise and 60 Hz power-line interference
PLOT_SECONDS = 10

# Annotation symbols that mark a heartbeat. Others (like "+", a rhythm
# change) are notes on the recording, not beats.
BEAT_SYMBOLS = set("NLRBAaJSVrFejnE/fQ?")

LINE_COLOR = "#1f4e79"
BEAT_COLOR = "#d1495b"
TEXT_COLOR = "#333333"
GRID_COLOR = "#e5e5e5"


def load_record():
    """Return the chosen lead (mV), sampling rate, and annotated beat locations."""
    record = wfdb.read_record(RECORD_PATH, layout="uniform", channel_names=[LEAD])
    ecg = record.signals.values[:, 0]
    fs = int(record.metadata.fs)

    annotations = wfdb.read_annotations(RECORD_PATH, annotator="atr")
    is_beat = np.array([symbol in BEAT_SYMBOLS for symbol in annotations.symbol])
    reference_beats = np.asarray(annotations.sample)[is_beat]
    return ecg, fs, reference_beats


def style_axis(ax):
    ax.grid(True, color=GRID_COLOR, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors=TEXT_COLOR)


def plot_detection(raw, clean, r_peaks, fs):
    n = PLOT_SECONDS * fs
    time_s = np.arange(n) / fs
    peaks = r_peaks[r_peaks < n]

    fig, (ax_raw, ax_clean) = plt.subplots(2, 1, figsize=(12, 5.6), sharex=True)

    ax_raw.plot(time_s, raw[:n], color=LINE_COLOR, linewidth=1.0)
    ax_raw.set_title("Raw", loc="left", color=TEXT_COLOR, fontsize=10)

    ax_clean.plot(time_s, clean[:n], color=LINE_COLOR, linewidth=1.0,
                  label=f"Filtered ({LOW_CUTOFF_HZ:g}-{HIGH_CUTOFF_HZ:g} Hz)")
    ax_clean.plot(peaks / fs, clean[peaks], linestyle="none", marker="o",
                  markersize=7, markerfacecolor=BEAT_COLOR,
                  markeredgecolor="white", markeredgewidth=1.2,
                  label=f"Detected R-peak ({len(peaks)})")
    ax_clean.set_title("Filtered, with detected beats", loc="left",
                       color=TEXT_COLOR, fontsize=10)
    # Legend sits above the plot area (beside the title) so it never covers a beat.
    ax_clean.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2,
                    frameon=False, labelcolor=TEXT_COLOR, borderaxespad=0.2)

    for ax in (ax_raw, ax_clean):
        style_axis(ax)
        ax.set_ylabel(f"{LEAD} (mV)", color=TEXT_COLOR)
    ax_clean.set_xlabel("Time (s)", color=TEXT_COLOR)
    ax_clean.set_xlim(0, PLOT_SECONDS)

    fig.suptitle(f"MIT-BIH record 100: R-peak detection, first {PLOT_SECONDS} s",
                 color=TEXT_COLOR, x=0.01, ha="left")
    fig.tight_layout()

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_PATH, dpi=150)
    print(f"Saved {OUTPUT_PATH}")


def main():
    raw, fs, reference_beats = load_record()
    print(f"Loaded {len(raw) / fs / 60:.1f} min of lead {LEAD} at {fs} Hz, "
          f"{len(reference_beats)} annotated beats")

    clean = bandpass_filter(raw, fs, LOW_CUTOFF_HZ, HIGH_CUTOFF_HZ)
    r_peaks = detect_r_peaks(clean, fs)["r_peaks"]

    scores = evaluate_detections(r_peaks, reference_beats, fs)
    print(f"Detected {len(r_peaks)} beats")
    print(f"  matched (TP): {scores['true_positives']}   "
          f"missed (FN): {scores['false_negatives']}   "
          f"false alarms (FP): {scores['false_positives']}")
    print(f"  sensitivity: {scores['sensitivity']:.2%}   PPV: {scores['ppv']:.2%}")

    plot_detection(raw, clean, r_peaks, fs)


if __name__ == "__main__":
    main()
