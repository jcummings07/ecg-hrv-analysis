"""Compute heart rate and HRV for each record, and check them against the experts.

For each record, HRV is computed twice:
    detected   from our own detected beats, cleaned by interval length only
               (all a wearable has: it doesn't know which beats are normal)
    reference  from the cardiologists' annotations, using only intervals
               between two beats labelled normal ("N")
If the two agree, our detector and cleaning are good enough for HRV.

Saves results/hrv_comparison.csv and .md, and a figure for record 100.
Run download_data.py first.
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw straight to a file, no window needed
import matplotlib.pyplot as plt
import numpy as np

from download_data import RECORDS
from ecg_processing import bandpass_filter, detect_r_peaks
from hrv import (HF_BAND, LF_BAND, frequency_domain, normal_interval_mask,
                 rr_intervals, time_domain)
from mitdb import load_beat_labels, load_record

ROOT = Path(__file__).parent
RESULTS_DIR = ROOT / "results"
CSV_PATH = RESULTS_DIR / "hrv_comparison.csv"
MARKDOWN_PATH = RESULTS_DIR / "hrv_comparison.md"
FIGURE_PATH = ROOT / "figures" / "hrv_record100.png"
FIGURE_RECORD = "100"

LEAD = "MLII"
LOW_CUTOFF_HZ = 0.5
HIGH_CUTOFF_HZ = 40.0

MEASURES = ["mean_hr_bpm", "sdnn_ms", "rmssd_ms", "pnn50_pct", "lf_ms2", "hf_ms2",
            "lf_hf", "nn_kept_pct"]

LINE_COLOR = "#1f4e79"
EXCLUDED_COLOR = "#d1495b"
LF_COLOR = "#e8eef5"
HF_COLOR = "#f9e5e8"
TEXT_COLOR = "#333333"
GRID_COLOR = "#e5e5e5"


def hrv_from_detected_beats(raw, fs):
    clean = bandpass_filter(raw, fs, LOW_CUTOFF_HZ, HIGH_CUTOFF_HZ)
    r_peaks = detect_r_peaks(clean, fs)["r_peaks"]
    times, rr = rr_intervals(r_peaks, fs)
    keep = normal_interval_mask(rr)
    return times, rr, keep


def hrv_from_expert_labels(record_name, fs):
    beats, labels = load_beat_labels(record_name)
    times, rr = rr_intervals(beats, fs)
    keep = (labels[:-1] == "N") & (labels[1:] == "N")  # both ends normal
    return times, rr, keep


def all_measures(times, rr, keep):
    return {**time_domain(rr, keep), **frequency_domain(times, rr, keep)}


def compare_record(record_name):
    raw, fs, _ = load_record(record_name, LEAD)
    detected = all_measures(*hrv_from_detected_beats(raw, fs))
    reference = all_measures(*hrv_from_expert_labels(record_name, fs))

    row = {"record": record_name}
    for m in MEASURES:
        row[f"{m}_detected"] = round(float(detected[m]), 2)
        row[f"{m}_reference"] = round(float(reference[m]), 2)
    return row


# ---------------------------------------------------------------------------
# Saving the table
# ---------------------------------------------------------------------------

def save_csv(rows):
    with open(CSV_PATH, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_markdown(rows):
    shown = [("mean_hr_bpm", "Heart rate (bpm)", 1), ("sdnn_ms", "SDNN (ms)", 1),
             ("rmssd_ms", "RMSSD (ms)", 1), ("pnn50_pct", "pNN50 (%)", 1),
             ("lf_hf", "LF/HF", 2), ("nn_kept_pct", "Intervals kept (%)", 1)]
    lines = [
        "# HRV from detected beats vs. expert labels",
        "",
        "Each cell is **detected / reference**. *Detected*: our detector, with "
        "intervals cleaned by length only (outside 0.3-2.0 s, or >20% from the "
        "local median, removed). *Reference*: the cardiologists' annotations, "
        "using only intervals between two beats labelled normal.",
        "",
        "HRV describes how the nervous system varies a heart in normal (sinus) "
        "rhythm. Record 203 contains atrial flutter and fibrillation, where the "
        "beat-to-beat variation is chaotic rather than nervous-system driven, so "
        "its HRV values are not physiologically meaningful.",
        "",
        "| Record | " + " | ".join(name for _, name, _ in shown) + " |",
        "|---|" + "---:|" * len(shown),
    ]
    for r in rows:
        cells = [f"{r[f'{m}_detected']:.{d}f} / {r[f'{m}_reference']:.{d}f}"
                 for m, _, d in shown]
        lines.append(f"| {r['record']} | " + " | ".join(cells) + " |")
    MARKDOWN_PATH.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# Figure: tachogram and power spectrum
# ---------------------------------------------------------------------------

def style_axis(ax):
    ax.grid(True, color=GRID_COLOR, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors=TEXT_COLOR)


def plot_hrv(record_name):
    raw, fs, _ = load_record(record_name, LEAD)
    times, rr, keep = hrv_from_detected_beats(raw, fs)
    td = time_domain(rr, keep)
    fd = frequency_domain(times, rr, keep)

    fig, (ax_tach, ax_psd) = plt.subplots(
        2, 1, figsize=(12, 7.2), gridspec_kw={"height_ratios": [1.2, 1]})

    # Tachogram: every RR interval over time. Gaps in the line = removed intervals.
    nn_line = np.where(keep, rr * 1000, np.nan)
    ax_tach.plot(times / 60, nn_line, color=LINE_COLOR, linewidth=0.8,
                 label=f"NN intervals ({keep.sum()})")
    ax_tach.plot(times[~keep] / 60, rr[~keep] * 1000, linestyle="none", marker="o",
                 markersize=6, markerfacecolor=EXCLUDED_COLOR,
                 markeredgecolor="white", markeredgewidth=1,
                 label=f"Removed ({(~keep).sum()})")
    ax_tach.set_title(
        f"RR intervals over time    mean HR {td['mean_hr_bpm']:.1f} bpm  ·  "
        f"SDNN {td['sdnn_ms']:.1f} ms  ·  RMSSD {td['rmssd_ms']:.1f} ms",
        loc="left", color=TEXT_COLOR, fontsize=10)
    ax_tach.set_xlabel("Time (min)", color=TEXT_COLOR)
    ax_tach.set_ylabel("RR interval (ms)", color=TEXT_COLOR)
    ax_tach.set_xlim(0, times[-1] / 60)
    ax_tach.legend(loc="lower right", bbox_to_anchor=(1, 1), ncol=2,
                   frameon=False, labelcolor=TEXT_COLOR, borderaxespad=0.2)

    # Power spectrum with the LF and HF bands shaded.
    freqs, psd = fd["freqs"], fd["psd"]
    shown = freqs <= 0.5
    ax_psd.axvspan(*LF_BAND, color=LF_COLOR, zorder=0)
    ax_psd.axvspan(*HF_BAND, color=HF_COLOR, zorder=0)
    ax_psd.plot(freqs[shown], psd[shown], color=LINE_COLOR, linewidth=1.5)
    top = psd[shown].max()
    ax_psd.text(np.mean(LF_BAND), top, f"LF\n{fd['lf_ms2']:.0f} ms²",
                ha="center", va="top", color=TEXT_COLOR, fontsize=9)
    ax_psd.text(np.mean(HF_BAND), top, f"HF\n{fd['hf_ms2']:.0f} ms²",
                ha="center", va="top", color=TEXT_COLOR, fontsize=9)
    ax_psd.set_title(f"Power spectrum of NN intervals    LF/HF {fd['lf_hf']:.2f}",
                     loc="left", color=TEXT_COLOR, fontsize=10)
    ax_psd.set_xlabel("Frequency (Hz)", color=TEXT_COLOR)
    ax_psd.set_ylabel("Power (ms²/Hz)", color=TEXT_COLOR)
    ax_psd.set_xlim(0, 0.5)
    ax_psd.set_ylim(0, top * 1.15)

    for ax in (ax_tach, ax_psd):
        style_axis(ax)
    fig.suptitle(f"MIT-BIH record {record_name}: heart rate variability "
                 f"(from detected beats)", color=TEXT_COLOR, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(FIGURE_PATH, dpi=150)
    print(f"Saved {FIGURE_PATH}")


def main():
    rows = []
    for record_name in RECORDS:
        row = compare_record(record_name)
        rows.append(row)
        print(f"Record {record_name}: HR {row['mean_hr_bpm_detected']:6.1f} / "
              f"{row['mean_hr_bpm_reference']:6.1f} bpm   "
              f"SDNN {row['sdnn_ms_detected']:6.1f} / {row['sdnn_ms_reference']:6.1f} ms   "
              f"RMSSD {row['rmssd_ms_detected']:6.1f} / {row['rmssd_ms_reference']:6.1f} ms   "
              f"kept {row['nn_kept_pct_detected']:5.1f} / {row['nn_kept_pct_reference']:5.1f} %")

    RESULTS_DIR.mkdir(exist_ok=True)
    save_csv(rows)
    save_markdown(rows)
    print(f"Saved {CSV_PATH} and {MARKDOWN_PATH}")

    FIGURE_PATH.parent.mkdir(exist_ok=True)
    plot_hrv(FIGURE_RECORD)


if __name__ == "__main__":
    main()
