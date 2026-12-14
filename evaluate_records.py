"""Run the beat detector on several MIT-BIH records and score it against expert labels.

For each record: filter (0.5-40 Hz), detect R-peaks, and match the detections
to the cardiologists' beat annotations (150 ms tolerance). Saves a table of
sensitivity and positive predictivity per record, plus the overall totals, as
both CSV (for analysis) and Markdown (readable on GitHub).

Run download_data.py first.
"""

import csv
from pathlib import Path

from download_data import RECORDS
from ecg_processing import (bandpass_filter, detect_r_peaks, evaluate_detections,
                            safe_ratio)
from mitdb import load_record

ROOT = Path(__file__).parent
RESULTS_DIR = ROOT / "results"
CSV_PATH = RESULTS_DIR / "detector_performance.csv"
MARKDOWN_PATH = RESULTS_DIR / "detector_performance.md"

LEAD = "MLII"
LOW_CUTOFF_HZ = 0.5
HIGH_CUTOFF_HZ = 40.0

COLUMNS = ["record", "reference_beats", "detected_beats", "true_positives",
           "false_negatives", "false_positives", "sensitivity_pct", "ppv_pct"]


def score_record(record_name):
    """Detect beats in one record and return its row of the results table."""
    raw, fs, reference_beats = load_record(record_name, LEAD)
    clean = bandpass_filter(raw, fs, LOW_CUTOFF_HZ, HIGH_CUTOFF_HZ)
    r_peaks = detect_r_peaks(clean, fs)["r_peaks"]
    scores = evaluate_detections(r_peaks, reference_beats, fs)
    return make_row(record_name, scores["true_positives"],
                    scores["false_negatives"], scores["false_positives"])


def make_row(name, tp, fn, fp):
    return {
        "record": name,
        "reference_beats": tp + fn,
        "detected_beats": tp + fp,
        "true_positives": tp,
        "false_negatives": fn,
        "false_positives": fp,
        "sensitivity_pct": round(100 * safe_ratio(tp, tp + fn), 2),
        "ppv_pct": round(100 * safe_ratio(tp, tp + fp), 2),
    }


def totals_row(rows):
    """Overall scores: add up beats across all records, then compute the
    percentages (so a record with more beats counts for more)."""
    tp = sum(r["true_positives"] for r in rows)
    fn = sum(r["false_negatives"] for r in rows)
    fp = sum(r["false_positives"] for r in rows)
    return make_row("TOTAL", tp, fn, fp)


def save_csv(rows):
    with open(CSV_PATH, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)


def save_markdown(rows):
    header = ["Record", "Reference beats", "Detected", "Missed (FN)",
              "False alarms (FP)", "Sensitivity (%)", "PPV (%)"]
    lines = [
        "# Beat detector performance on the MIT-BIH Arrhythmia Database",
        "",
        f"Lead {LEAD}, filtered {LOW_CUTOFF_HZ:g}-{HIGH_CUTOFF_HZ:g} Hz. "
        "A detection within 150 ms of an annotated beat counts as a match.",
        "",
        "| " + " | ".join(header) + " |",
        "|" + "|".join(["---"] + ["---:"] * (len(header) - 1)) + "|",
    ]
    for r in rows:
        cells = [r["record"], r["reference_beats"], r["detected_beats"],
                 r["false_negatives"], r["false_positives"],
                 f"{r['sensitivity_pct']:.2f}", f"{r['ppv_pct']:.2f}"]
        if r["record"] == "TOTAL":
            cells = [f"**{c}**" for c in cells]
        lines.append("| " + " | ".join(str(c) for c in cells) + " |")
    MARKDOWN_PATH.write_text("\n".join(lines) + "\n")


def main():
    rows = []
    for record_name in RECORDS:
        row = score_record(record_name)
        rows.append(row)
        print(f"Record {record_name}: sensitivity {row['sensitivity_pct']:6.2f}%  "
              f"PPV {row['ppv_pct']:6.2f}%  "
              f"(missed {row['false_negatives']}, false alarms {row['false_positives']})")

    rows.append(totals_row(rows))
    total = rows[-1]
    print(f"TOTAL:      sensitivity {total['sensitivity_pct']:6.2f}%  "
          f"PPV {total['ppv_pct']:6.2f}%  "
          f"({total['reference_beats']} beats)")

    RESULTS_DIR.mkdir(exist_ok=True)
    save_csv(rows)
    save_markdown(rows)
    print(f"Saved {CSV_PATH} and {MARKDOWN_PATH}")


if __name__ == "__main__":
    main()
