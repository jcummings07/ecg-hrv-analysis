"""Plot the first 10 seconds of raw ECG from MIT-BIH record 100 and save it as a PNG."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw straight to a file, no window needed
import matplotlib.pyplot as plt
import numpy as np
import wfdb

ROOT = Path(__file__).parent
RECORD_PATH = ROOT / "data" / "mitdb" / "100"
OUTPUT_PATH = ROOT / "figures" / "raw_ecg_record100_first10s.png"
SECONDS = 10

LINE_COLOR = "#1f4e79"
TEXT_COLOR = "#333333"
GRID_COLOR = "#e5e5e5"


def main():
    # Read the header first to learn the sampling rate (fs), then load just 10 s of samples.
    header = wfdb.rdheader(str(RECORD_PATH))
    n_samples = int(SECONDS * header.fs)
    # layout="uniform" gives one value per lead per time step: a simple 2-D array.
    record = wfdb.read_record(RECORD_PATH, layout="uniform", stop=n_samples)

    signal = record.signals.values  # shape (n_samples, n_leads), in physical units (mV)
    fs = record.metadata.fs
    lead_names = [ch.logical.name for ch in record.metadata.channels]
    units = [ch.logical.units for ch in record.metadata.channels]
    time_s = np.arange(signal.shape[0]) / fs

    print(f"Sampling rate: {fs} Hz | leads: {lead_names} | units: {units}")
    print(f"Loaded {signal.shape[0]} samples ({signal.shape[0] / fs:.1f} s)")

    n_leads = signal.shape[1]
    fig, axes = plt.subplots(n_leads, 1, figsize=(12, 2.6 * n_leads), sharex=True)
    axes = np.atleast_1d(axes)

    for i, ax in enumerate(axes):
        ax.plot(time_s, signal[:, i], color=LINE_COLOR, linewidth=1.0)
        ax.set_ylabel(f"{lead_names[i]} ({units[i]})", color=TEXT_COLOR)
        ax.grid(True, color=GRID_COLOR, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#999999")
        ax.tick_params(colors=TEXT_COLOR)

    axes[-1].set_xlabel("Time (s)", color=TEXT_COLOR)
    axes[-1].set_xlim(0, SECONDS)
    fig.suptitle(
        f"MIT-BIH record 100: raw ECG, first {SECONDS} s ({fs} Hz)",
        color=TEXT_COLOR,
        x=0.01,
        ha="left",
    )
    fig.tight_layout()

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_PATH, dpi=150)
    print(f"Saved {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
