"""Heart rate and heart rate variability (HRV) from R-peak times.

Measures follow the standard definitions in:
Task Force of the European Society of Cardiology and the North American
Society of Pacing and Electrophysiology. "Heart rate variability: standards
of measurement, physiological interpretation and clinical use."
Circulation. 1996;93(5):1043-1065.

Vocabulary:
    RR interval  time between two consecutive detected beats
    NN interval  an RR interval between two *normal* beats. HRV is meant to
                 measure how the body's nervous system varies the heart's
                 natural pacemaker, so intervals involving extra beats
                 (e.g. PVCs) or detection errors are removed first.
"""

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import welch

# Physiologically plausible beat-to-beat interval range: 30-200 bpm.
MIN_RR_S = 0.3
MAX_RR_S = 2.0

# Frequency bands for short-term HRV (Task Force 1996), in Hz.
LF_BAND = (0.04, 0.15)  # low frequency: mixed sympathetic/parasympathetic, blood-pressure control
HF_BAND = (0.15, 0.40)  # high frequency: parasympathetic (vagal), tied to breathing


def rr_intervals(r_peaks, fs):
    """Return (time of each interval's end in s, RR interval length in s)."""
    beat_times = np.asarray(r_peaks) / fs
    return beat_times[1:], np.diff(beat_times)


def normal_interval_mask(rr, max_deviation=0.20, window=11):
    """Mark which RR intervals look like normal-to-normal (NN) intervals.

    Without labels for each beat, we judge intervals by their length:
      1. Physiological range: outside 0.3-2.0 s is a detection error.
      2. Local consistency: an interval more than 20% away from the median
         of the 11 intervals around it is suspicious. A PVC, for example,
         creates a short interval followed by a long one; a missed beat
         creates one twice as long; a false alarm splits one in two.
    Returns a boolean array: True = keep as an NN interval.
    """
    rr = np.asarray(rr, dtype=float)
    in_range = (rr >= MIN_RR_S) & (rr <= MAX_RR_S)

    half = window // 2
    keep = np.zeros(len(rr), dtype=bool)
    for i in range(len(rr)):
        neighbours = rr[max(i - half, 0): i + half + 1]
        neighbours = neighbours[(neighbours >= MIN_RR_S) & (neighbours <= MAX_RR_S)]
        if in_range[i] and len(neighbours):
            local_median = np.median(neighbours)
            keep[i] = abs(rr[i] - local_median) <= max_deviation * local_median
    return keep


def time_domain(rr, keep):
    """Time-domain HRV measures from RR intervals (s) and the NN mask.

    mean_hr_bpm  average heart rate, from all plausible intervals (what a
                 wearable shows as "heart rate")
    mean_nn_ms   average NN interval
    sdnn_ms      standard deviation of NN intervals: overall variability
    rmssd_ms     root mean square of successive NN differences: beat-to-beat
                 variability, mostly parasympathetic (vagal) activity
    pnn50_pct    % of successive NN differences larger than 50 ms
    """
    rr = np.asarray(rr, dtype=float)
    keep = np.asarray(keep, dtype=bool)
    plausible = rr[(rr >= MIN_RR_S) & (rr <= MAX_RR_S)]
    nn_ms = rr[keep] * 1000

    # Successive differences only between intervals that were next to each
    # other AND both kept; never across a removed interval.
    both_kept = keep[1:] & keep[:-1]
    successive_diffs_ms = np.diff(rr * 1000)[both_kept]

    return {
        "mean_hr_bpm": 60 / plausible.mean() if len(plausible) else np.nan,
        "mean_nn_ms": nn_ms.mean() if len(nn_ms) else np.nan,
        "sdnn_ms": nn_ms.std(ddof=1) if len(nn_ms) > 1 else np.nan,
        "rmssd_ms": np.sqrt(np.mean(successive_diffs_ms ** 2)) if len(successive_diffs_ms) else np.nan,
        "pnn50_pct": 100 * np.mean(np.abs(successive_diffs_ms) > 50) if len(successive_diffs_ms) else np.nan,
        "nn_kept_pct": 100 * keep.mean() if len(keep) else np.nan,
    }


def frequency_domain(times, rr, keep, resample_hz=4.0):
    """Frequency-domain HRV: how much of the variability is slow vs fast.

    1. NN intervals are spaced unevenly in time (one per beat), but spectral
       analysis needs evenly spaced samples. Fit a smooth curve (cubic
       spline) through them and sample it 4 times per second.
    2. Estimate the power spectrum with Welch's method: split into
       overlapping segments, compute each spectrum, average them (less noisy
       than one big spectrum).
    3. Add up the power in each band.

    Returns LF and HF power (ms^2), LF/HF ratio, and the spectrum for plotting.
    """
    t = np.asarray(times)[keep]
    nn_ms = np.asarray(rr)[keep] * 1000
    if len(nn_ms) < 4:
        return {"lf_ms2": np.nan, "hf_ms2": np.nan, "lf_hf": np.nan,
                "freqs": np.array([]), "psd": np.array([])}

    even_t = np.arange(t[0], t[-1], 1 / resample_hz)
    even_nn = CubicSpline(t, nn_ms)(even_t)

    # 256 s segments: long enough to resolve the 0.04 Hz edge of the LF band
    # (a 25 s cycle) several times over.
    nperseg = min(len(even_nn), int(256 * resample_hz))
    freqs, psd = welch(even_nn, fs=resample_hz, nperseg=nperseg, detrend="linear")

    lf = band_power(freqs, psd, LF_BAND)
    hf = band_power(freqs, psd, HF_BAND)
    return {"lf_ms2": lf, "hf_ms2": hf, "lf_hf": lf / hf if hf > 0 else np.nan,
            "freqs": freqs, "psd": psd}


def band_power(freqs, psd, band):
    """Area under the spectrum between band[0] and band[1] Hz."""
    in_band = (freqs >= band[0]) & (freqs < band[1])
    return np.trapezoid(psd[in_band], freqs[in_band])
