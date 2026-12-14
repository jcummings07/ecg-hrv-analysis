"""ECG filtering and R-peak detection, following the Pan-Tompkins (1985) approach.

Pan J, Tompkins WJ. "A Real-Time QRS Detection Algorithm."
IEEE Trans Biomed Eng. 1985;32(3):230-236.

Overview of the detector:
    raw ECG
      -> 1. band-pass 5-15 Hz      keep the QRS complex, suppress P/T waves and noise
      -> 2. derivative             emphasise the steep slopes of the QRS
      -> 3. squaring               make everything positive, boost big slopes
      -> 4. moving-window integral one smooth "energy bump" per heartbeat
      -> 5. adaptive thresholds    decide which bumps are beats and which are noise
      -> 6. locate the R-peak      find the exact tip of the R wave in the cleaned ECG
"""

import numpy as np
from scipy.signal import butter, find_peaks, sosfiltfilt


def bandpass_filter(signal, fs, low_hz, high_hz, order=2):
    """Zero-phase Butterworth band-pass filter.

    Butterworth: flat passband, so the frequencies we keep are not distorted.
    sosfiltfilt runs the filter forwards and then backwards. This cancels the
    filter's time delay, so R-peaks stay at their true times (essential for
    HRV, where timing errors of a few milliseconds matter). Running it twice
    also doubles the effective order (order=2 -> 4th order).
    The catch: it needs the whole signal in advance, so it only works offline.
    """
    sos = butter(order, [low_hz, high_hz], btype="bandpass", fs=fs, output="sos")
    return sosfiltfilt(sos, signal)


# ----------------------------------------------------------------------------
# Stages 1-4: turn the ECG into a signal with one clear bump per heartbeat
# ----------------------------------------------------------------------------

def five_point_derivative(signal, fs):
    """Stage 2: slope of the signal (Pan-Tompkins 5-point derivative).

    y[n] = fs/8 * (2x[n+1] + x[n+2] - x[n-2] - 2x[n-1])
    The QRS complex is the steepest part of the ECG, so its slope stands out
    much more than the slow P and T waves.
    """
    kernel = np.array([1, 2, 0, -2, -1]) * fs / 8
    return np.convolve(signal, kernel, mode="same")


def moving_window_integration(signal, fs, window_s=0.150):
    """Stage 4: average over a sliding 150 ms window.

    150 ms is about the width of the widest normal QRS. A shorter window
    breaks one QRS into several bumps; a longer one merges the QRS with the
    T wave. mode="same" centres the window, so the bump is not delayed.
    """
    width = int(round(window_s * fs))
    return np.convolve(signal, np.ones(width) / width, mode="same")


# ----------------------------------------------------------------------------
# Stage 5: adaptive thresholds decide which bumps are heartbeats
# ----------------------------------------------------------------------------

def _adaptive_threshold_detection(mwi, slope, fs):
    """Classify each bump of the integrated signal as heartbeat or noise.

    The detector keeps two running estimates:
        signal_level - typical height of a real heartbeat bump
        noise_level  - typical height of everything else
    and sets the threshold one quarter of the way from noise to signal.
    Each new bump updates one of the two, so the threshold follows changes
    in amplitude (e.g. electrode contact or posture changing over time).

    Returns sample indices of detected beats in the integrated signal.
    """
    refractory = int(0.200 * fs)   # the heart can't beat again within 200 ms
    t_wave_window = int(0.360 * fs)  # a bump this soon after a beat may be a T wave
    slope_window = int(0.075 * fs)

    # Candidate bumps: every local maximum, at least 200 ms apart.
    candidates, _ = find_peaks(mwi, distance=refractory)

    # Learning phase: initialise the levels from the first 2 seconds.
    first_2s = mwi[: 2 * fs]
    signal_level = 0.25 * first_2s.max()
    noise_level = 0.5 * first_2s.mean()

    def threshold():
        return noise_level + 0.25 * (signal_level - noise_level)

    beats = []
    rr_intervals = []            # recent beat-to-beat intervals, in samples
    rejected_since_last = []     # bumps rejected since the last beat (for searchback)

    def accept(peak, height, weight):
        nonlocal signal_level
        if beats:
            rr_intervals.append(peak - beats[-1])
        beats.append(peak)
        signal_level = weight * height + (1 - weight) * signal_level
        rejected_since_last.clear()

    for peak in candidates:
        height = mwi[peak]

        # Searchback: if far too long has passed since the last beat
        # (more than 166% of the recent average interval), we probably
        # missed one. Go back and take the biggest rejected bump, if it
        # clears a lower threshold (half the normal one).
        if beats and len(rr_intervals) >= 2:
            rr_average = np.mean(rr_intervals[-8:])
            if peak - beats[-1] > 1.66 * rr_average and rejected_since_last:
                best = max(rejected_since_last, key=lambda p: mwi[p])
                if mwi[best] > 0.5 * threshold():
                    accept(best, mwi[best], weight=0.25)

        if height > threshold():
            # T-wave check: a bump soon after a beat whose slope is less
            # than half the previous beat's slope is a T wave, not a QRS.
            if beats and peak - beats[-1] < t_wave_window:
                this_slope = np.abs(slope[max(peak - slope_window, 0): peak + slope_window]).max()
                last_slope = np.abs(slope[max(beats[-1] - slope_window, 0): beats[-1] + slope_window]).max()
                if this_slope < 0.5 * last_slope:
                    noise_level = 0.125 * height + 0.875 * noise_level
                    continue
            accept(peak, height, weight=0.125)
        else:
            noise_level = 0.125 * height + 0.875 * noise_level
            rejected_since_last.append(peak)

    return np.array(beats, dtype=int)


# ----------------------------------------------------------------------------
# Full detector
# ----------------------------------------------------------------------------

def detect_r_peaks(clean_ecg, fs, search_window_s=0.100):
    """Detect R-peaks with the Pan-Tompkins approach.

    clean_ecg should already be band-pass filtered (0.5-40 Hz), which centres
    it on 0 mV so that "largest deflection" is meaningful in stage 6.

    Returns a dict with the R-peak sample indices and each intermediate stage,
    so every stage can be plotted and inspected.
    """
    qrs_band = bandpass_filter(clean_ecg, fs, 5, 15)          # Stage 1
    slope = five_point_derivative(qrs_band, fs)               # Stage 2
    squared = slope ** 2                                      # Stage 3
    mwi = moving_window_integration(squared, fs)              # Stage 4
    mwi_beats = _adaptive_threshold_detection(mwi, slope, fs) # Stage 5

    # Stage 6: the integrated bump marks roughly where the QRS is, not the
    # exact tip of the R wave. Look within +/-100 ms in the cleaned ECG
    # and take the largest deflection, up OR down. Most beats in MLII point
    # up, but a premature ventricular contraction (PVC) can point down;
    # taking only the highest point would land on a small bump next to it.
    half = int(search_window_s * fs)
    r_peaks = []
    for beat in mwi_beats:
        start, stop = max(beat - half, 0), min(beat + half, len(clean_ecg))
        r_peaks.append(start + np.argmax(np.abs(clean_ecg[start:stop])))
    r_peaks = np.unique(r_peaks)  # two nearby bumps can refine to the same peak

    return {
        "r_peaks": r_peaks,
        "qrs_band": qrs_band,
        "slope": slope,
        "squared": squared,
        "mwi": mwi,
    }


def evaluate_detections(detected, reference, fs, tolerance_s=0.150):
    """Compare detected beats with expert annotations.

    A detection within 150 ms of an annotated beat is a match (the tolerance
    used by the ANSI/AAMI EC57 standard for evaluating beat detectors).
    Each annotation can be matched only once.

    Sensitivity = TP / (TP + FN): share of real beats we found.
    PPV         = TP / (TP + FP): share of our detections that were real.
    A score with nothing to divide by (e.g. PPV when nothing was detected)
    is undefined and returned as NaN ("not a number").
    """
    tolerance = int(tolerance_s * fs)
    detected = np.sort(detected)
    used = np.zeros(len(detected), dtype=bool)
    true_positives = 0

    for beat in reference:
        # Find the nearest unused detection to this annotated beat.
        distances = np.abs(detected - beat).astype(float)
        distances[used] = np.inf
        if len(distances) and distances.min() <= tolerance:
            used[np.argmin(distances)] = True
            true_positives += 1

    false_negatives = len(reference) - true_positives
    false_positives = len(detected) - true_positives
    return {
        "true_positives": true_positives,
        "false_negatives": false_negatives,
        "false_positives": false_positives,
        "sensitivity": safe_ratio(true_positives, true_positives + false_negatives),
        "ppv": safe_ratio(true_positives, true_positives + false_positives),
    }


def safe_ratio(numerator, denominator):
    """numerator / denominator, or NaN when the denominator is 0."""
    return numerator / denominator if denominator else float("nan")
