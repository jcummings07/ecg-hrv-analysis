"""Load MIT-BIH Arrhythmia Database records downloaded by download_data.py."""

from pathlib import Path

import numpy as np
import wfdb

DATA_DIR = Path(__file__).parent / "data" / "mitdb"

# Annotation symbols that mark a heartbeat. Others (like "+", a rhythm
# change, or "~", a noise note) describe the recording, not a beat.
BEAT_SYMBOLS = set("NLRBAaJSVrFejnE/fQ?")


def load_record(record_name, lead="MLII"):
    """Return one lead's signal (mV), the sampling rate (Hz), and annotated beats.

    The annotated beats are sample indices of every beat the cardiologists
    labelled, used as the reference ("ground truth") for scoring.
    """
    record = wfdb.read_record(DATA_DIR / record_name, layout="uniform",
                              channel_names=[lead])
    ecg = record.signals.values[:, 0]
    fs = int(record.metadata.fs)
    reference_beats, _ = load_beat_labels(record_name)
    return ecg, fs, reference_beats


def load_beat_labels(record_name):
    """Return (sample index, label) of every annotated beat.

    Labels are single letters, e.g. "N" normal, "V" premature ventricular
    contraction (PVC), "A" atrial premature beat.
    """
    annotations = wfdb.read_annotations(DATA_DIR / record_name, annotator="atr")
    symbols = np.asarray(annotations.symbol)
    is_beat = np.isin(symbols, list(BEAT_SYMBOLS))
    return np.asarray(annotations.sample)[is_beat], symbols[is_beat]
