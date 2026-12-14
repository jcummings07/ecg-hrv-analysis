"""Download records from the MIT-BIH Arrhythmia Database (PhysioNet)."""

from pathlib import Path

import wfdb

DATA_DIR = Path(__file__).parent / "data" / "mitdb"

# A mix of easy and hard records for evaluating the beat detector:
#   100, 101, 103  mostly clean, normal rhythm
#   105            heavy noise and baseline artifacts
#   106, 119, 208  frequent premature ventricular contractions (PVCs)
#   108            unusual waveforms: large P waves, small/variable QRS
#   116            very large QRS complexes
#   203            atrial flutter/fibrillation, frequent PVCs, noise
RECORDS = ["100", "101", "103", "105", "106", "108", "116", "119", "203", "208"]


def main():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # For each record: .hea (header), .dat (signal) and .atr (beat annotations).
    # annotators=["atr"] is needed: without it, annotation files are skipped.
    # Files already downloaded and matching PhysioNet's checksums are skipped.
    wfdb.download_records("mitdb", DATA_DIR, records=RECORDS, annotators=["atr"])
    print(f"Downloaded {len(RECORDS)} records to {DATA_DIR}")


if __name__ == "__main__":
    main()
