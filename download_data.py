"""Download record 100 from the MIT-BIH Arrhythmia Database (PhysioNet)."""

from pathlib import Path

import wfdb

DATA_DIR = Path(__file__).parent / "data" / "mitdb"


def main():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # Downloads 100.hea (header), 100.dat (signal) and 100.atr (beat annotations).
    # annotators=["atr"] is needed: without it, annotation files are skipped.
    wfdb.download_records("mitdb", DATA_DIR, records=["100"], annotators=["atr"])
    print(f"Downloaded record 100 to {DATA_DIR}")


if __name__ == "__main__":
    main()
