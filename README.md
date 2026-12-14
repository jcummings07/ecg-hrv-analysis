# ECG heartbeat detection and heart rate variability

A Python pipeline that finds every heartbeat in a raw ECG and computes heart rate and heart rate variability (HRV), the way a wearable does, validated against cardiologist-labelled data.

![Raw ECG (top) and filtered ECG with every detected heartbeat marked (bottom), first 10 seconds of MIT-BIH record 100](figures/r_peak_detection_record100_first10s.png)

*Top: the raw recording, with baseline drift and noise. Bottom: the same 10 seconds after filtering, with each heartbeat the detector found marked in red.*

## What the pipeline does

1. **Cleans the signal.** A band-pass filter keeps 0.5–40 Hz. Below 0.5 Hz is slow drift from breathing and movement; above 40 Hz is muscle noise and power-line interference. The filter runs forwards and backwards so it doesn't shift heartbeats in time, which matters because HRV depends on beat timing to within milliseconds.
2. **Finds each heartbeat.** The detector follows the Pan-Tompkins approach and is written from scratch rather than called from a library. It highlights the steep slope of each beat's QRS complex, turns that into one smooth bump per beat, and decides which bumps are real beats using thresholds that adapt as the signal changes. Extra rules reject T waves and go back to look for beats it may have missed. Each stage is explained in comments in [`ecg_processing.py`](ecg_processing.py).
3. **Checks itself against experts.** Every detected beat is matched to the cardiologists' labels in the MIT-BIH Arrhythmia Database, using the 150 ms tolerance from the ANSI/AAMI EC57 standard for testing beat detectors.
4. **Computes heart rate and HRV.** It measures the time between beats, removes intervals that don't look like normal beats, and calculates the standard measures from the 1996 Task Force guidelines:
   - **Mean heart rate**
   - **SDNN:** overall variability
   - **RMSSD and pNN50:** beat-to-beat variability, mostly driven by the parasympathetic ("rest and digest") nervous system
   - **LF/HF:** the balance between slow and fast rhythms in heart rate

## Results

### Beat detection: 10 records, 22,918 beats

The records mix clean recordings with some of the hardest in the database:

| Record | Why it's included |
|---|---|
| 105 | heavy noise |
| 108 | unusually tall P waves |
| 106, 119, 208 | frequent premature ventricular contractions (PVCs) |
| 116 | very large QRS complexes |
| 203 | atrial fibrillation and flutter |

| Record | Reference beats | Detected | Missed | False alarms | Sensitivity (%) | PPV (%) |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 2273 | 2273 | 0 | 0 | 100.00 | 100.00 |
| 101 | 1865 | 1868 | 1 | 4 | 99.95 | 99.79 |
| 103 | 2084 | 2083 | 1 | 0 | 99.95 | 100.00 |
| 105 | 2572 | 2615 | 8 | 51 | 99.69 | 98.05 |
| 106 | 2027 | 2026 | 2 | 1 | 99.90 | 99.95 |
| 108 | 1763 | 2064 | 4 | 305 | 99.77 | 85.22 |
| 116 | 2412 | 2391 | 24 | 3 | 99.00 | 99.87 |
| 119 | 1987 | 1988 | 0 | 1 | 100.00 | 99.95 |
| 203 | 2980 | 2922 | 77 | 19 | 97.42 | 99.35 |
| 208 | 2955 | 2939 | 20 | 4 | 99.32 | 99.86 |
| **Total** | **22918** | **23169** | **137** | **388** | **99.40** | **98.33** |

- **Sensitivity** answers: *of the real heartbeats, how many did the detector find?* Missed beats make heart rate read low.
- **Positive predictivity (PPV)** answers: *of the beats the detector reported, how many were real?* False alarms make heart rate read high.

A detector needs both to be high: marking every sample as a beat gives perfect sensitivity and terrible PPV. The totals add up beats across all records before dividing, so longer records count for more. For comparison, the original Pan-Tompkins paper reported 99.3% on the full 48-record database.

**Where it struggles, and why** (from inspecting where the errors happen):
- **108:** 305 false alarms. In this lead, a sharp, tall P wave comes about 0.2 s before each downward-pointing beat, just past the detector's 200 ms refractory period, so both are counted.
- **105:** false alarms fall midway between beats, during stretches the experts marked as noisy.
- **116, 208:** missed beats come in runs where the beats suddenly become much smaller than usual. In 116 they drop to 0.18 mV against a typical 3 mV, and the adaptive threshold takes several beats to catch up.
- **203:** in atrial fibrillation, the rhythm is fast and irregular and PVC shapes vary, so smaller beats arriving early get missed.

### Heart rate and HRV: detected beats vs. expert labels

![RR intervals over 30 minutes with removed intervals marked, and the power spectrum with LF and HF bands, for record 100](figures/hrv_record100.png)

HRV was computed twice for each record:
- **detected:** from the detector's beats, cleaned only by how long each interval is, which is all a wearable can do;
- **reference:** from the experts' labels, using only intervals between two beats labelled normal.

Each cell below is **detected / reference**.

| Record | Heart rate (bpm) | SDNN (ms) | RMSSD (ms) | pNN50 (%) | LF/HF | Intervals kept (%) |
|---|---:|---:|---:|---:|---:|---:|
| 100 | 75.5 / 75.5 | 38.0 / 36.0 | 30.7 / 27.5 | 7.5 / 6.1 | 0.23 / 0.10 | 97.8 / 97.0 |
| 101 | 62.0 / 62.0 | 66.3 / 69.4 | 38.8 / 43.4 | 20.7 / 20.4 | 0.40 / 0.99 | 99.6 / 99.5 |
| 103 | 69.2 / 69.3 | 45.7 / 45.9 | 32.1 / 31.5 | 11.0 / 10.3 | 0.33 / 0.33 | 99.9 / 99.8 |
| 105 | 86.2 / 85.5 | 39.3 / 41.0 | 26.8 / 41.4 | 3.2 / 1.5 | 0.32 / 0.22 | 93.5 / 96.4 |
| 106 | 67.3 / 67.4 | 165.3 / 106.1 | 89.7 / 54.8 | 38.9 / 36.2 | 1.29 / 1.63 | 59.6 / 53.5 |
| 108 | 60.9 / 58.6 | 135.3 / 103.4 | 70.2 / 87.1 | 42.5 / 40.5 | 1.16 / 1.19 | 81.0 / 97.4 |
| 116 | 80.0 / 80.2 | 22.8 / 22.8 | 17.8 / 18.2 | 0.1 / 0.2 | 1.20 / 0.78 | 90.7 / 91.0 |
| 119 | 66.1 / 66.0 | 42.7 / 41.4 | 35.1 / 34.5 | 16.3 / 16.5 | 1.83 / 1.86 | 55.4 / 55.3 |
| 203 | 96.8 / 98.7 | 135.2 / 185.5 | 99.0 / 221.3 | 59.7 / 79.4 | 2.50 / 1.04 | 48.5 / 73.9 |
| 208 | 98.1 / 98.3 | 60.6 / 55.1 | 79.3 / 23.8 | 49.2 / 3.3 | 0.43 / 3.30 | 69.6 / 23.5 |

**What holds up:**
- **Heart rate:** agrees within 0.2 bpm on 7 of 10 records. The largest gap is 2.3 bpm on record 108, caused by its P-wave false alarms.
- **Detection timing is accurate enough for HRV.** On record 100, using detected instead of expert beat times changes RMSSD by only 0.2 ms (27.5 → 27.7 ms). The median timing error is 0 ms and the largest is 5.6 ms.
- **SDNN and RMSSD:** on records 103, 116 and 119, both agree within 1.5 ms.
- **The spectrum peak in record 100 is real.** The sharp peak at 0.167 Hz is respiratory sinus arrhythmia, heart rate rising and falling with steady breathing at about 10 breaths per minute. A second method that doesn't resample the data (Lomb-Scargle) and the expert beat times both show the same peak.

**Limitations:**
- **Frequent PVCs break length-based cleaning (106, 208).** When abnormal beats are this common, they distort the "local median" that intervals are compared against, so many intervals around PVCs are wrongly kept. In record 208, 483 intervals ending in a PVC were kept, and RMSSD reads 79 ms against the experts' 24 ms. Fixing this needs a step that classifies each beat's shape (normal vs. PVC), not just its timing.
- **Record 203 has no meaningful HRV.** HRV describes how the nervous system varies a heart in normal (sinus) rhythm. In atrial fibrillation, beat-to-beat variation is chaotic, so 203's numbers shouldn't be interpreted physiologically, whichever method produced them. A real device would detect the arrhythmia and stop reporting HRV.
- **Mildly premature beats get through.** Atrial premature beats that arrive less than 20% early look normal by timing alone. They account for record 100's RMSSD reading 30.7 ms instead of 27.5 ms.
- **LF/HF is unstable.** A handful of intervals kept or removed can halve or double it, as in records 101 and 116, even where SDNN and RMSSD agree. It's reported for completeness but shouldn't be relied on.
- **The filter needs the whole recording.** The zero-phase filtering processes the full recording at once. A real-time wearable would need a one-direction filter and would have to correct for its delay.
- **10 of 48 records, from 1970s Holter monitors.** The evaluation covers 10 of the database's 48 records, chosen to include the hard cases. They were recorded with clinical Holter monitors and chest electrodes, not the wrist or finger sensors modern wearables use, which pick up more motion noise.

## How to run it

You'll need Python 3 and git. Developed with Python 3.15 on Windows.

```bash
git clone https://github.com/jcummings07/ecg-hrv-analysis.git
cd ecg-hrv-analysis
python -m venv .venv
```

Activate the virtual environment:
- **Windows (PowerShell):** `.\.venv\Scripts\Activate.ps1`
- **macOS/Linux:** `source .venv/bin/activate`

Then:

```bash
pip install -r requirements.txt

python download_data.py     # download the 10 records from PhysioNet (about 19 MB) into data/
python plot_raw_ecg.py      # figure: first 10 s of raw ECG
python detect_beats.py      # figure: raw vs. filtered ECG with detected beats (record 100)
python evaluate_records.py  # detector results table -> results/detector_performance
python compute_hrv.py       # HRV comparison table and figure -> results/hrv_comparison
python -m pytest            # run the 23 tests
```

| File | What it contains |
|---|---|
| `ecg_processing.py` | band-pass filter, Pan-Tompkins detector, scoring against labels |
| `hrv.py` | RR intervals, interval cleaning, time- and frequency-domain HRV |
| `mitdb.py` | loads a record's signal and the experts' beat labels |
| `tests/` | scoring checks, and HRV checks on simulated heartbeats with known answers |

## Data and references

**Data:** used under the Open Data Commons Attribution License v1.0. Data are downloaded by `download_data.py` and are not stored in this repository.

- Moody, G., & Mark, R. (2005). MIT-BIH Arrhythmia Database (version 1.0.0). PhysioNet. https://doi.org/10.13026/C2F305
- Moody GB, Mark RG. The impact of the MIT-BIH Arrhythmia Database. *IEEE Engineering in Medicine and Biology*. 2001;20(3):45–50.
- Pollard, T., Moody, B. E., Lehman, L., Gow, B., Fernandes, C., Xie, C., Johnson, A., Mark, R. G., & Heldt, T. (2026). PhysioNet as a global platform for biomedical research. *Nature Health*. https://doi.org/10.1038/s44360-026-00096-z

**Methods:**

- Pan J, Tompkins WJ. A real-time QRS detection algorithm. *IEEE Transactions on Biomedical Engineering*. 1985;32(3):230–236.
- Task Force of the European Society of Cardiology and the North American Society of Pacing and Electrophysiology. Heart rate variability: standards of measurement, physiological interpretation and clinical use. *Circulation*. 1996;93(5):1043–1065.
- ANSI/AAMI EC57: Testing and reporting performance results of cardiac rhythm and ST segment measurement algorithms.

## How I used AI tools

I built this project with Claude Code, an AI coding assistant.

**What the AI did**
- Wrote the code, tests and this README, explaining each step in plain language as it went.
- Ran the analyses and investigated where the detector and HRV numbers went wrong, such as tracing record 108's false alarms to tall P waves.
- Found and fixed bugs along the way: a downward-pointing PVC was timed 75 ms late, and the scoring code crashed when no beats were detected.

**What I checked**
- Ran every script on my own laptop and approved each step before moving on.
- Inspected the R-peak figure beat by beat to confirm:
  - every heartbeat was marked;
  - no P or T waves were falsely marked;
  - the filtered signal's baseline was centered and smoother than the raw one.
- Reviewed the results tables and noted which records scored lowest.

**What I decided**
- Made this a wearables-focused project. It builds on a portable ECG device I designed and built in a UCLA engineering design course.
- Had the beat detector written from scratch, following Pan-Tompkins, rather than calling a library that does it.
- Required testing on the hardest records and scoring against cardiologists' labels, not only on an easy example.
- Asked for honest reporting of limitations, and kept the AI credited as co-author on every commit.
