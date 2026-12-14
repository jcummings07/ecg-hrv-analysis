# HRV from detected beats vs. expert labels

Each cell is **detected / reference**. *Detected*: our detector, with intervals cleaned by length only (outside 0.3-2.0 s, or >20% from the local median, removed). *Reference*: the cardiologists' annotations, using only intervals between two beats labelled normal.

HRV describes how the nervous system varies a heart in normal (sinus) rhythm. Record 203 contains atrial flutter and fibrillation, where the beat-to-beat variation is chaotic rather than nervous-system driven, so its HRV values are not physiologically meaningful.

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
