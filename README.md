# Ripplecortex: EEG ripple detection in epilepsy

Finding fast brain ripples in epilepsy recordings.

Do fast brain ripples during deep sleep differ between focal and generalized epilepsy? This MATLAB and EEGLAB project cleans scalp EEG from 30 patients, detects ripples (80 to 250 Hz) in N3 sleep and compares the two groups.

![Ripple rate across the scalp for each group](figures/ripple-scalp-map.png)

Read the [case study](https://sheikhabdullah-dev.github.io/work/ripplecortex/).

## What I found

Ripples were more frequent in the focal group, but **the difference was not statistically significant**.

| Comparison of ripple rate | Result |
|---|---|
| Groups | 21 focal, 8 generalized |
| Difference (events per minute, per channel) | 1.19, 95% CI -0.14 to 2.51 |
| Effect size (Hedges' g) | 0.47, 95% CI -0.35 to 1.30 |
| Welch test / permutation test | p = 0.077 / p = 0.267 |

Treat this as exploratory, for the reasons under [Limits](#limits).

![Ripple rate by group](figures/ripple-rate-by-group.png)

## How it works

1. **Clean:** resample to 250 Hz, filter 0.5 to 40 Hz, remove bad channels, re-reference to the average.
2. **Remove artefacts:** run ICA and drop components ICLabel marks as muscle or eye activity.
3. **Detect ripples:** on N3 sleep at the higher sampling rate, find 80 to 250 Hz events above the mean plus 3 SD that last 10 to 200 ms.
4. **Compare:** ripple rate, spectra, ripple-locked averages, connectivity and source localisation, by group.

![Example ripples](figures/ripple-detection.png)

## What's here

| Path | Contents |
|---|---|
| [`ripplecortex.m`](ripplecortex.m) | The whole pipeline. Settings are at the top. |
| [`docs/method-and-figures.pdf`](docs/method-and-figures.pdf) | Method and per-patient figures, 330 pages |
| [`figures/`](figures) | The main group figures |
| [`study/`](study) | EEGLAB study: 30 patients, 19 channels, 4,140 two-second N3 epochs |

## Run it

**Look at the results.** In MATLAB with EEGLAB, choose *File > Load existing study* and open `study/FocalVsGeneralized.study`.

**Run everything.** You need MATLAB with the Signal Processing Toolbox, EEGLAB and the Biosig, clean_rawdata, ICLabel and DIPFIT plugins. Then:

```matlab
ripplecortex
```

It downloads the recordings it needs on the first run, which takes hours. Figures are saved to `graphs/`.

## Limits

- The groups are small and uneven: 21 patients against 8.
- Scalp EEG picks up muscle activity in the same frequency range as ripples.
- The EEGLAB study holds 9 generalized patients, but only 8 of them appear in the ripple comparison.
- This is a learning project, not a medical tool.

## Data

Recordings come from the public OpenNeuro dataset [ds003555](https://openneuro.org/datasets/ds003555). Patients are identified only by the dataset's own codes. Cite the dataset and its authors if you reuse them.

Axis labels in the figures were darkened after export so they can be read. The plotted data is unchanged.
