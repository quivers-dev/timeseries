# Timecourse models

This Quivers workspace models events, signals, and responses on experimental
and acquisition clocks. Packages can be used together or installed separately.

| Package | What it models |
| --- | --- |
| [`clocks`](packages/clocks) | Clock domains, calibrated mappings, and sampling grids |
| [`timecourse`](packages/timecourse) | Timed streams, held values, epochs, and availability |
| [`convolution`](packages/convolution) | Response bases, event encodings, filters, and history-dependent gain |
| [`observation`](packages/observation) | Mixtures and observation laws for independent or serially dependent samples |
| [`electrophysiology`](packages/electrophysiology) | Source projection, inverse models, coordinate frames, and connectivity |
| [`eeg`](packages/eeg) | Electric lead fields and reference ranges |
| [`meg`](packages/meg) | Magnetic lead fields and coil geometry |
| [`fmri`](packages/fmri) | Vascular response and BOLD acquisition |
| [`neurodynamics`](packages/neurodynamics) | Neural dynamics and hidden states |
| [`patterns`](packages/patterns) | Multivariate response comparisons and fitted mean spaces |
| [`population`](packages/population) | Group estimates and multiple-comparison decisions |
| [`spatial`](packages/spatial) | Spatial support, aggregation, and structure priors |
| [`chronometry`](packages/chronometry) | Choice, latency, and duration laws |
| [`reading`](packages/reading) | Display policies and reading measures |

Each member contains literate QVR tests. The [release guide](RELEASING.md)
describes the source checks and the publication process.

[Migration guide](MIGRATION.md) for projects that used `timecourse` or `response_models` 0.1.
