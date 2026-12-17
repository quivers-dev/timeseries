---
title: "Electrophysiology"
description: "The linear measurement model shared by electric and magnetic brain recordings: forward projection, noise scoring, and joint preprocessing."
---

Electric and magnetic recordings of the brain share a linear measurement model. Currents at a set of sources give rise to a signal at each sensor, the instrument combines the sensors into channels, and noise is added. Let $J$ hold the currents, with a row for each time and a column for each source. The recording $Y$, with a row for each time and a column for each channel, is

$$Y = J F R + E,$$

where $F$ is the lead field, $R$ the map from sensors to channels, and $E$ the noise.

This module re-exports the three parts of the model that a likelihood needs: [`forward`](electrophysiology/forward.qvr.md) computes $JFR$, [`noise`](electrophysiology/noise.qvr.md) scores a recording against it, and [`preprocess`](electrophysiology/preprocess.qvr.md) applies one linear transformation to the recording, the lead field, and the noise covariance together. The modules for source estimation and connectivity are imported separately. The lead fields themselves come from [`eeg`](https://github.com/quivers-dev/timeseries/blob/main/packages/eeg/eeg/forward.qvr.md) and [`meg`](https://github.com/quivers-dev/timeseries/blob/main/packages/meg/meg/forward.qvr.md).

```qvr
export import electrophysiology.forward
export import electrophysiology.noise
export import electrophysiology.preprocess
```
