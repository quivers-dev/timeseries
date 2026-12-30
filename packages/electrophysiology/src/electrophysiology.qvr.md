---
title: "Electrophysiology"
description: "The linear measurement model shared by electric and magnetic brain recordings: forward projection, noise scoring, and joint preprocessing."
---

A likelihood for an electric or a magnetic recording of the brain needs several parts that do not depend on the physics of the particular instrument. Electroencephalography (EEG) and magnetoencephalography (MEG) share a linear measurement model, in which currents at a set of sources give rise to a signal at each sensor, the instrument combines the sensors into channels, and noise is added. This module collects three of those parts.

Let $J$ hold the currents, with a row for each time and a column for each source. The recording $Y$, with a row for each time and a column for each channel, is

$$Y = J F R + E,$$

where $F$ is the lead field, with a row for each source and a column for each sensor, $R$ is the map from sensors to channels, and $E$ is the noise.

The root re-exports the modules that define these parts. [`forward`](electrophysiology/forward.qvr.md) computes $JFR$, [`noise`](electrophysiology/noise.qvr.md) scores a recording against that prediction, and [`preprocess`](electrophysiology/preprocess.qvr.md) applies one linear transformation to the recording, the lead field, and the noise covariance together. Each of those pages gives the contracts of the declarations that it defines, and the root adds no declaration of its own.

The modules for source estimation ([`inverse`](electrophysiology/inverse.qvr.md) and [`beamformer`](electrophysiology/beamformer.qvr.md)), for phase synchronization ([`connectivity`](electrophysiology/connectivity.qvr.md)), and for coordinate frames ([`frames`](electrophysiology/frames.qvr.md)) are imported separately. The package does not compute a lead field, which comes from [`eeg`](../../eeg/src/eeg/forward.qvr.md) or [`meg`](../../meg/src/meg/forward.qvr.md).

```qvr
export import electrophysiology.forward
export import electrophysiology.noise
export import electrophysiology.preprocess
```
