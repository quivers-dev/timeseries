---
title: "EEG"
description: "Re-exports electrode forward operators, spherical spline montages, and the measurement model that EEG shares with magnetic recordings."
---

An electroencephalogram (EEG) records differences in electric potential between electrodes on the scalp. Modeling it requires the potential that a current in the brain produces at each electrode and the differences that the recording reports. This module re-exports the functions for both, from [`eeg.forward`](eeg/forward.qvr.md), together with the montages of [`eeg.montage`](eeg/montage.qvr.md) and the parts of the measurement model that EEG shares with magnetic recordings, from [`electrophysiology`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/electrophysiology.qvr.md). The reference operators are in [`eeg.reference`](eeg/reference.qvr.md), which is imported separately.

```qvr
export import electrophysiology
export import eeg.forward
export import eeg.montage
```
