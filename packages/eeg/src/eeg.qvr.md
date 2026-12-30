---
title: "EEG"
description: "Re-exports electrode forward operators, spherical spline montages, and the measurement model that EEG shares with magnetic recordings."
---

An electroencephalogram (EEG) records the effect of currents that flow in the brain. Each channel reports a difference of electric potential between electrodes on the scalp, and so a model of the recording needs the potential that the current produces at each electrode and the differences that the channels take.

This module re-exports the functions for the potential from [`eeg.forward`](eeg/forward.qvr.md), together with the spherical spline montages of [`eeg.montage`](eeg/montage.qvr.md) and the parts of the measurement model that EEG shares with magnetic recordings, which [`electrophysiology`](../../electrophysiology/src/electrophysiology.qvr.md) defines and which include the pairing of a lead field with a reference. It defines nothing itself, and the contract of each re-exported name is given in the module that defines it. The reference matrices, which state the differences that the channels take, are in [`eeg.reference`](eeg/reference.qvr.md), which a client imports separately.

```qvr
export import electrophysiology
export import eeg.forward
export import eeg.montage
```
