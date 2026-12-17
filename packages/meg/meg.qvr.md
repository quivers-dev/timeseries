---
title: "MEG"
description: "Re-exports coil responses, magnetic lead fields, signal-space separation, and the measurement model that MEG shares with EEG."
---

A magnetoencephalogram (MEG) records the magnetic field outside the head. Modeling it requires the field that a current in the brain produces and the response of each sensor to that field. This module re-exports the functions for both, from [`meg.forward`](meg/forward.qvr.md) and [`meg.coils`](meg/coils.qvr.md), together with the separation of brain activity from external interference in [`meg.sss`](meg/sss.qvr.md) and the parts of the measurement model that MEG shares with electric recordings, from [`electrophysiology`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/electrophysiology.qvr.md).

```qvr
export import electrophysiology
export import meg.coils
export import meg.forward
export import meg.sss
```
