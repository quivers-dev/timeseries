---
title: "MEG"
description: "Re-exports coil responses, magnetic lead fields, signal-space separation, and the measurement model that MEG shares with EEG."
---

A magnetoencephalogram (MEG) records the effect of currents that flow in the brain. Each sensor responds to the magnetic field outside the head, and so a model of the recording needs the field that the current produces and the response of each sensor to that field.

This module re-exports the functions for both from [`meg.forward`](meg/forward.qvr.md) and [`meg.coils`](meg/coils.qvr.md). It also re-exports the separation of brain activity from external interference in [`meg.sss`](meg/sss.qvr.md) and the parts of the measurement model that MEG shares with electric recordings, which [`electrophysiology`](../../electrophysiology/src/electrophysiology.qvr.md) defines. It defines nothing itself, and the contract of each re-exported name is given in the module that defines it.

```qvr
export import electrophysiology
export import meg.coils
export import meg.forward
export import meg.sss
```
