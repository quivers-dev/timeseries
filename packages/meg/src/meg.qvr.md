---
title: "MEG"
description: "Re-exports coil responses, magnetic lead fields, signal-space separation, and the measurement model that MEG shares with EEG."
---

A magnetoencephalogram (MEG) records the effect of currents that flow in the brain. Each sensor responds to the magnetic field outside the head, so a model of the recording needs two things: the field that the current produces, and the response of each sensor to that field.

This module re-exports the functions for both from [`meg.forward`](meg/forward.qvr.md) and [`meg.coils`](meg/coils.qvr.md). It also re-exports the separation of brain activity from external interference in [`meg.sss`](meg/sss.qvr.md) and the parts of the measurement model that MEG shares with electric recordings, which [`electrophysiology`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology.qvr.md) defines. It defines nothing itself, and the contract of each re-exported name is given in the module that defines it.

```qvr
export import electrophysiology
export import meg.coils
export import meg.forward
export import meg.sss
```

## Package references

The following works are cited in the modules of this package, each at the definition that it supports.

- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
  Cited in [`meg.forward`](meg/forward.qvr.md).
- Taulu, S., & Kajola, M. (2005). Presentation of electromagnetic multichannel data: The signal space separation method. *Journal of Applied Physics*, 97(12), 124905. [doi:10.1063/1.1935742](https://doi.org/10.1063/1.1935742)
  Cited in [`meg.sss`](meg/sss.qvr.md).
- Taulu, S., & Simola, J. (2006). Spatiotemporal signal space separation method for rejecting nearby interference in MEG measurements. *Physics in Medicine and Biology*, 51(7), 1759–1768. [doi:10.1088/0031-9155/51/7/008](https://doi.org/10.1088/0031-9155/51/7/008)
  Cited in [`meg.sss`](meg/sss.qvr.md).
