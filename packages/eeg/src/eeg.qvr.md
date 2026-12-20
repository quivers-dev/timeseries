---
title: "EEG"
description: "Re-exports electrode forward operators, spherical spline montages, and the measurement model that EEG shares with magnetic recordings."
---

An electroencephalogram (EEG) records differences in electric potential between electrodes on the scalp. Modeling it requires the potential that a current in the brain produces at each electrode and the differences that the recording reports. This module re-exports the functions for both, from [`eeg.forward`](eeg/forward.qvr.md), together with the montages of [`eeg.montage`](eeg/montage.qvr.md) and the parts of the measurement model that EEG shares with magnetic recordings, from [`electrophysiology`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology.qvr.md). The reference operators are in [`eeg.reference`](eeg/reference.qvr.md), which is imported separately.

```qvr
export import electrophysiology
export import eeg.forward
export import eeg.montage
```

## Package references

- Kayser, J., & Tenke, C. E. (2006). Principal components analysis of Laplacian waveforms as a generic method for identifying ERP generator patterns: I. Evaluation with auditory oddball tasks. *Clinical Neurophysiology*, 117(2), 348–368. [doi:10.1016/j.clinph.2005.08.034](https://doi.org/10.1016/j.clinph.2005.08.034)
  Cited in [`eeg.montage`](eeg/montage.qvr.md).
- Perrin, F., Pernier, J., Bertrand, O., & Echallier, J. F. (1989). Spherical splines for scalp potential and current density mapping. *Electroencephalography and Clinical Neurophysiology*, 72(2), 184–187. [doi:10.1016/0013-4694(89)90180-6](https://doi.org/10.1016/0013-4694(89)90180-6)
  Cited in [`eeg.montage`](eeg/montage.qvr.md).
- Sarvas, J. (1987). Basic mathematical and electromagnetic concepts of the biomagnetic inverse problem. *Physics in Medicine and Biology*, 32(1), 11–22. [doi:10.1088/0031-9155/32/1/004](https://doi.org/10.1088/0031-9155/32/1/004)
  Cited in [`eeg.forward`](eeg/forward.qvr.md).
- Yao, D. (2017). Is the surface potential integral of a dipole in a volume conductor always zero? A cloud over the average reference of EEG and ERP. *Brain Topography*, 30(2), 161–171. [doi:10.1007/s10548-016-0543-x](https://doi.org/10.1007/s10548-016-0543-x)
  Cited in [`eeg.forward`](eeg/forward.qvr.md).
