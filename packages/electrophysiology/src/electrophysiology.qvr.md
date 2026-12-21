---
title: "Electrophysiology"
description: "The linear measurement model shared by electric and magnetic brain recordings: forward projection, noise scoring, and joint preprocessing."
---

A likelihood for an electric or a magnetic recording of the brain needs several parts that do not depend on the physics of the particular instrument. Electroencephalography (EEG) and magnetoencephalography (MEG) share a linear measurement model, in which currents at a set of sources give rise to a signal at each sensor, the instrument combines the sensors into channels, and noise is added. This module collects the three parts of that model that do not depend on the instrument.

Let $J$ hold the currents, with a row for each time and a column for each source. The recording $Y$, with a row for each time and a column for each channel, is

$$Y = J F R + E,$$

where $F$ is the lead field, with a row for each source and a column for each sensor, $R$ is the map from sensors to channels, and $E$ is the noise.

The root re-exports the modules that define these parts. [`forward`](electrophysiology/forward.qvr.md) computes $JFR$, [`noise`](electrophysiology/noise.qvr.md) scores a recording against that prediction, and [`preprocess`](electrophysiology/preprocess.qvr.md) applies one linear transformation to the recording, the lead field, and the noise covariance together. Each of those pages gives the contracts of the declarations it defines, and the root adds no declaration of its own.

The modules for source estimation ([`inverse`](electrophysiology/inverse.qvr.md) and [`beamformer`](electrophysiology/beamformer.qvr.md)), for phase synchronization ([`connectivity`](electrophysiology/connectivity.qvr.md)), and for coordinate frames ([`frames`](electrophysiology/frames.qvr.md)) are imported separately. The package does not compute a lead field. Lead fields come from [`eeg`](https://github.com/quivers-dev/timeseries/blob/main/packages/eeg/src/eeg/forward.qvr.md) and [`meg`](https://github.com/quivers-dev/timeseries/blob/main/packages/meg/src/meg/forward.qvr.md).

```qvr
export import electrophysiology.forward
export import electrophysiology.noise
export import electrophysiology.preprocess
```

## Package references

The submodules cite the following works. Each entry is followed by the module that uses it.

- Gross, J., Kujala, J., Hämäläinen, M., Timmermann, L., Schnitzler, A., & Salmelin, R. (2001). Dynamic imaging of coherent sources: Studying neural interactions in the human brain. *Proceedings of the National Academy of Sciences*, 98(2), 694–699. [doi:10.1073/pnas.98.2.694](https://doi.org/10.1073/pnas.98.2.694)
  Cited in [`electrophysiology.beamformer`](electrophysiology/beamformer.qvr.md).
- Hämäläinen, M. S., & Ilmoniemi, R. J. (1994). Interpreting magnetic fields of the brain: Minimum norm estimates. *Medical & Biological Engineering & Computing*, 32(1), 35–42. [doi:10.1007/BF02512476](https://doi.org/10.1007/BF02512476)
  Cited in [`electrophysiology.inverse`](electrophysiology/inverse.qvr.md).
- Lachaux, J.-P., Rodriguez, E., Martinerie, J., & Varela, F. J. (1999). Measuring phase synchrony in brain signals. *Human Brain Mapping*, 8(4), 194–208. [doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C](https://doi.org/10.1002/%28SICI%291097-0193%281999%298:4%3C194::AID-HBM4%3E3.0.CO;2-C)
  Cited in [`electrophysiology.connectivity`](electrophysiology/connectivity.qvr.md).
- Stam, C. J., Nolte, G., & Daffertshofer, A. (2007). Phase lag index: Assessment of functional connectivity from multi channel EEG and MEG with diminished bias from common sources. *Human Brain Mapping*, 28(11), 1178–1193. [doi:10.1002/hbm.20346](https://doi.org/10.1002/hbm.20346)
  Cited in [`electrophysiology.connectivity`](electrophysiology/connectivity.qvr.md).
- Van Veen, B. D., van Drongelen, W., Yuchtman, M., & Suzuki, A. (1997). Localization of brain electrical activity via linearly constrained minimum variance spatial filtering. *IEEE Transactions on Biomedical Engineering*, 44(9), 867–880. [doi:10.1109/10.623056](https://doi.org/10.1109/10.623056)
  Cited in [`electrophysiology.beamformer`](electrophysiology/beamformer.qvr.md).
- Vinck, M., Oostenveld, R., van Wingerden, M., Battaglia, F., & Pennartz, C. M. A. (2011). An improved index of phase-synchronization for electrophysiological data in the presence of volume-conduction, noise and sample-size bias. *NeuroImage*, 55(4), 1548–1565. [doi:10.1016/j.neuroimage.2011.01.055](https://doi.org/10.1016/j.neuroimage.2011.01.055)
  Cited in [`electrophysiology.connectivity`](electrophysiology/connectivity.qvr.md).
- Vinck, M., van Wingerden, M., Womelsdorf, T., Fries, P., & Pennartz, C. M. A. (2010). The pairwise phase consistency: A bias-free measure of rhythmic neuronal synchronization. *NeuroImage*, 51(1), 112–122. [doi:10.1016/j.neuroimage.2010.01.073](https://doi.org/10.1016/j.neuroimage.2010.01.073)
  Cited in [`electrophysiology.connectivity`](electrophysiology/connectivity.qvr.md).
