---
title: "Functional magnetic resonance imaging"
description: "Hemodynamic, acquisition, and noise models that turn neural activity into a BOLD series, plus the usual regression tools."
---

An analysis of fMRI data must turn a hypothesis about neural activity into a prediction about recorded volumes. Functional magnetic resonance imaging (fMRI) measures the blood oxygenation level dependent (BOLD) signal, a change in blood oxygenation that follows neural activity by several seconds. A model of the measurements thus has two parts: a model of what the neurons do, and a model of how blood flow, the scanner, and noise turn that activity into a recorded series. This package provides the second part, along with the regressions commonly used in place of an explicit neural model.

## Modules

The root module re-exports four of the package's modules, so their declarations are available under `fmri` itself. Each is explained in the module that defines it.

- [`fmri.acquisition`](fmri/acquisition.qvr.md) gives the times at which volumes and slices are measured.
- [`fmri.response`](fmri/response.qvr.md) gives hemodynamic response functions and their integrals.
- [`fmri.vascular`](fmri/vascular.qvr.md) gives differential equations for blood flow and oxygenation, with a linear response derived from them.
- [`fmri.glm`](fmri/glm.qvr.md) gives regression means and scores recorded and held-out volumes.

```qvr
export import fmri.acquisition
export import fmri.glm
export import fmri.response
export import fmri.vascular
```

The remaining modules are imported separately.

- [`fmri.design`](fmri/design.qvr.md) and [`fmri.nuisance`](fmri/nuisance.qvr.md) construct the columns of a design matrix.
- [`fmri.noise`](fmri/noise.qvr.md) gives autocorrelated noise with independent measurement error.
- [`fmri.connectivity`](fmri/connectivity.qvr.md) relates activity in different regions, and [`fmri.resting`](fmri/resting.qvr.md) measures the amplitude of slow fluctuations.

The [classic balloon model example](fmri/examples/classic_vascular.qvr.md) composes the vascular equations, and the [SPM12 response example](fmri/examples/spm_response.qvr.md) states the default response of that software. An [example in `neurodynamics`](https://github.com/aaronstevenwhite/process-models/blob/v0.1.0/packages/neurodynamics/src/neurodynamics/examples/spm_dcm.qvr.md) pairs the vascular equations with the regional neural equations and priors of SPM12.

## Package references

- Buxton, R. B., Wong, E. C., & Frank, L. R. (1998). Dynamics of blood flow and oxygenation changes during brain activation: The balloon model. *Magnetic Resonance in Medicine*, 39(6), 855–864. [doi:10.1002/mrm.1910390602](https://doi.org/10.1002/mrm.1910390602)
  Cited in [`fmri.vascular.balloon`](fmri/vascular/balloon.qvr.md) and [`fmri.vascular.readout`](fmri/vascular/readout.qvr.md).
- Friston, K. J., Buechel, C., Fink, G. R., Morris, J., Rolls, E., & Dolan, R. J. (1997). Psychophysiological and modulatory interactions in neuroimaging. *NeuroImage*, 6(3), 218–229. [doi:10.1006/nimg.1997.0291](https://doi.org/10.1006/nimg.1997.0291)
  Cited in [`fmri.design`](fmri/design.qvr.md).
- Friston, K. J., Fletcher, P., Josephs, O., Holmes, A., Rugg, M. D., & Turner, R. (1998). Event-related fMRI: Characterizing differential responses. *NeuroImage*, 7(1), 30–40. [doi:10.1006/nimg.1997.0306](https://doi.org/10.1006/nimg.1997.0306)
  Cited in [`fmri.response`](fmri/response.qvr.md).
- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
  Cited in [`fmri.design`](fmri/design.qvr.md), [`fmri.vascular.coupling`](fmri/vascular/coupling.qvr.md), [`fmri.vascular.readout`](fmri/vascular/readout.qvr.md), and [the classic vascular example](fmri/examples/classic_vascular.qvr.md).
- Friston, K. J., Williams, S., Howard, R., Frackowiak, R. S. J., & Turner, R. (1996). Movement-related effects in fMRI time-series. *Magnetic Resonance in Medicine*, 35(3), 346–355. [doi:10.1002/mrm.1910350312](https://doi.org/10.1002/mrm.1910350312)
  Cited in [`fmri.nuisance`](fmri/nuisance.qvr.md).
- Friston, K. J., Zarahn, E., Josephs, O., Henson, R. N. A., & Dale, A. M. (1999). Stochastic designs in event-related fMRI. *NeuroImage*, 10(5), 607–619. [doi:10.1006/nimg.1999.0498](https://doi.org/10.1006/nimg.1999.0498)
  Cited in [`fmri.design`](fmri/design.qvr.md).
- Glover, G. H., Li, T.-Q., & Ress, D. (2000). Image-based method for retrospective correction of physiological motion effects in fMRI: RETROICOR. *Magnetic Resonance in Medicine*, 44(1), 162–167. [doi:10.1002/1522-2594(200007)44:1<162::AID-MRM23>3.0.CO;2-E](https://doi.org/10.1002/1522-2594%28200007%2944:1%3C162::AID-MRM23%3E3.0.CO;2-E)
  Cited in [`fmri.nuisance`](fmri/nuisance.qvr.md).
- Mumford, J. A., Turner, B. O., Ashby, F. G., & Poldrack, R. A. (2012). Deconvolving BOLD activation in event-related designs for multivoxel pattern classification analyses. *NeuroImage*, 59(3), 2636–2643. [doi:10.1016/j.neuroimage.2011.08.076](https://doi.org/10.1016/j.neuroimage.2011.08.076)
  Cited in [`fmri.design`](fmri/design.qvr.md).
- Purdon, P. L., & Weisskoff, R. M. (1998). Effect of temporal autocorrelation due to physiological noise and stimulus paradigm on voxel-level false-positive rates in fMRI. *Human Brain Mapping*, 6(4), 239–249. [doi:10.1002/(SICI)1097-0193(1998)6:4<239::AID-HBM4>3.0.CO;2-4](https://doi.org/10.1002/%28SICI%291097-0193%281998%296:4%3C239::AID-HBM4%3E3.0.CO;2-4)
  Cited in [`fmri.noise`](fmri/noise.qvr.md).
- Rissman, J., Gazzaley, A., & D'Esposito, M. (2004). Measuring functional connectivity during distinct stages of a cognitive task. *NeuroImage*, 23(2), 752–763. [doi:10.1016/j.neuroimage.2004.06.035](https://doi.org/10.1016/j.neuroimage.2004.06.035)
  Cited in [`fmri.connectivity`](fmri/connectivity.qvr.md).
- Stephan, K. E., Weiskopf, N., Drysdale, P. M., Robinson, P. A., & Friston, K. J. (2007). Comparing hemodynamic models with DCM. *NeuroImage*, 38(3), 387–401. [doi:10.1016/j.neuroimage.2007.07.040](https://doi.org/10.1016/j.neuroimage.2007.07.040)
  Cited in [`fmri.vascular.readout`](fmri/vascular/readout.qvr.md).
- Zou, Q.-H., Zhu, C.-Z., Yang, Y., Zuo, X.-N., Long, X.-Y., Cao, Q.-J., Wang, Y.-F., & Zang, Y.-F. (2008). An improved approach to detection of amplitude of low-frequency fluctuation (ALFF) for resting-state fMRI: Fractional ALFF. *Journal of Neuroscience Methods*, 172(1), 137–141. [doi:10.1016/j.jneumeth.2008.04.012](https://doi.org/10.1016/j.jneumeth.2008.04.012)
  Cited in [`fmri.resting`](fmri/resting.qvr.md).

### Software

One example and one module state the conventions of SPM12, revision 7771.

- [`spm_hrf.m`](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_hrf.m): the parameters of the double-gamma response. Cited in [the SPM12 response example](fmri/examples/spm_response.qvr.md).
- [`spm_get_bf.m`](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_get_bf.m): the onset and dispersion differences. Cited in [`fmri.response`](fmri/response.qvr.md).
