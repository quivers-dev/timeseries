---
title: "Functional magnetic resonance imaging"
description: "Hemodynamic, acquisition, and noise models that turn neural activity into a BOLD series, plus the usual regression tools."
---

An analysis of fMRI data must turn a hypothesis about neural activity into a prediction about recorded volumes. Functional magnetic resonance imaging (fMRI) measures the blood oxygenation level dependent (BOLD) signal, which the models of this package describe as a delayed response of blood flow and oxygenation to neural activity. A model of the measurements thus has two parts: a model of what the neurons do, and a model of how blood flow, the scanner, and noise turn that activity into a recorded series. This package provides the second part, along with the regressions commonly used in place of an explicit neural model.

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

The [classic balloon model example](fmri/examples/classic_vascular.qvr.md) composes the vascular equations, and the [SPM12 response example](fmri/examples/spm_response.qvr.md) states the default response of that software. An example in `neurodynamics`, a package of the Process models workspace, pairs the vascular equations with the regional neural equations and priors of SPM12.
