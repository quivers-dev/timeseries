# Functional magnetic resonance imaging

The model predicts a signal at the times when a scanner measures it.
[`fmri.acquisition`](fmri/acquisition.qvr.md) defines those times, including
offsets within a volume. [`fmri.response`](fmri/response.qvr.md) defines
causal responses and their integrals for encoding both events and
intervals. [`fmri.vascular`](fmri/vascular.qvr.md) composes the state equations and readout.

```qvr
export import fmri.acquisition
export import fmri.dcm
export import fmri.glm
export import fmri.response
export import fmri.vascular
```

[`fmri.design`](fmri/design.qvr.md) provides design operations and contrast efficiency.
[`fmri.nuisance`](fmri/nuisance.qvr.md) defines cosine, motion, and marked-volume columns.

[`fmri.noise`](fmri/noise.qvr.md) scores autoregressive errors with independent measurement noise.

[`fmri.dcm`](fmri/dcm.qvr.md) gives regional neural and vascular rates with SPM12 matrix priors.

[`fmri.glm`](fmri/glm.qvr.md) composes regression means with a series likelihood and scores held-out volumes.

[`fmri.resting`](fmri/resting.qvr.md) measures band amplitude and its fraction of the positive-frequency spectrum.

[Connectivity](fmri/connectivity.qvr.md) relates regional models to trial correlations and recorded cross-spectra.
