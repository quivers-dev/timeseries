# fMRI

Functional magnetic resonance imaging (fMRI) measures neural activity through its effect on blood oxygenation, which is delayed, spread over several seconds, and mixed with noise that is correlated over time. `fmri` provides models of that process in [QVR](https://quivers.dev/reference/qvr/) programs, from standard response functions and regressions to differential equations for blood flow, so that a hypothesis about neural activity can be scored against recorded volumes.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` checks the package's examples.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add fmri
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`fmri`](fmri.qvr.md) | re-exports `acquisition`, `glm`, `response`, `vascular` | |
| [`fmri.acquisition`](fmri/acquisition.qvr.md) | `Acquisition`, `volume_times`, `unit_times`, `microtime_grid` | measurement times $t_0 + j T_R + \delta_u$ |
| [`fmri.response`](fmri/response.qvr.md) | `GammaDifference`, `GammaPerturbations`, `Linearized` | response functions with closed-form integrals |
| [`fmri.glm`](fmri/glm.qvr.md) | `linear`, `separable`, `echoes`, `Series`, `ConditionalSeries` | regression means, masked likelihoods, and conditional scores of held-out volumes |
| [`fmri.design`](fmri/design.qvr.md) | `normalize`, `orthogonalize`, `single_trial`, `ppi_columns`, `efficiency` | design columns; efficiency $1/c^{\mathsf T}(X^{\mathsf T}V^{-1}X)^{-1}c$ |
| [`fmri.nuisance`](fmri/nuisance.qvr.md) | `cosine`, `motion_twenty_four`, `spikes`, `cardiac_phase` | discrete cosine drift; motion expansions |
| [`fmri.noise`](fmri/noise.qvr.md) | `ArPlusWhite`, `whitening` | autoregressive plus white noise as an ARMA(1,1) process |
| [`fmri.connectivity`](fmri/connectivity.qvr.md) | `sem_covariance`, `beta_series`, `regional_spectrum` | structural equations, trial correlations, and cross-spectra |
| [`fmri.resting`](fmri/resting.qvr.md) | `band_amplitude` | amplitude of low-frequency fluctuations |
| [`fmri.vascular`](fmri/vascular.qvr.md) | `Compose` | composition and linearization of vascular models |
| [`fmri.vascular.interfaces`](fmri/vascular/interfaces.qvr.md) | `Coupling`, `Balloon`, `Readout`, `VascularModel` | what each part of a vascular model provides |
| [`fmri.vascular.coupling`](fmri/vascular/coupling.qvr.md) | `FlowInducing` | from neural drive to blood flow |
| [`fmri.vascular.balloon`](fmri/vascular/balloon.qvr.md) | `Windkessel` | the balloon model of venous volume and deoxyhemoglobin |
| [`fmri.vascular.readout`](fmri/vascular/readout.qvr.md) | `ClassicReadout`, `RevisedReadout`, `Perfusion` | BOLD and perfusion signals |

## Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted signals from events and response functions, [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the noise models, and [`neurodynamics`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/neurodynamics) provides models of neural activity.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
