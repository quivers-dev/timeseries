# fMRI

Functional magnetic resonance imaging (fMRI) measures neural activity through its effect on blood oxygenation, which is delayed, spread over several seconds, and mixed with noise that is correlated over time. `fmri` provides models of that process in [QVR](https://quivers.dev/reference/qvr/) programs, from standard response functions and regressions to differential equations for blood flow, so that a hypothesis about neural activity can be scored against recorded volumes.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` checks the package's examples.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `fmri` dependency to the path of this package before running `qvr lock`. Import `fmri` in a QVR module. The [first worked example](src/fmri/examples/classic_vascular.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`fmri`](src/fmri.qvr.md) | re-exports `acquisition`, `glm`, `response`, `vascular` | |
| [`fmri.acquisition`](src/fmri/acquisition.qvr.md) | `Acquisition`, `volume_times`, `unit_times`, `microtime_grid` | measurement times $t_0 + j T_R + \delta_u$ |
| [`fmri.response`](src/fmri/response.qvr.md) | `GammaDifference`, `GammaPerturbations`, `Linearized` | response functions with closed-form integrals |
| [`fmri.glm`](src/fmri/glm.qvr.md) | `linear`, `separable`, `echoes`, `Series`, `ConditionalSeries` | regression means, masked likelihoods, and conditional scores of held-out volumes |
| [`fmri.design`](src/fmri/design.qvr.md) | `normalize`, `orthogonalize`, `single_trial`, `ppi_columns`, `efficiency` | design columns; efficiency $1/c^{\mathsf T}(X^{\mathsf T}V^{-1}X)^{-1}c$ |
| [`fmri.nuisance`](src/fmri/nuisance.qvr.md) | `cosine`, `motion_twenty_four`, `spikes`, `cardiac_phase` | discrete cosine drift; motion expansions |
| [`fmri.noise`](src/fmri/noise.qvr.md) | `ArPlusWhite`, `whitening` | autoregressive plus white noise as an ARMA(1,1) process |
| [`fmri.connectivity`](src/fmri/connectivity.qvr.md) | `sem_covariance`, `beta_series`, `regional_spectrum` | structural equations, trial correlations, and cross-spectra |
| [`fmri.resting`](src/fmri/resting.qvr.md) | `band_amplitude` | amplitude of low-frequency fluctuations |
| [`fmri.vascular`](src/fmri/vascular.qvr.md) | `Compose` | composition and linearization of vascular models |
| [`fmri.vascular.interfaces`](src/fmri/vascular/interfaces.qvr.md) | `Coupling`, `Balloon`, `Readout`, `VascularModel` | what each part of a vascular model provides |
| [`fmri.vascular.coupling`](src/fmri/vascular/coupling.qvr.md) | `FlowInducing` | from neural drive to blood flow |
| [`fmri.vascular.balloon`](src/fmri/vascular/balloon.qvr.md) | `Windkessel` | the balloon model of venous volume and deoxyhemoglobin |
| [`fmri.vascular.readout`](src/fmri/vascular/readout.qvr.md) | `ClassicReadout`, `RevisedReadout`, `Perfusion` | BOLD and perfusion signals |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add fmri
```

### Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted signals from events and response functions, [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the noise models, and [`neurodynamics`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/neurodynamics) provides models of neural activity.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [A classic vascular response](src/fmri/examples/classic_vascular.qvr.md) Assembles the Friston balloon model from vascular parts, checks its resting and steady states, and derives its linear response function.
- [The SPM12 response](src/fmri/examples/spm_response.qvr.md) Sets the SPM12 double-gamma parameters and checks the response, its integral, and its onset and dispersion columns.

## Checks

Run `qvr ci source --member fmri` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
