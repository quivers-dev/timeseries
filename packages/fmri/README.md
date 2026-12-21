# fMRI

Functional magnetic resonance imaging (fMRI) measures neural activity through its effect on blood oxygenation, which is delayed, spread over several seconds, and mixed with noise that is correlated over time. `fmri` provides models of that process for [QVR](https://quivers.dev/reference/qvr/) programs, from standard response functions and regressions to differential equations for blood flow, so that a hypothesis about neural activity can be scored against recorded volumes.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests written beside the definitions.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `fmri` dependency to the path of this package before running `qvr lock`, and then import `fmri` in a QVR module. The package depends on its siblings `convolution` and `observation`. The [first worked example](src/fmri/examples/classic_vascular.qvr.md) contains runnable QVR tests.

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`. The two commands below do this.

```sh
python -m pip install 'quivers[layers]>=0.91'
qvr add fmri
```

## Interface

The package has three kinds of abstraction. A `ResponseBasis` gives one or more response functions together with their integrals, so that a stimulus can be convolved exactly at the measurement times. A vascular model is composed by `Compose` from a coupling, a balloon, and a readout, and it can be integrated as differential equations or linearized into a `ResponseBasis`. `Series` and `ConditionalSeries` combine a regression mean with a noise model from `observation` and score recorded or held-out volumes.

The client chooses the acquisition times, the response basis and its parameters, the columns of the design, and the noise model. All functions are pure. Those that can fail on their arguments return a `Result` or an `Option` whose error cases are listed in the defining module, and the remaining ones are total on arrays of the stated shape. The type checker establishes the shapes of designs, coefficients, and series. The numerical claims are checked by tests at particular values, as each module states.

The table below lists every public module with its principal exports and the mathematical content it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`fmri`](src/fmri.qvr.md) | re-exports `acquisition`, `glm`, `response`, `vascular` | |
| [`fmri.acquisition`](src/fmri/acquisition.qvr.md) | `Acquisition`, `volume_times`, `unit_times`, `microtime_grid`, `retained` | measurement times $t_0 + j T_R + \delta_u$ |
| [`fmri.response`](src/fmri/response.qvr.md) | `ResponseBasis`, `GammaDifference`, `GammaPerturbations`, `Linearized` | response functions with closed-form integrals |
| [`fmri.glm`](src/fmri/glm.qvr.md) | `linear`, `separable`, `echoes`, `Series`, `ConditionalSeries` | regression means, masked likelihoods, and conditional scores of held-out volumes |
| [`fmri.design`](src/fmri/design.qvr.md) | `normalize`, `modulated`, `volterra`, `orthogonalize`, `single_trial`, `ppi_columns`, `efficiency` | design columns; efficiency $1/c^{\mathsf T}(X^{\mathsf T}V^{-1}X)^{-1}c$ |
| [`fmri.nuisance`](src/fmri/nuisance.qvr.md) | `cosine_count`, `cosine`, `motion_twelve`, `motion_twenty_four`, `spikes`, `cardiac_phase` | discrete cosine drift; motion expansions |
| [`fmri.noise`](src/fmri/noise.qvr.md) | `ArPlusWhite`, `whitening` | autoregressive plus white noise as an ARMA(1,1) process |
| [`fmri.connectivity`](src/fmri/connectivity.qvr.md) | `sem_covariance`, `beta_series`, `regional_spectrum` | structural equations, trial correlations, and cross-spectra |
| [`fmri.resting`](src/fmri/resting.qvr.md) | `band_amplitude` | amplitude of low-frequency fluctuations |
| [`fmri.vascular`](src/fmri/vascular.qvr.md) | `Compose` | composition and linearization of vascular models |
| [`fmri.vascular.interfaces`](src/fmri/vascular/interfaces.qvr.md) | `Coupling`, `Balloon`, `Readout`, `VascularModel` | what each part of a vascular model provides |
| [`fmri.vascular.coupling`](src/fmri/vascular/coupling.qvr.md) | `FlowInducing` | from neural drive to blood flow |
| [`fmri.vascular.balloon`](src/fmri/vascular/balloon.qvr.md) | `Windkessel` | the balloon model of venous volume and deoxyhemoglobin |
| [`fmri.vascular.readout`](src/fmri/vascular/readout.qvr.md) | `ClassicReadout`, `RevisedReadout`, `Perfusion` | BOLD and perfusion signals |

The package does not read scanner or BIDS files, preprocess images, or fit models. It supplies the means and likelihoods that a fitting procedure evaluates.

### Related packages

[`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) computes predicted signals from events and response functions, [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides the noise models, and [`neurodynamics`](https://github.com/aaronstevenwhite/process-models/tree/main/packages/neurodynamics) provides models of neural activity.

[MIT license](LICENSE) · [References](src/fmri.qvr.md#package-references) · [Changelog](CHANGELOG.md)

## Examples

- [A classic vascular response](src/fmri/examples/classic_vascular.qvr.md) asks what response the balloon model of Friston et al. gives when it is assembled from the vascular parts. Its tests check the resting and steady states and the linear response function derived from the model.
- [The SPM12 response](src/fmri/examples/spm_response.qvr.md) asks how the default response of SPM12 is stated as parameters of `GammaDifference`. Its tests check that the response, its integral, and its onset and dispersion columns agree with the closed-form double-gamma function at a lag of five seconds.

## Checks

Run `qvr ci source --member fmri` at the workspace root to stage the sibling dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests in every literate module and example.

The tests establish agreement at the particular values they name, in `float64`. Outside the vascular modules and the classic vascular example, which state their own tolerances, quantities with a closed form are compared at an absolute tolerance of $10^{-12}$, and the comparison of the perturbation integrals with their values by central differences uses $10^{-8}$. The one property, in `fmri.response`, compares the Erlang integral with the incomplete gamma function over 60 generated lags.

## Versions

The manifest identifies version 0.1.0 and requires Quivers >=0.91. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) gives the copyright notice, which names Julian Grove and Aaron Steven White.
