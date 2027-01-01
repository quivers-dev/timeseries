# fMRI

Functional magnetic resonance imaging (fMRI) measures neural activity through its effect on blood oxygenation, which is delayed, spread over several seconds, and mixed with noise that is correlated over time. `fmri` provides models of that process for [QVR](https://quivers.dev/reference/qvr/) programs, from standard response functions and regressions to differential equations for blood flow, so that a hypothesis about neural activity can be scored against recorded volumes.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests written beside the definitions.

## Getting started

Use Quivers >=0.100 with its `layers` extra. In a local project, set the `fmri` dependency to the path of this package before running `qvr lock`, and then import `fmri` in a QVR module. The package depends on its siblings `clocks`, `convolution` and `observation`. The [first worked example](src/fmri/examples/classic_vascular.qvr.md) contains runnable QVR tests.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`. The two commands below do this.

```sh
python -m pip install 'quivers[layers]>=0.100'
qvr add timeseries/fmri
```

## Interface

The package has three kinds of abstraction. A `ResponseBasis` gives one or more response functions together with their integrals, so that a stimulus can be convolved exactly at the measurement times. A vascular model is composed by `Compose` from a coupling, a balloon, and a readout, and it can be integrated as differential equations or linearized into a `ResponseBasis`. `Series` and `ConditionalSeries` combine a regression mean with a noise model from `observation` and score recorded or held-out volumes.

The client chooses the acquisition times, the response basis and its parameters, the columns of the design, and the noise model. The only exported function with an effect is `ArPlusWhite.law`, which scores. `ar_plus_white`, `structural_law` and the `response_law` of `Series` are programs, and the log densities beside them return their weights as numbers. The functions that can fail on their arguments return a `Result` or an `Option` whose error cases are listed in the defining module, and the remaining ones are total on arrays of the stated shape.

The type checker establishes the shapes of designs, coefficients, and series. The numerical claims are checked by tests at particular values and by properties over generated or enumerated arguments, as each module states.

The table below lists every public module with its principal exports and the mathematical content it implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`fmri`](src/fmri.qvr.md) | re-exports `acquisition`, `glm`, `response`, `vascular` | |
| [`fmri.acquisition`](src/fmri/acquisition.qvr.md) | `Acquisition`, `volumes`, `microtime`, `retained` | volume and microtime grids of `clocks.grids` on a scanner clock |
| [`fmri.response`](src/fmri/response.qvr.md) | `ResponseBasis`, `GammaDifference`, `GammaPerturbations`, `Linearized`, `Positional` | response functions with closed-form integrals, and their view as a component family of `convolution` |
| [`fmri.glm`](src/fmri/glm.qvr.md) | `linear`, `separable`, `echoes`, `Series`, `ConditionalSeries` | regression means, masked likelihoods, and conditional scores of held-out volumes |
| [`fmri.design`](src/fmri/design.qvr.md) | `DesignProblem`, `Scaling`, `SumScaling`, `PeakScaling`, `AreaScaling`, `NoScaling`, `normalize`, `modulated`, `volterra`, `orthogonalize`, `single_trial`, `ppi_columns`, `efficiency` | scalings of a response column and design columns; efficiency $1/c^{\mathsf T}(X^{\mathsf T}V^{-1}X)^{-1}c$ |
| [`fmri.nuisance`](src/fmri/nuisance.qvr.md) | `cosine_count`, `cosine`, `motion_twelve`, `motion_twenty_four`, `spikes`, `cardiac_phase` | discrete cosine drift; motion expansions |
| [`fmri.noise`](src/fmri/noise.qvr.md) | `ar_plus_white`, `ArPlusWhite`, `whitening` | autoregressive plus white noise as a marginalized Gaussian chain; whitening by a Cholesky factor |
| [`fmri.connectivity`](src/fmri/connectivity.qvr.md) | `sem_covariance`, `structural_law`, `sem_log_density`, `beta_series`, `regional_spectrum` | structural equations, trial correlations, and cross-spectra |
| [`fmri.resting`](src/fmri/resting.qvr.md) | `BandProblem`, `BandAmplitude`, `band_amplitude` | amplitude of low-frequency fluctuations |
| [`fmri.vascular`](src/fmri/vascular.qvr.md) | `Compose` | composition and linearization of vascular models |
| [`fmri.vascular.interfaces`](src/fmri/vascular/interfaces.qvr.md) | `Baseline`, `VenousState`, `VascularProblem`, `Coupling`, `Balloon`, `Readout`, `VascularModel`, `coupling_laws`, `balloon_laws`, `readout_laws`, `model_laws`, `simulate` | what each part of a vascular model provides, the laws that each part owes, and integration of a model from rest |
| [`fmri.vascular.coupling`](src/fmri/vascular/coupling.qvr.md) | `FlowInducing` | from neural drive to blood flow |
| [`fmri.vascular.balloon`](src/fmri/vascular/balloon.qvr.md) | `Windkessel` | the balloon model of venous volume and deoxyhemoglobin |
| [`fmri.vascular.readout`](src/fmri/vascular/readout.qvr.md) | `Coefficients`, `BoldCoefficients`, `Bold`, `ClassicCoefficients`, `RevisedCoefficients`, `ClassicReadout`, `RevisedReadout`, `Perfusion` | BOLD and perfusion signals |

The package does not read scanner or BIDS files, preprocess images, or fit models. It supplies the means and likelihoods that a fitting procedure evaluates.

[`convolution`](../convolution/README.md) computes predicted signals from events and response functions, [`observation`](../observation/README.md) provides the noise models, and `neurodynamics`, in the Process models workspace, provides models of neural activity.

## Examples

- [A classic vascular response](src/fmri/examples/classic_vascular.qvr.md) assembles the balloon model of [Friston et al. (2000)](https://doi.org/10.1006/nimg.2000.0630) from the vascular parts and derives its response. Its tests check the resting and steady states and the linear response function derived from the model.
- [The SPM12 response](src/fmri/examples/spm_response.qvr.md) states the default response of SPM12 as parameters of `GammaDifference`. Its tests check the response, its integral, and its onset and dispersion columns against the closed-form double-gamma function and against values that a host check computes, at lags of 5 and 32 seconds.

## Checks

Run `qvr ci source --member fmri` at the workspace root to stage the sibling dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the tests in every literate module and example.

The tests establish agreement at the particular values they name, most of them in `float64` and a few in exact arithmetic. Outside the vascular modules and the classic vascular example, which state their own tolerances, quantities with a closed form are compared at an absolute tolerance of $10^{-12}$, and the comparison of the perturbation integrals with their values by central differences uses $10^{-8}$.

Fourteen properties run over generated or enumerated arguments, the generated ones on 30 to 60 cases each. They evaluate the laws of a lag basis at the two gamma bases and at the classic response, the laws of a scaling at its four instances, and the laws of the vascular parts at every coupling, balloon and readout and at the classic model. They also compare the weights of the noise chain, the regression program and the structural-equation program with densities computed by another route.

Two host checks compute the values that the examples compare against. `checks/test_response_values.py` computes the values of the SPM12 example with the Python standard library, and `checks/test_vascular_gain.py` derives the steady gain of the classic vascular example in closed form and its response at 5 seconds from a matrix exponential, with NumPy and SciPy. A third, `checks/test_simulation_layout.py`, reads a path that `simulate` returns by position, which fixes the order in which its times and components are stored. Run `python -m pytest -q checks` in this package directory for all three. These checks support the claims for the tested values and the generated cases only.

## Versions

The manifest identifies version 0.1.0 and requires Quivers >=0.100. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) gives the copyright notice, which names Aaron Steven White.
