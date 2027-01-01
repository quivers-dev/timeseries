# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- [`fmri`](src/fmri.qvr.md) re-exports `fmri.acquisition`, `fmri.glm`, `fmri.response` and `fmri.vascular`.
- [`fmri.acquisition`](src/fmri/acquisition.qvr.md) gives the volumes and the microtime bins of an `Acquisition` as grids of `clocks` on a scanner clock, and `retained` gives the acquisition that remains after volumes are discarded.
- [`fmri.response`](src/fmri/response.qvr.md) defines the `ResponseBasis` signature and three bases, each with a closed-form integral: `GammaDifference`, `GammaPerturbations` for its onset and dispersion differences, and `Linearized` for a vascular model. `Positional` gives a basis as a component family of `convolution`.
- [`fmri.resting`](src/fmri/resting.qvr.md) provides `band_amplitude`, which measures the amplitude of low-frequency fluctuations in a band and its fraction of the total.
- [`fmri.design`](src/fmri/design.qvr.md) provides the `Scaling` signature with the instances `SumScaling`, `PeakScaling`, `AreaScaling` and `NoScaling`, and `normalize` over them. `modulated`, `volterra`, `orthogonalize`, `single_trial` and `ppi_columns` construct design columns, and `efficiency` gives the efficiency of a design for a contrast.
- [`fmri.connectivity`](src/fmri/connectivity.qvr.md) provides `sem_covariance`, the program `structural_law` with its log density `sem_log_density`, `beta_series` for correlations across trials, and `regional_spectrum` for cross-spectra after vascular gain.
- [`fmri.glm`](src/fmri/glm.qvr.md) computes the `linear`, `separable` and `echoes` means. `Series` scores recorded volumes under a series noise model of `observation`, and `ConditionalSeries` scores held-out volumes under a Gaussian one.
- [`fmri.nuisance`](src/fmri/nuisance.qvr.md) constructs discrete cosine drift columns (`cosine_count`, `cosine`), head motion expansions (`motion_twelve`, `motion_twenty_four`), `spikes` columns and the `cardiac_phase`.
- [`fmri.noise`](src/fmri/noise.qvr.md) provides `ArPlusWhite`, which scores autoregressive noise with independent measurement error by the marginalized chain `ar_plus_white` and gives its one-step predictions, and `whitening`, which returns the whitening transformation for a series with known covariance.
- [`fmri.vascular`](src/fmri/vascular.qvr.md) provides `Compose`, which builds a vascular model from a coupling, a balloon and a readout, checks its parameters, states and flow, and linearizes it at rest.
- [`fmri.vascular.interfaces`](src/fmri/vascular/interfaces.qvr.md) defines the signatures `Coupling`, `Balloon`, `Readout` and `VascularModel`, the records that the parts exchange, the laws `coupling_laws`, `balloon_laws`, `readout_laws` and `model_laws`, and `simulate`, which integrates a model from rest.
- [`fmri.vascular.coupling`](src/fmri/vascular/coupling.qvr.md) provides `FlowInducing`, the coupling from neural drive to blood flow through a vasodilatory signal.
- [`fmri.vascular.balloon`](src/fmri/vascular/balloon.qvr.md) provides `Windkessel`, the balloon model of venous volume and deoxyhemoglobin.
- [`fmri.vascular.readout`](src/fmri/vascular/readout.qvr.md) provides the `BoldCoefficients` signature and the readout `Bold` over it, with the instances `ClassicReadout` and `RevisedReadout`, and the `Perfusion` readout.
- The examples build a classic vascular model and state the SPM12 response.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/parser_linking/response_models` 0.1.0 among five packages of this workspace, each at 0.1.0: `@quivers.dev/timeseries/fmri` and `convolution`, `observation`, `chronometry`, `electrophysiology`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
