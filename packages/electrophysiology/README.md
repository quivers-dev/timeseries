# Electrophysiology

Electroencephalography (EEG) and magnetoencephalography (MEG) record different fields of the same currents, and much of the analysis of the two is shared. `electrophysiology` provides the shared part in [QVR](https://quivers.dev/reference/qvr/) programs: the linear model that relates currents to a recording, noise models for referenced and projected data, estimates of source activity, and measures of synchronization between signals.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `electrophysiology` dependency to the path of this package before running `qvr lock`. Import `electrophysiology` in a QVR module. The [first worked example](src/electrophysiology/examples/sensor_coordinates.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`electrophysiology`](src/electrophysiology.qvr.md) | re-exports `forward`, `noise`, `preprocess` | the measurement model $Y = JFR + E$ |
| [`electrophysiology.forward`](src/electrophysiology/forward.qvr.md) | `Field`, `project`, `raw_project`, `compose` | projection of currents through a lead field and a channel map |
| [`electrophysiology.noise`](src/electrophysiology/noise.qvr.md) | `referenced_gaussian`, `coordinates` | Gaussian densities on the directions that a projection retains |
| [`electrophysiology.preprocess`](src/electrophysiology/preprocess.qvr.md) | `apply`, `pair`, `Stage`, `Recording`, `Geometry` | one linear map applied to data, lead field, and covariance |
| [`electrophysiology.inverse`](src/electrophysiology/inverse.qvr.md) | `posterior_mean`, `posterior_covariance` | source estimates under a Gaussian prior, including minimum norm |
| [`electrophysiology.beamformer`](src/electrophysiology/beamformer.qvr.md) | `lcmv`, `dics` | minimum-variance weights with unit gain |
| [`electrophysiology.connectivity`](src/electrophysiology/connectivity.qvr.md) | `plv`, `ppc`, `pli`, `wpli` | phase locking, pairwise phase consistency, and phase lag indices |
| [`electrophysiology.frames`](src/electrophysiology/frames.qvr.md) | `Rigid`, `apply`, `invert`, `compose` | rigid transformations between device, head, and anatomical frames |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add electrophysiology
```

### Related packages

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg) and [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg) compute lead fields and sensor maps for the two instruments. [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides models of noise that is correlated over time, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) relates the currents to events in an experiment.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Reading one contrast of two sensors](src/electrophysiology/examples/sensor_coordinates.qvr.md) The linear contrast subtracts the second channel from the first. The input row contains five and two, so the contrast is three.

## Checks

Run `qvr ci source --member electrophysiology` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
