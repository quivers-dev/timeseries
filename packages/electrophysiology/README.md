# Electrophysiology

Electroencephalography (EEG) and magnetoencephalography (MEG) record different fields of the same currents, and much of the analysis of the two is shared. `electrophysiology` provides the shared part for [QVR](https://quivers.dev/reference/qvr/) programs: the linear model that relates currents to a recording, a noise model for referenced and projected data, estimates of source activity, and measures of synchronization between signals.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

The package answers a question that arises once a lead field is available: how to predict a recording from source currents, score the recording against that prediction, and keep the two consistent under referencing, projection, and whitening. It does not compute lead fields, read instrument files, or estimate spectra.

Use Quivers >=0.97 with its `layers` extra. In a local project, set the `electrophysiology` dependency to the path of this package before running `qvr lock`, and import `electrophysiology` in a QVR module. The [first worked example](src/electrophysiology/examples/sensor_coordinates.qvr.md) contains a runnable QVR test.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add electrophysiology
```

## Interface

The principal abstraction is the measurement model $Y = JFR + E$, in which $J$ holds the source currents, $F$ the lead field, $R$ the map from sensors to channels, and $E$ the noise. Time indexes the rows of $Y$ and $J$, so maps on sensors act on the right. The following table lists the public modules with their exports and their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`electrophysiology`](src/electrophysiology.qvr.md) | re-exports `forward`, `noise`, `preprocess` | the measurement model $Y = JFR + E$ |
| [`electrophysiology.forward`](src/electrophysiology/forward.qvr.md) | `Field`, `project`, `raw_project`, `compose`, `SensorArray`, `ArrayField`, `Conductor`, `PotentialConductor`, `FieldConductor`, `Centered`, `superposition_gap`, `linear_in_moment` | projection of currents through a lead field and a channel map |
| [`electrophysiology.noise`](src/electrophysiology/noise.qvr.md) | `referenced_gaussian`, `coordinates` | Gaussian densities on the directions that a projection retains |
| [`electrophysiology.preprocess`](src/electrophysiology/preprocess.qvr.md) | `apply`, `pair`, `Stage`, `Recording`, `Geometry`, `Measurement`, `Problem` | one linear map applied to data, lead field, and covariance |
| [`electrophysiology.inverse`](src/electrophysiology/inverse.qvr.md) | `posterior_mean`, `posterior_covariance` | source estimates under a Gaussian prior, including minimum norm |
| [`electrophysiology.beamformer`](src/electrophysiology/beamformer.qvr.md) | `lcmv`, `dics` | minimum-variance weights with unit gain |
| [`electrophysiology.connectivity`](src/electrophysiology/connectivity.qvr.md) | `plv`, `ppc`, `pli`, `wpli` | phase locking, pairwise phase consistency, and phase lag indices |
| [`electrophysiology.frames`](src/electrophysiology/frames.qvr.md) | `Frame`, `Rigid`, `apply`, `invert`, `compose` | rigid transformations between device, head, and anatomical frames |

Every exported function is pure. The type checker establishes that array shapes agree and, in `frames`, that composed transformations share a frame. The only reported failures are those of `preprocess`, whose `pair` and `apply` return `MismatchedHistory` or `MissingStageIdentity` in a result value. The numerical functions do not check their preconditions, such as an orthonormal basis, a positive scale, an invertible covariance, or at least two epochs, and each module page states the ones that apply.

The client chooses the lead field and the sensor map, the basis of retained directions, the prior and noise covariances, any regularization of a covariance, and the names and digests that identify preprocessing steps.

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg) and [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg) compute lead fields and sensor maps for the two instruments. [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides models of noise that is correlated over time, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) relates the currents to events in an experiment.

## Examples

- [Reading one contrast of two sensors](src/electrophysiology/examples/sensor_coordinates.qvr.md) reads one linear combination of the channels with `coordinates`. A one-column matrix with entries 1 and -1 subtracts the second channel from the first, so the row (5, 2) gives the coordinate 3.

## Checks

Run `qvr ci source --member electrophysiology` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` run from the package directory runs the literate checks.

The checks are worked fixtures and four properties. The fixtures of `forward`, `frames`, `preprocess` and the example compare exactly, and those of `noise`, `inverse`, `beamformer` and `connectivity` compare with hand-computed values to within $10^{-12}$. The property in `forward` checks staged projection exactly on 50 drawn arrays, and the property in `preprocess` checks the composition of two stages on 50 drawn arrays to a relative tolerance of $10^{-12}$. The property in `noise` checks on 60 drawn rotations that two orthonormal bases of the same directions give the same score, and the property in `inverse` compares the posterior with its information form on 50 drawn cases. No check compares a result with an independent numerical implementation.

## Versions

The manifest identifies version 0.1.0 and requires Quivers >=0.97. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
