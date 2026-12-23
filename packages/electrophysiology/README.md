# Electrophysiology

Electroencephalography (EEG) and magnetoencephalography (MEG) record different fields of the same currents, and much of the analysis of the two is shared. `electrophysiology` provides the shared part for [QVR](https://quivers.dev/reference/qvr/) programs: the linear model that relates currents to a recording, a noise model for referenced and projected data, estimates of source activity, and measures of synchronization between signals.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Once a lead field is available, an analysis has to predict a recording from source currents, score the recording against that prediction, and keep the two consistent under referencing, projection, and whitening. The package provides these operations. It does not compute lead fields, read instrument files, or estimate spectra.

Use Quivers >=0.97 with its `layers` extra and Python 3.14 or later. In a checkout, set the `electrophysiology` dependency of a local project to the path of this package before running `qvr lock`, and import `electrophysiology` in a QVR module. The [first worked example](src/electrophysiology/examples/sensor_coordinates.qvr.md) contains a runnable QVR test.

For a project that resolves the package from the registry, install Quivers and run `qvr add` from the directory that contains the project's `qvr.toml`. No version of `electrophysiology` has been published, so this route applies only once a release exists.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add electrophysiology
```

## Interface

The principal abstraction is the measurement model $Y = JFR + E$, in which $J$ holds the source currents, $F$ the lead field, $R$ the map from sensors to channels, and $E$ the noise. Time indexes the rows of $Y$ and $J$, and so maps on sensors act on the right. The following table lists the public modules with their exports and their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`electrophysiology`](src/electrophysiology.qvr.md) | re-exports `forward`, `noise`, `preprocess` | the measurement model $Y = JFR + E$ |
| [`electrophysiology.forward`](src/electrophysiology/forward.qvr.md) | `Field`, `project`, `raw_project`, `compose`, `SensorArray`, `ArrayField`, `Conductor`, `PotentialConductor`, `FieldConductor`, `Centered`, `superposition_gap`, `linear_in_moment` | projection of currents through a lead field and a channel map; the signatures of a sensor array and of a conductor, with the law that a response is linear in the dipole moment |
| [`electrophysiology.noise`](src/electrophysiology/noise.qvr.md) | `referenced_gaussian`, `coordinates`, `coordinate_law` | Gaussian densities on the directions that a projection retains |
| [`electrophysiology.preprocess`](src/electrophysiology/preprocess.qvr.md) | `apply`, `pair`, `Stage`, `Recording`, `Geometry`, `Measurement`, `Problem` | one linear map applied to data, lead field, and covariance |
| [`electrophysiology.inverse`](src/electrophysiology/inverse.qvr.md) | `posterior_mean`, `posterior_covariance`, `source_joint`, `recording_marginal`, `evidence` | source estimates under a Gaussian prior, including minimum norm; the log evidence of a recording |
| [`electrophysiology.beamformer`](src/electrophysiology/beamformer.qvr.md) | `lcmv`, `dics`, `beam`, `Scalars`, `RealScalars`, `ComplexScalars` | minimum-variance weights with unit gain over real and complex scalars |
| [`electrophysiology.connectivity`](src/electrophysiology/connectivity.qvr.md) | `plv`, `ppc`, `pli`, `wpli`, `PairMeasure`, `PhaseLocking`, `PairwiseConsistency`, `LagIndex`, `WeightedLagIndex` | phase locking, pairwise phase consistency, and phase lag indices |
| [`electrophysiology.frames`](src/electrophysiology/frames.qvr.md) | `Frame`, `Rigid`, `apply`, `invert`, `compose` | rigid transformations between device, head, and anatomical frames |

No exported function has an effect. The type checker establishes that array shapes agree and, in `frames`, that composed transformations share a frame. Failures are reported in a result value whose error is a constructor of `preprocess.Problem`. `pair` and `apply` return `MismatchedHistory` or `MissingStageIdentity`. `referenced_gaussian` returns `InvalidParameters` for a scale that is not positive and finite or a basis that is not orthonormal, and the four measures of `connectivity` return it where they are undefined, for instance `ppc` with fewer than two epochs.

The functions of `forward`, `inverse`, `beamformer`, and `frames` do not check their preconditions, such as an invertible covariance or an orthogonal rotation, and each module page states the ones that apply.

The client chooses the lead field and the sensor map, the basis of retained directions, the prior and noise covariances, any regularization of a covariance, and the names and digests that identify preprocessing steps.

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg) and [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg) compute lead fields and sensor maps for the two instruments. [`observation`](https://github.com/quivers-dev/timeseries/tree/main/packages/observation) provides models of noise that is correlated over time, and [`convolution`](https://github.com/quivers-dev/timeseries/tree/main/packages/convolution) relates the currents to events in an experiment.

## Examples

- [Reading one contrast of two sensors](src/electrophysiology/examples/sensor_coordinates.qvr.md) reads one linear combination of the channels with `coordinates`. A one-column matrix with entries 1 and -1 subtracts the second channel from the first, so the row (5, 2) gives the coordinate 3.

## Checks

Run `qvr ci source --member electrophysiology` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` run from the package directory runs the literate checks.

The checks are worked fixtures and nine properties. The fixtures of `forward`, `frames`, `preprocess` and the example compare exactly, and those of `noise`, `inverse`, `beamformer` and `connectivity` compare with hand-computed values to within $10^{-12}$. Fixtures also check the refusals of `preprocess`, `noise` and `connectivity`, and that `linear_in_moment` fails for an array whose response is quadratic in the moment.

The property in `forward` checks staged projection exactly on 50 drawn cases, and the property in `preprocess` checks the composition of two stages on 50 drawn cases to a relative tolerance of $10^{-12}$. The property in `noise` checks on 60 drawn rotations that two orthonormal bases of the same directions give the same score. In `inverse`, one property compares the posterior with its information form on 50 drawn cases, and another checks on 40 that the joint density over the posterior density is the evidence. Two properties in `beamformer` check unit gain and least output variance for real and for complex scalars, on 40 and 30 drawn cases. The property in `connectivity` checks on 40 drawn cases that each measure ignores the order of the epochs and of the two signals and is one for a coupling with no spread, and the property in `frames` checks composition and inversion at 36 listed assignments.

`python -m pytest -q checks`, run from the package directory, runs a host check, `checks/test_reference_values.py`. It recomputes with the Python standard library the referenced score of the `noise` fixture and the four phase measures of the first `connectivity` fixture. The check holds its own copies of the expected values and does not read them from the pages.

## Versions

The manifest gives version 0.1.0 and requires Quivers >=0.97. No version of the package has been published. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
