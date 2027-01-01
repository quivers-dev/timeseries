# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- [`electrophysiology`](src/electrophysiology.qvr.md) re-exports `electrophysiology.forward`, `electrophysiology.noise`, and `electrophysiology.preprocess`, which together state the measurement model of a recording as source currents projected through a lead field and a map from sensors to channels, with added noise.
- [`electrophysiology.forward`](src/electrophysiology/forward.qvr.md) defines `Field`, which pairs a lead field with a map from sensors to channels. `project` and `raw_project` predict a recording from source currents with and without that map, and `compose` multiplies successive sensor maps. The signatures `SensorArray` and `Conductor`, with `PotentialConductor` and `FieldConductor`, describe sensor arrays and head models. `ArrayField` builds a lead field from any array, `Centered` moves a conductor to a given center, and `superposition_gap` and `linear_in_moment` measure and test the linearity of an array's response in the dipole moment.
- [`electrophysiology.noise`](src/electrophysiology/noise.qvr.md) defines `coordinates`, which reads a recording in a basis of retained directions, and `referenced_gaussian`, which returns the Gaussian log density of a referenced or projected recording on those directions as the weight of the program `coordinate_law`. `referenced_gaussian` returns `InvalidParameters` for a scale that is not positive and finite or a basis that is not orthonormal.
- [`electrophysiology.frames`](src/electrophysiology/frames.qvr.md) defines `Rigid`, a rigid transformation typed by its source and target among the frames `Device`, `Head`, and `MRI`, with `apply`, `invert`, and `compose`.
- [`electrophysiology.inverse`](src/electrophysiology/inverse.qvr.md) defines `posterior_mean` and `posterior_covariance`, the Gaussian posterior of source currents given one sample of the channels. The programs `source_joint` and `recording_marginal` state the model and its marginal, and `evidence` returns the log evidence of a recording.
- [`electrophysiology.preprocess`](src/electrophysiology/preprocess.qvr.md) defines `apply`, which applies one linear step to a recording, its lead field, and its noise covariance together, and `pair`, which joins a `Recording` and a `Geometry` into a `Measurement` when their histories of `Stage` values agree. On failure `pair` returns `MismatchedHistory`, and `apply` returns that error or `MissingStageIdentity`. `Problem` has a third constructor, `InvalidParameters`, which `electrophysiology.noise` and `electrophysiology.connectivity` return for an argument that they refuse.
- [`electrophysiology.beamformer`](src/electrophysiology/beamformer.qvr.md) defines `lcmv` and `dics`, the unit-gain weights of the LCMV and DICS beamformers. Both are `beam` over an instance of the signature `Scalars`, which is `RealScalars` or `ComplexScalars`.
- [`electrophysiology.connectivity`](src/electrophysiology/connectivity.qvr.md) defines `plv`, `ppc`, `pli`, and `wpli`, the phase locking value, the pairwise phase consistency, and the phase lag index with its weighted form, computed across epochs. Each calls an instance of the signature `PairMeasure` and returns `InvalidParameters` where its measure is undefined.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/parser_linking/response_models` 0.1.0 among five packages of this workspace, each at 0.1.0: `@quivers.dev/timeseries/electrophysiology` and `convolution`, `observation`, `chronometry`, `fmri`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
