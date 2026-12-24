# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- [`eeg`](src/eeg.qvr.md) exports `eeg.forward`, `eeg.montage`, and the measurement model of `electrophysiology` again.
- [`eeg.forward`](src/eeg/forward.qvr.md) defines `infinite_dipole` and `sphere_dipole`, the potential of a current dipole in an unbounded medium and on the surface of a homogeneous sphere with an insulating boundary. `InfiniteMedium`, `OriginSphere`, and `HomogeneousSphere` state the two conductors as instances of `electrophysiology.forward.PotentialConductor`, and `Electrodes` is the sensor array of a conductor, from which `electrophysiology.forward.ArrayField` builds a lead field.
- [`eeg.montage`](src/eeg/montage.qvr.md) defines `spline_kernel` and the spherical spline weights `interpolate`, `surface_laplacian`, and `current_source_density`. The three weight functions return a `MontageProblem` for a position, smoothing constant, order, or radius outside its domain.
- [`eeg.reference`](src/eeg/reference.qvr.md) defines the reference matrices `average`, `common`, and `bipolar`, and `average_basis`, the Helmert basis of the directions that the average reference retains. The signature `Reference` has the instances `Average`, `Common`, and `Bipolar`, and `rereference` applies any instance to a matrix of potentials. `common`, `bipolar`, `average_basis`, and the instances return `InvalidParameters` for labels or a rank that they refuse.

## Lineage

- Pending, unreleased. Package derivation that splits `@aaronstevenwhite.io/response_models` 0.1.0 among seven packages of this workspace, each at 0.1.0: `@quivers.dev/eeg` and `convolution`, `observation`, `chronometry`, `electrophysiology`, `meg`, `fmri`. The claim is declared with the first release of the workspace and no record exists yet, so this entry does not map the modules of `response_models` to their destinations. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
