# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-30

### Added

- [`meg`](src/meg.qvr.md) re-exports `meg.coils`, `meg.forward`, `meg.sss`, and the measurement model of `electrophysiology`.
- [`meg.coils`](src/meg/coils.qvr.md) defines `Coil`, a sensor given by points, normals, and weights, and `respond`, its response to a field. `point` constructs a coil of one point with a gain, and `difference` constructs a two-point gradiometer and returns `InvalidParameters` for a separation that is zero or not finite.
- [`meg.forward`](src/meg/forward.qvr.md) defines `infinite_dipole` and `sphere_dipole`, the magnetic field of a current dipole in an unbounded medium and outside a spherically symmetric conductor. `InfiniteMedium` and `OriginSphere` are the two conductors as instances of `electrophysiology.forward.FieldConductor`, and `Sphere` is the sphere with a center. `Coils` is the sensor array of a conductor, from which `electrophysiology.forward.ArrayField` builds a lead field.
- [`meg.sss`](src/meg/sss.qvr.md) defines `sss`, the joint fit of an internal and an external harmonic basis, with `reconstruct`, `internal_operator`, and `reconstruct_at`, and `tsss`, which selects the waveforms that an internal reconstruction shares with a reference, with `reject_shared` and `temporal_rank`. `sss` and `tsss` return a `SeparationProblem` for an empty axis, a cutoff outside its range, or a nonfinite input, and `sss` also for a rank-deficient fit. The signature `Projector` has the instances `ObliqueProjection` and `SharedRejection`, and `projection_gap` measures how far an operator of either is from idempotent.

## Lineage

- The package has no source package. The pending factored derivation of the workspace lists `meg` among its members with no source package. The [workspace changelog](https://github.com/quivers-dev/timeseries/blob/v0.1.0/CHANGELOG.md#lineage) lists the related claims.
