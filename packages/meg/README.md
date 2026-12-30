# MEG

A magnetoencephalogram (MEG) records the magnetic field that currents in the brain produce outside the head. `meg` provides the parts of a measurement model that are specific to magnetic sensors in [QVR](https://quivers.dev/reference/qvr/) programs: (i) the field of a current dipole in two conductors with closed-form solutions; (ii) the responses of magnetometers and gradiometers to a field; and (iii) the separation of brain activity from interference by signal-space separation.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties written beside its definitions.

## Getting started

A model of an MEG recording needs the magnetic field that a current in the brain produces outside the head, the response of each sensor to that field, and a way to set aside the much larger field of the surroundings. The package provides the field for two conductors with closed-form solutions, the responses of coils as weighted sums over points, and signal-space separation for harmonic bases that the client supplies. It does not read instrument files, construct harmonic bases, or calibrate sensors.

Use Quivers >=0.99 with its `layers` extra and Python 3.14 or later. In a checkout, set the `meg` dependency of a local project to the path of this package and then run `qvr lock`. Import `meg` in a QVR module to obtain all three submodules and the shared measurement model. The [first worked example](src/meg/examples/coil_response.qvr.md) is a runnable QVR test that evaluates the response of a point coil.

For a project that resolves the package from the registry, install Quivers and run `qvr add` from the directory that contains the project's `qvr.toml`. No version of `meg` has been published, and so this route applies only once a release exists.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add meg
```

## Interface

A sensor is a `Coil`, that is, a set of points, normals, and weights, and its response to a field is a weighted sum of normal components. A lead field has a row for each source and a column for each sensor, and a recording has a row for each time and a column for each sensor. No exported definition has an effect.

The client chooses the conductor model, the constant $\mu_0/4\pi$ and thus the units, the integration points of each coil, the harmonic bases given to the separation, and its rank and correlation cutoffs. The package does not construct the harmonic bases or calibrate sensors.

The forward functions and the coil functions `respond` and `point` do not validate their arguments, and the module pages state their preconditions beside each definition. `difference` returns `InvalidParameters`, a constructor of the `Problem` type of `electrophysiology.preprocess`, for a separation that is zero or not finite. The separation functions `sss` and `tsss` return a `Result` whose error is a `SeparationProblem`, for an empty axis, a cutoff outside its range, a nonfinite input, or, from `sss`, a pair of bases whose joint fit is rank deficient.

The following table lists the public modules, their exports, and the mathematics that each one implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`meg`](src/meg.qvr.md) | re-exports the modules below and `electrophysiology` | the measurement model for magnetic sensors |
| [`meg.coils`](src/meg/coils.qvr.md) | `Coil`, `respond`, `point`, `difference` | sensors as weighted sums of normal field components |
| [`meg.forward`](src/meg/forward.qvr.md) | `infinite_dipole`, `sphere_dipole`, `InfiniteMedium`, `OriginSphere`, `Sphere`, `Coils` | dipole fields in an unbounded medium and outside a spherically symmetric conductor |
| [`meg.sss`](src/meg/sss.qvr.md) | `sss`, `internal_operator`, `reconstruct`, `reconstruct_at`, `tsss`, `temporal_rank`, `reject_shared`, the types `Spatial`, `Split`, `Temporal`, `SeparationProblem`, and the signature `Projector` with `ObliqueProjection`, `SharedRejection`, `projection_gap` | signal-space separation and its temporal extension, each as a projection |

[`electrophysiology`](../electrophysiology/README.md) provides the noise models, source estimates, and connectivity measures that this package shares with [`eeg`](../eeg/README.md).

## Examples

- [A point coil in a uniform field](src/meg/examples/coil_response.qvr.md) computes the part of a field that a point coil reports. The expected observation is a response of exactly 8 to the field $(3, 0, 4)$, that is, the component along the normal multiplied by the gain of 2.

## Checks

Run `qvr ci source --member meg` at the workspace root to stage the dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the literate checks alone.

The forward and separation tests compare hand-computed values in `float64` at an absolute tolerance of $10^{-12}$, and they require exact zeros where a response vanishes identically. One forward test also compares a field vector with reference values of the host check below, at $10^{-10}$. Further tests check the refusals of `difference`, `sss`, and `tsss`.

Five properties run on generated cases. Two in `meg.coils`, each with 50 cases in exact arithmetic, check that a coil's response is linear in the field and that a difference coil gives no response to a uniform field. One in `meg.forward` checks on 40 cases that the lead fields of both conductors are linear in the dipole moment. Two in `meg.sss`, each with 40 cases, check that rejecting shared waveforms is idempotent and that the internal operator is an idempotent projection that keeps internal and removes external responses.

`python -m pytest -q checks`, run from the package directory, runs a host check, `checks/test_meg_reference_values.py`. It recomputes the field of a tangential dipole in the sphere at two pickups, to within $10^{-11}$, by integrating the unbounded radial field along the ray and differentiating the resulting potential. The check holds its own copies of the expected values and does not read them from the pages.

## Versions

The manifest gives version 0.1.0 and requires Quivers >=0.99. No version of the package has been published. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
