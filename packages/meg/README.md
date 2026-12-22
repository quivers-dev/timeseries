# MEG

A magnetoencephalogram (MEG) records the magnetic field that currents in the brain produce outside the head. `meg` provides the parts of a measurement model that are specific to magnetic sensors in [QVR](https://quivers.dev/reference/qvr/) programs: (i) the field of a current dipole in two conductors with closed-form solutions; (ii) the responses of magnetometers and gradiometers to a field; and (iii) the separation of brain activity from interference by signal-space separation.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties written beside its definitions.

## Getting started

Use Quivers >=0.96 with its `layers` extra. The package is used here from a checkout: in a local project, set the `meg` dependency to the path of this package and then run `qvr lock`. Import `meg` in a QVR module to obtain all three submodules and the shared measurement model. The [first worked example](src/meg/examples/coil_response.qvr.md) is a runnable QVR test that evaluates the response of a point coil.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains the `qvr.toml` of the project.

```sh
python -m pip install 'quivers[layers]>=0.96'
qvr add meg
```

## Interface

A sensor is a `Coil`, that is, a set of points, normals, and weights, and its response to a field is a weighted sum of normal components. A lead field has a row for each source and a column for each sensor, and a recording has a row for each time and a column for each sensor. No exported definition has an effect.

The client chooses the conductor model, the constant $\mu_0/4\pi$ and thus the units, the integration points of each coil, the harmonic bases given to the separation, and its rank and correlation cutoffs. The package does not construct the harmonic bases or calibrate sensors.

The forward and coil functions do not validate their arguments, and the module pages state their preconditions beside each definition. The separation functions `sss` and `tsss` return a `Result`, with an error for an empty axis, a cutoff outside its range, a nonfinite input, or a pair of bases whose joint fit is rank deficient.

The following table lists the public modules, their exports, and the mathematics that each one implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`meg`](src/meg.qvr.md) | re-exports the modules below and `electrophysiology` | the measurement model for magnetic sensors |
| [`meg.forward`](src/meg/forward.qvr.md) | `magnetic`, `project_unmixed`, `infinite_dipole`, `sphere_dipole`, `Conductor`, `InfiniteMedium`, `Sphere`, `LeadField` | dipole fields in an unbounded medium and outside a spherically symmetric conductor |
| [`meg.coils`](src/meg/coils.qvr.md) | `Coil`, `respond`, `point`, `difference` | sensors as weighted sums of normal field components |
| [`meg.sss`](src/meg/sss.qvr.md) | `sss`, `internal_operator`, `reconstruct`, `reconstruct_at`, `tsss`, `temporal_rank`, `reject_shared`, and the types `Spatial`, `Split`, `Temporal`, `SeparationProblem` | signal-space separation and its temporal extension |

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures that this package shares with [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg).

## Examples

- [A point coil in a uniform field](src/meg/examples/coil_response.qvr.md) computes the part of a field that a point coil reports. The expected observation is a response of exactly 8 to the field $(3, 0, 4)$, that is, the component along the normal multiplied by the gain of 2.

## Checks

Run `qvr ci source --member meg` at the workspace root to stage the dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the literate checks alone.

The forward and separation checks compare hand-computed values in `float64` at an absolute tolerance of $10^{-12}$, and they require exact zeros where a response vanishes identically. Two properties in `meg.coils`, each with 50 generated cases in exact arithmetic, check that a coil's response is linear in the field and that a difference coil gives no response to a uniform field. `python -m pytest -q checks` runs a host check, `checks/test_meg_reference_values.py`, which recomputes the reference field of a tangential dipole in the sphere by integrating the unbounded radial field along the ray and differentiating the resulting potential.

## Versions

The manifest identifies version 0.1.0, which requires Quivers >=0.96. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT license. The [package license](LICENSE) gives the full terms and the copyright notice.
