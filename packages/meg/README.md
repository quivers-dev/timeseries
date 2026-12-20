# MEG

A magnetoencephalogram (MEG) records the magnetic field that currents in the brain produce outside the head. `meg` provides the parts of a measurement model specific to magnetic sensors in [QVR](https://quivers.dev/reference/qvr/) programs: the fields of current dipoles, the responses of magnetometers and gradiometers, and the separation of brain activity from interference.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `meg` dependency to the path of this package before running `qvr lock`. Import `meg` in a QVR module. The [first worked example](src/meg/examples/coil_response.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`meg`](src/meg.qvr.md) | re-exports the modules below and `electrophysiology` | the measurement model for magnetic sensors |
| [`meg.forward`](src/meg/forward.qvr.md) | `magnetic`, `infinite_dipole`, `sphere_dipole`, `LeadField` | dipole fields in an unbounded medium and outside a conducting sphere |
| [`meg.coils`](src/meg/coils.qvr.md) | `Coil`, `respond`, `point`, `difference` | sensors as weighted sums of normal field components |
| [`meg.sss`](src/meg/sss.qvr.md) | `sss`, `reconstruct`, `reconstruct_at`, `tsss`, `reject_shared` | signal-space separation and its temporal extension |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add meg
```

### Related packages

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures shared with [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg).

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [A point coil in a uniform field](src/meg/examples/coil_response.qvr.md) The coil returns the field component along its normal, multiplied by its gain.

## Checks

Run `qvr ci source --member meg` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
