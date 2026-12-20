# EEG

An electroencephalogram (EEG) records differences of electric potential on the scalp, and interpreting it requires a model of how currents in the brain produce those differences. `eeg` provides the parts of that model specific to electrodes in [QVR](https://quivers.dev/reference/qvr/) programs: the potentials of current dipoles, the reference that each channel is measured against, and spatial interpolation over the scalp.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `eeg` dependency to the path of this package before running `qvr lock`. Import `eeg` in a QVR module. The [first worked example](src/eeg/examples/average_reference.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`eeg`](src/eeg.qvr.md) | re-exports `eeg.forward`, `eeg.montage`, and `electrophysiology` | the measurement model for electrodes |
| [`eeg.forward`](src/eeg/forward.qvr.md) | `electrode`, `infinite_dipole`, `sphere_dipole`, `LeadField` | dipole potentials in an unbounded medium and on an insulating sphere |
| [`eeg.reference`](src/eeg/reference.qvr.md) | `average`, `common`, `bipolar`, `average_basis` | references as linear maps; the Helmert basis of the average reference |
| [`eeg.montage`](src/eeg/montage.qvr.md) | `interpolate`, `surface_laplacian`, `current_source_density` | spherical spline interpolation and its Laplacian |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add eeg
```

### Related packages

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures shared with [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg).

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [An average reference for two electrodes](src/eeg/examples/average_reference.qvr.md) The average reference subtracts half the sum of the two channel values from each channel.

## Checks

Run `qvr ci source --member eeg` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
