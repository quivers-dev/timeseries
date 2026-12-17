# EEG

An electroencephalogram (EEG) records differences of electric potential on the scalp, and interpreting it requires a model of how currents in the brain produce those differences. `eeg` provides the parts of that model specific to electrodes in [QVR](https://quivers.dev/reference/qvr/) programs: the potentials of current dipoles, the reference that each channel is measured against, and spatial interpolation over the scalp.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add eeg
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`eeg`](eeg.qvr.md) | re-exports `eeg.forward`, `eeg.montage`, and `electrophysiology` | the measurement model for electrodes |
| [`eeg.forward`](eeg/forward.qvr.md) | `electrode`, `infinite_dipole`, `sphere_dipole`, `LeadField` | dipole potentials in an unbounded medium and on an insulating sphere |
| [`eeg.reference`](eeg/reference.qvr.md) | `average`, `common`, `bipolar`, `average_basis` | references as linear maps; the Helmert basis of the average reference |
| [`eeg.montage`](eeg/montage.qvr.md) | `interpolate`, `surface_laplacian`, `current_source_density` | spherical spline interpolation and its Laplacian |

## Related packages

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures shared with [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg).

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
