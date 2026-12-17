# MEG

A magnetoencephalogram (MEG) records the magnetic field that currents in the brain produce outside the head. `meg` provides the parts of a measurement model specific to magnetic sensors in [QVR](https://quivers.dev/reference/qvr/) programs: the fields of current dipoles, the responses of magnetometers and gradiometers, and the separation of brain activity from interference.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add meg
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`meg`](meg.qvr.md) | re-exports the modules below and `electrophysiology` | the measurement model for magnetic sensors |
| [`meg.forward`](meg/forward.qvr.md) | `magnetic`, `infinite_dipole`, `sphere_dipole`, `LeadField` | dipole fields in an unbounded medium and outside a conducting sphere |
| [`meg.coils`](meg/coils.qvr.md) | `Coil`, `respond`, `point`, `difference` | sensors as weighted sums of normal field components |
| [`meg.sss`](meg/sss.qvr.md) | `sss`, `reconstruct`, `reconstruct_at`, `tsss`, `reject_shared` | signal-space separation and its temporal extension |

## Related packages

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures shared with [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg).

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
