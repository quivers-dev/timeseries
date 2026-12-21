# EEG

An electroencephalogram (EEG) records differences of electric potential between electrodes on the scalp, and interpreting such a recording requires a model of how currents in the brain produce those differences. `eeg` provides the parts of that model that are specific to electrodes in [QVR](https://quivers.dev/reference/qvr/) programs: (i) the potential of a current dipole in two conductors with closed-form solutions; (ii) the reference against which each channel is measured; and (iii) spherical spline interpolation over the scalp, with its surface Laplacian.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties written beside its definitions.

## Getting started

Use Quivers >=0.95 with its `layers` extra. The package is used here from a checkout: in a local project, set the `eeg` dependency to the path of this package and then run `qvr lock`. Import `eeg` in a QVR module to obtain the forward operators and montages, and import `eeg.reference` separately for the reference matrices. The [first worked example](src/eeg/examples/average_reference.qvr.md) is a runnable QVR test that builds an average reference for two electrodes.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory that contains the `qvr.toml` of the project.

```sh
python -m pip install 'quivers[layers]>=0.95'
qvr add eeg
```

## Interface

The package represents every operation as a real matrix or a scalar function, and none of its exported definitions has an effect. A lead field has a row for each source and a column for each electrode, and a reference has a row for each electrode and a column for each channel. The client chooses the conductor model, the reference, and the order, truncation degree, and smoothing constant of the splines.

No function validates its arguments. A nonpositive conductivity or radius, a dipole outside the sphere, an electrode at the center of the head, or a reference label that names no electrode gives a value that is not an error and that the caller must rule out. The module pages state these preconditions beside each definition.

The following table lists the public modules, their exports, and the mathematics that each one implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`eeg`](src/eeg.qvr.md) | re-exports `eeg.forward`, `eeg.montage`, and `electrophysiology` | the measurement model for electrodes |
| [`eeg.forward`](src/eeg/forward.qvr.md) | `electrode`, `infinite_dipole`, `sphere_dipole`, `Conductor`, `InfiniteMedium`, `HomogeneousSphere`, `LeadField` | dipole potentials in an unbounded medium and on the surface of a homogeneous sphere with an insulating boundary |
| [`eeg.reference`](src/eeg/reference.qvr.md) | `average`, `common`, `bipolar`, `average_basis` | references as linear maps; the Helmert basis of the average reference |
| [`eeg.montage`](src/eeg/montage.qvr.md) | `spline_kernel`, `interpolate`, `surface_laplacian`, `current_source_density` | spherical spline interpolation and its Laplacian |

[`electrophysiology`](https://github.com/quivers-dev/timeseries/tree/main/packages/electrophysiology) provides the noise models, source estimates, and connectivity measures that this package shares with [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg).

## Examples

- [An average reference for two electrodes](src/eeg/examples/average_reference.qvr.md) applies the average reference to a pair of channels. The expected observation is a diagonal entry of $1/2$, since the reference subtracts half the sum of the two channel values from each channel.

## Checks

Run `qvr ci source --member eeg` at the workspace root to stage the dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the literate checks alone.

The checks compare closed-form values in `float64`: dipole potentials, reference maps, and spline weights are each compared with a hand-computed value at an absolute tolerance of $10^{-12}$. One property draws 60 cases of three potentials and a shift and checks that a constant added to every electrode changes no referenced channel by more than $10^{-12}$ times the scale of the inputs. The module pages say which claims these checks leave untested. `python -m pytest -q checks` runs a host check, `checks/test_eeg_reference_values.py`, which recomputes the reference values of the tangential dipole from the Legendre series and those of the spline interpolation by solving the bordered system directly.

## Versions

The manifest identifies version 0.1.0, which requires Quivers >=0.95. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT license. The [package license](LICENSE) gives the full terms and the copyright notice.
