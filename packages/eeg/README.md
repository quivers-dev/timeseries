# EEG

An electroencephalogram (EEG) records differences of electric potential between electrodes on the scalp, and interpreting such a recording requires a model of how currents in the brain produce those differences. `eeg` provides the parts of that model that are specific to electrodes in [QVR](https://quivers.dev/reference/qvr/) programs: (i) the potential of a current dipole in two conductors with closed-form solutions; (ii) the reference against which each channel is measured; and (iii) spherical spline interpolation over the scalp, with its surface Laplacian.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties written beside its definitions.

## Getting started

A model of an EEG recording needs the potential that a current in the brain produces at each electrode, the reference against which each channel is measured, and often an estimate of the potential between electrodes. The package provides the potential for two conductors with closed-form solutions, the usual references as matrices, and spherical spline interpolation over the scalp. It does not read instrument files or build numerical models of a realistic head.

Use Quivers >=0.99 with its `layers` extra and Python 3.14 or later. In a checkout, set the `eeg` dependency of a local project to the path of this package and then run `qvr lock`. Import `eeg` in a QVR module to obtain the forward operators and montages, and import `eeg.reference` separately for the reference matrices. The [first worked example](src/eeg/examples/average_reference.qvr.md) is a runnable QVR test that builds an average reference for two electrodes.

For a project that resolves the package from the registry, install Quivers and run `qvr add` from the directory that contains the project's `qvr.toml`. No version of `eeg` has been published, and so this route applies only once a release exists.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add eeg
```

## Interface

The package represents every operation as a real matrix or a scalar function, and none of its exported definitions has an effect. A lead field has a row for each source and a column for each electrode, and a reference has a row for each electrode and a column for each channel. The client chooses the conductor model, the reference, and the order, truncation degree, and smoothing constant of the splines.

The reference and montage functions return a `Result` whose error says why an argument was refused. `common`, `bipolar`, `average_basis`, and the modules of the `Reference` family return `InvalidParameters`, a constructor of the `Problem` type of `electrophysiology.preprocess`, for a repeated electrode or channel label, a label that no electrode has, or a basis with too many columns. `interpolate`, `surface_laplacian`, and `current_source_density` return a `MontageProblem` for a position, smoothing constant, order, or radius outside its domain.

The forward functions do not validate their arguments. A nonpositive conductivity or radius, a dipole outside the sphere, or an electrode at the center of the sphere gives a value that is not an error and that the caller must rule out. The module pages state these preconditions beside each definition.

The following table lists the public modules, their exports, and the mathematics that each one implements.

| Module | Provides | Mathematical content |
|---|---|---|
| [`eeg`](src/eeg.qvr.md) | re-exports `eeg.forward`, `eeg.montage`, and `electrophysiology` | the measurement model for electrodes |
| [`eeg.forward`](src/eeg/forward.qvr.md) | `infinite_dipole`, `sphere_dipole`, `InfiniteMedium`, `OriginSphere`, `HomogeneousSphere`, `Electrodes` | dipole potentials in an unbounded medium and on the surface of a homogeneous sphere with an insulating boundary |
| [`eeg.reference`](src/eeg/reference.qvr.md) | `average`, `common`, `bipolar`, `average_basis`, `Reference`, `Average`, `Common`, `Bipolar`, `rereference` | references as linear maps and as instances of one signature; the Helmert basis of the average reference |
| [`eeg.montage`](src/eeg/montage.qvr.md) | `spline_kernel`, `interpolate`, `surface_laplacian`, `current_source_density`, `MontageProblem` | spherical spline interpolation and its Laplacian |

[`electrophysiology`](../electrophysiology/README.md) provides the noise models, source estimates, and connectivity measures that this package shares with [`meg`](../meg/README.md).

## Examples

- [An average reference for two electrodes](src/eeg/examples/average_reference.qvr.md) applies the average reference to a pair of channels. The expected observation is a diagonal entry of $1/2$, since the reference subtracts half the sum of the two channel values from each channel.

## Checks

Run `qvr ci source --member eeg` at the workspace root to stage the dependencies and check this package. With a lockfile in this package directory, `qvr test --no-cache src` runs the literate checks alone.

The tests compare values in `float64`. Dipole potentials, reference maps, and spline weights are each compared with a hand-computed or reference value at an absolute tolerance of $10^{-12}$, and further tests check the refusals of the reference and montage functions.

Two properties run on drawn cases. One draws 60 cases of three potentials and a shift and checks, for every instance of the `Reference` family, that a constant added to every electrode changes no referenced channel by more than $10^{-12}$ times the scale of the inputs. The other draws 40 cases and checks that the lead fields of both conductors are linear in the dipole moment. The module pages say which claims these checks leave untested.

`python -m pytest -q checks`, run from the package directory, runs a host check, `checks/test_eeg_reference_values.py`. It recomputes the potential of the tangential dipole from the Legendre series, to within $10^{-9}$, one value of the spline kernel from its series, and the unsmoothed and smoothed spline interpolations by solving the bordered system directly. The check holds its own copies of the expected values and does not read them from the pages.

## Versions

The manifest gives version 0.1.0 and requires Quivers >=0.99. No version of the package has been published. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
