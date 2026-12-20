# Spatial

Nearby locations in the brain tend to respond alike, and a model that says so can estimate a map from fewer or noisier data. `spatial` provides [QVR](https://quivers.dev/reference/qvr/) programs with a representation of locations and their neighbors, averages over regions, and the precision matrices of Gaussian priors under which neighboring values are similar.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `spatial` dependency to the path of this package before running `qvr lock`. Import `spatial` in a QVR module. The [first worked example](src/spatial/examples/graph_edges.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`spatial`](src/spatial.qvr.md) | re-exports the two modules below | |
| [`spatial.support`](src/spatial/support.qvr.md) | `Support`, `Edges`, `valid_edges`, `aggregate` | weighted graphs of locations; regional means |
| [`spatial.priors`](src/spatial/priors.qvr.md) | `icar_precision`, `proper_car_precision`, `spde_precision` | $\tau L$, $\tau(D - \rho A)$, and $\tau^2(\kappa^2 C + L)C^{-1}(\kappa^2 C + L)$ |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add spatial
```

### Related packages

[`patterns`](https://github.com/quivers-dev/timeseries/tree/main/packages/patterns) compares patterns of activity across locations. [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) relate activity at each location to a recording.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Validating a spatial edge](src/spatial/examples/graph_edges.qvr.md) The edge validator accepts a positive weight between distinct vertices. It refuses a self-loop.

## Checks

Run `qvr ci source --member spatial` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
