# Spatial

Nearby locations in the brain tend to respond alike, and a model that says so can estimate a map from fewer or noisier data. `spatial` provides [QVR](https://quivers.dev/reference/qvr/) programs with a representation of locations and their neighbors, averages over regions, and the precision matrices of Gaussian priors under which neighboring values are similar.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add spatial
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`spatial`](spatial.qvr.md) | re-exports the two modules below | |
| [`spatial.support`](spatial/support.qvr.md) | `Support`, `Edges`, `valid_edges`, `aggregate` | weighted graphs of locations; regional means |
| [`spatial.priors`](spatial/priors.qvr.md) | `icar_precision`, `proper_car_precision`, `spde_precision` | $\tau L$, $\tau(D - \rho A)$, and $\tau^2(\kappa^2 C + L)C^{-1}(\kappa^2 C + L)$ |

## Related packages

[`patterns`](https://github.com/quivers-dev/timeseries/tree/main/packages/patterns) compares patterns of activity across locations. [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) relate activity at each location to a recording.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
