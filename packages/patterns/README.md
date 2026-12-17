# Patterns

Many questions about the brain concern patterns across sensors or voxels: which conditions evoke similar patterns, and whether a theory predicts those similarities. `patterns` provides [QVR](https://quivers.dev/reference/qvr/) programs with distances between patterns, likelihoods for models of their covariance, and correlations between people who experience the same stimulus.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add patterns
```

## What the package provides

| Module | Provides | Mathematical content |
|---|---|---|
| [`patterns`](patterns.qvr.md) | re-exports `distances`, `components`, `intersubject` | |
| [`patterns.distances`](patterns/distances.qvr.md) | `euclidean_squared`, `mahalanobis_squared`, `crossnobis` | $d^{\mathsf T} S^{-1} d$ and its cross-validated estimate |
| [`patterns.components`](patterns/components.qvr.md) | `marginal_covariance`, `marginal_score` | Gaussian likelihood with $V = ZGZ^{\mathsf T} + N$ |
| [`patterns.intersubject`](patterns/intersubject.qvr.md) | `correlation` | correlation of aligned series |
| [`patterns.design`](patterns/design.qvr.md) | `linear_means` | equality of column spaces by rank |

## Related packages

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) model the recordings from which patterns are estimated, and [`spatial`](https://github.com/quivers-dev/timeseries/tree/main/packages/spatial) the arrangement of their channels.

[MIT license](LICENSE) · [References](REFERENCES.md) · [Changelog](CHANGELOG.md)
