# Patterns

Many questions about the brain concern patterns across sensors or voxels: which conditions evoke similar patterns, and whether a theory predicts those similarities. `patterns` provides [QVR](https://quivers.dev/reference/qvr/) programs with distances between patterns, likelihoods for models of their covariance, and correlations between people who experience the same stimulus.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/) whose examples `qvr test` checks.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `patterns` dependency to the path of this package before running `qvr lock`. Import `patterns` in a QVR module. The [first worked example](src/patterns/examples/correlation_support.qvr.md) contains a runnable QVR test.

## Interface

| Module | Provides | Mathematical content |
|---|---|---|
| [`patterns`](src/patterns.qvr.md) | re-exports `distances`, `components`, `intersubject` | |
| [`patterns.distances`](src/patterns/distances.qvr.md) | `euclidean_squared`, `mahalanobis_squared`, `crossnobis` | $d^{\mathsf T} S^{-1} d$ and its cross-validated estimate |
| [`patterns.components`](src/patterns/components.qvr.md) | `marginal_covariance`, `marginal_score` | Gaussian likelihood with $V = ZGZ^{\mathsf T} + N$ |
| [`patterns.intersubject`](src/patterns/intersubject.qvr.md) | `correlation` | correlation of aligned series |
| [`patterns.design`](src/patterns/design.qvr.md) | `linear_means` | equality of column spaces by rank |

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.90'
qvr add patterns
```

### Related packages

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) model the recordings from which patterns are estimated, and [`spatial`](https://github.com/quivers-dev/timeseries/tree/main/packages/spatial) the arrangement of their channels.

[MIT license](LICENSE) · [References](README.md) · [Changelog](CHANGELOG.md)

## Examples

- [Correlation with a constant series](src/patterns/examples/correlation_support.qvr.md) The centered norm of a constant series is zero. The correlation is undefined in this case.

## Checks

Run `qvr ci source --member patterns` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

## Versions

The manifest identifies version 0.1.0. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

[Package license](LICENSE).
