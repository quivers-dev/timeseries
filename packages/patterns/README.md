# Patterns

Experimental conditions evoke patterns of activity across sensors or voxels, and a theory may predict which patterns are similar. `patterns` gives [QVR](https://quivers.dev/reference/qvr/) programs the distances between condition patterns used in representational similarity analysis, the Gaussian likelihood of a model of the covariance among condition responses, the correlation between two participants' responses to the same stimulus, and a check of whether two sets of predictors can produce different means.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties it contains.

## Getting started

Use Quivers >=0.97 with its `layers` extra. In a local project, set the `patterns` dependency to the path of this package and then run `qvr lock`. A QVR module that needs the distances, the likelihood and the correlation can `import patterns`. The design check is not re-exported by the root, so import it with `import patterns.design as Design`.

The [first worked example](src/patterns/examples/correlation_support.qvr.md) is a checked call to `correlation`.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.97'
qvr add patterns
```

## Interface

Every exported function is pure and takes dense arrays whose sizes are static dimensions: a pattern is a vector over channels, a response is a vector over time, and a design is a matrix with one row for each observation. The following table links each public module, lists its exports and gives their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`patterns`](src/patterns.qvr.md) | re-exports `distances`, `components`, `intersubject` | |
| [`patterns.distances`](src/patterns/distances.qvr.md) | `euclidean_squared`, `mahalanobis_squared`, `crossnobis`, `ChannelMetric`, `Euclidean`, `Whitened`, `squared_distance` | $d^{\mathsf T} S^{-1} d$ and its cross-validated estimate, as values of one inner product on the channels |
| [`patterns.components`](src/patterns/components.qvr.md) | `marginal_covariance`, `marginal_score`, `pattern_marginal`, `pattern_joint` | Gaussian likelihood with $V = ZGZ^{\mathsf T} + N$ |
| [`patterns.intersubject`](src/patterns/intersubject.qvr.md) | `correlation` | correlation of aligned series |
| [`patterns.design`](src/patterns/design.qvr.md) | `linear_means`, `Comparison`, `Problem` | equality of column spaces by rank |

Two functions report failure in their result. `correlation` returns `None` when either series is constant, and `linear_means` returns `Err(InvalidTolerance)` when the tolerance is not positive, when its square is not finite, or when its square underflows to zero. The distances and the likelihood do not validate their matrix arguments: the client supplies a nonsingular noise covariance to `mahalanobis_squared` and `crossnobis`, and matrices for which $V$ is positive definite to `marginal_score`.

The client also chooses how the data are partitioned for the cross-validated distance, how the observations are centered for the likelihood, and the tolerance for the rank comparison, which is relative to the largest singular value.

[`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) model the recordings from which patterns are estimated, and [`spatial`](https://github.com/quivers-dev/timeseries/tree/main/packages/spatial) the arrangement of their channels.

## Examples

- [Correlation with a constant series](src/patterns/examples/correlation_support.qvr.md) checks what `correlation` returns when one of the two series is constant. The centered norm of a constant series is zero, so the correlation is undefined and the result is `None`.

## Checks

Run `qvr ci source --member patterns` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

The tests compare each function with hand calculations on small inputs. The Mahalanobis and cross-validated distances, the log densities, and the correlations of $1/2$ and $-1$ are compared to an absolute tolerance of $10^{-12}$, and the Euclidean distance, a marginal covariance, a correlation of one, and the ranks by exact equality. The tests of `linear_means` cover a reparameterized predictor, a design scaled by $10^{-9}$, nested designs in both orders, and five refused tolerances.

Six properties state laws. Three, in `patterns.distances`, draw 40 cases each and check to within $10^{-10}$ in relative terms that the Mahalanobis distance under the identity is the Euclidean one, that the distances are symmetric, and that each channel metric is a symmetric bilinear form, with the whitened one equal to the Euclidean one after whitening. Two, in `patterns.components`, draw 40 cases each and compare `marginal_score`, to within $10^{-8}$ in relative terms, with the joint density over the posterior density of the responses and with the Gaussian log density computed from an explicit inverse and determinant. One, in `patterns.intersubject`, checks on 80 generated pairs of four-sample responses that a correlation is at most $1 + 10^{-12}$ in absolute value, changes by at most $10^{-9}$ under a positive affine change of one response, and changes sign under a negative factor. These checks support the claims for the tested inputs and those generators only.

## Versions

The manifest identifies version 0.1.0, which requires Quivers >=0.97. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT license. The [package license](LICENSE) gives the copyright notice.
