# Patterns

Experimental conditions evoke patterns of activity across sensors or voxels, and a theory may predict which patterns are similar. `patterns` gives [QVR](https://quivers.dev/reference/qvr/) programs the distances between condition patterns used in representational similarity analysis, the Gaussian likelihood of a model of the covariance among condition responses, the correlation between two participants' responses to the same stimulus, and a check of whether two sets of predictors can produce different means.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties it contains.

## Getting started

The package requires Quivers 0.99 or later with its `layers` extra, installed under Python 3.14 or later, and it depends on no sibling package. The block below installs Quivers and adds the package to a project. Run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add patterns
```

`qvr add patterns` resolves the package from the index only once a workspace release that contains it has been published. In a checkout of this workspace, set the `patterns` dependency of your project to the path of this package and then run `qvr lock`.

A QVR module that needs the distances, the likelihood and the correlation can `import patterns`. The design check is not re-exported by the root, so import it with `import patterns.design as Design`. The [first worked example](src/patterns/examples/correlation_support.qvr.md) is a checked call to `correlation`.

## Interface

The package exports functions, two programs, one signature with two instances, and the types `Comparison` and `Problem` of `patterns.design`. Every exported function has the empty effect row `!{}` and takes dense arrays whose sizes are static dimensions: a pattern is a vector over channels, a response is a vector over time, and a design is a matrix with one row for each observation.

The programs `pattern_marginal` and `pattern_joint` of `patterns.components` state the Gaussian model with the condition responses integrated out and with them given. A client reads the weight of either by handling its `score` effect with `weigh` of `std.weights`, as `marginal_score` does for `pattern_marginal`. The signature `ChannelMetric` of `patterns.distances` is an inner product on the channels, with the instances `Euclidean` and `Whitened`, and `squared_distance` is generic over it.

The following table links each public module, lists its exports and gives their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`patterns`](src/patterns.qvr.md) | re-exports `distances`, `components`, `intersubject` | |
| [`patterns.distances`](src/patterns/distances.qvr.md) | `ChannelMetric`, `Euclidean`, `Whitened`, `squared_distance`, `euclidean_squared`, `mahalanobis_squared`, `crossnobis` | $d^{\mathsf T} S^{-1} d$ and its cross-validated estimate, as values of one inner product on the channels |
| [`patterns.components`](src/patterns/components.qvr.md) | `marginal_covariance`, `pattern_marginal`, `marginal_score`, `pattern_joint` | Gaussian likelihood with $V = ZGZ^{\mathsf T} + N$ |
| [`patterns.intersubject`](src/patterns/intersubject.qvr.md) | `correlation` | correlation of aligned series |
| [`patterns.design`](src/patterns/design.qvr.md) | `linear_means`, `Comparison`, `Problem` | equality of column spaces by rank |

Two functions report failure in their result. `correlation` returns `None` when either series is constant, and `linear_means` returns `Err(InvalidTolerance)` when the tolerance is not positive, when its square is not finite, or when its square underflows to zero. The distances and the likelihood do not validate their matrix arguments: the client provides a nonsingular noise covariance to `mahalanobis_squared` and `crossnobis`, and matrices for which $V$ is positive definite to `marginal_score`.

The client also chooses how the data are partitioned for the cross-validated distance, how the observations are centered for the likelihood, and the tolerance for the rank comparison, which is relative to the largest singular value.

[`eeg`](../eeg/README.md), [`meg`](../meg/README.md), and [`fmri`](../fmri/README.md) model the recordings from which patterns are estimated, and [`spatial`](../spatial/README.md) the arrangement of their channels.

## Examples

- [Correlation with a constant series](src/patterns/examples/correlation_support.qvr.md) checks what `correlation` returns when one of the two series is constant. The centered norm of a constant series is zero, so the correlation is undefined and the result is `None`.

## Checks

Run `qvr ci source --member patterns` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

The tests compare the functions with hand calculations on small inputs in `float64`. For the distances, one input has a diagonal noise covariance and one a correlated covariance: the Euclidean distance is compared by exact equality, and the Mahalanobis and cross-validated distances to an absolute tolerance of $10^{-12}$. For the likelihood, three log densities are compared to $10^{-12}$ and one marginal covariance exactly. For `correlation`, a coefficient of one is compared exactly and the coefficients $1/2$ and $-1$ to $10^{-12}$.

The tests of `linear_means` compare the ranks and the decisions by exact equality. They cover a reparameterized predictor, a design scaled by $10^{-9}$, nested designs in both orders, and five refused tolerances.

Six properties state laws on generated inputs. Three properties of `patterns.distances` check, on 40 cases each and to a relative tolerance of $10^{-10}$, that the Mahalanobis distance under the identity is the Euclidean one, that the distances are symmetric, and that each instance of `ChannelMetric` is a symmetric bilinear form, with the whitened inner product equal to the Euclidean one after whitening. Two properties of `patterns.components` check, on 40 cases each and to a relative tolerance of $10^{-8}$, that `marginal_score` agrees with Bayes' rule applied to `pattern_joint`, that is, with the joint density over the posterior density of the responses, and with the Gaussian log density computed from an explicit inverse and determinant.

One property of `patterns.intersubject` checks on 80 generated pairs of four-sample responses that a correlation is at most $1 + 10^{-12}$ in absolute value, changes by at most $10^{-9}$ under a positive affine change of one response, and changes sign under a negative factor. These checks support the claims for the tested inputs and those generators only.

## Versions

The package is at version 0.1.0, its initial development version, and it requires Quivers 0.99 or later. No workspace release that contains it has been published. The [changelog](CHANGELOG.md) records the changes in each version and any migration notes.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and the package contains no separately licensed material.
