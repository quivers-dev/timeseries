# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- [`patterns`](src/patterns.qvr.md) re-exports the distances, the component likelihood, and the correlation of the three modules below.
- [`patterns.distances`](src/patterns/distances.qvr.md) provides `euclidean_squared`, `mahalanobis_squared`, and `crossnobis`, the squared Euclidean, Mahalanobis, and cross-validated Mahalanobis distances between condition patterns. The signature `ChannelMetric`, with the instances `Euclidean` and `Whitened`, states the inner product of which they are values, and `squared_distance` is written once against it.
- [`patterns.components`](src/patterns/components.qvr.md) provides `marginal_covariance` and `marginal_score`, the covariance and the Gaussian log density of one channel's observations under a model of the covariance among condition responses. The programs `pattern_marginal` and `pattern_joint` state the model with the responses integrated out and given.
- [`patterns.intersubject`](src/patterns/intersubject.qvr.md) provides `correlation`, the Pearson correlation of two aligned series, which returns `None` when either series is constant.
- [`patterns.design`](src/patterns/design.qvr.md) provides `linear_means`, which compares the column spaces of two sets of predictors under shared controls by numerical rank and returns a `Comparison`, or `InvalidTolerance` for a tolerance it cannot use.
