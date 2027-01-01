# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2027-01-01

### Added

- [`spatial`](src/spatial.qvr.md) re-exports the two modules below.
- [`spatial.support`](src/spatial/support.qvr.md) defines `Support`, which pairs the coordinates of volume, surface, or parcel locations with weighted neighbor `Edges`. `valid_edges` validates the edges, and `aggregation_matrix` and `aggregate` average measurements over regions.
- [`spatial.priors`](src/spatial/priors.qvr.md) constructs the weighted graph Laplacian with `graph_laplacian`, the intrinsic and proper conditional autoregressive precisions with `icar_precision` and `proper_car_precision`, and a mass-weighted precision from a shifted graph Laplacian with `spde_precision`. The signature `FieldPrior` and its instances `Intrinsic`, `ProperCar`, and `Spde` state the three priors as one family, and `field_log_density` scores a field under any of them, including the singular intrinsic precision. `level_projector` returns the projector onto the null space of the intrinsic precision, and the program `field_law` states the density that `field_log_density` returns.
