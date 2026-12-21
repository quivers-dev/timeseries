# Spatial

A model of a map over the brain should be able to say that nearby locations have similar values. `spatial` gives [QVR](https://quivers.dev/reference/qvr/) programs a representation of locations and their weighted neighbor edges, matrices that average values over regions, and the precision matrices of three Gaussian Markov random field priors ([Rue & Held, 2005](https://doi.org/10.1201/9780203492024)) under which the values at neighboring locations are similar.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties it contains.

## Getting started

Use Quivers >=0.91 with its `layers` extra. In a local project, set the `spatial` dependency to the path of this package and then run `qvr lock`. A QVR module that needs both submodules can `import spatial`, and one that needs only the priors can `import spatial.priors as P` and call `P.icar_precision[n, m](edges, scale)` for `n` locations and `m` edges.

The [first worked example](src/spatial/examples/graph_edges.qvr.md) is a checked call to the edge validator. Installation with `qvr add` is described under [Add to a QVR project](#add-to-a-qvr-project).

### Add to a QVR project

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.91'
qvr add spatial
```

## Interface

The package has two principal abstractions. A `Support` pairs the coordinates of `n` locations with `m` weighted edges and records in its type whether the locations are voxels of a volume, vertices of a surface or parcels. A prior is returned as a dense `n` by `n` precision matrix, which the client passes to its own Gaussian density.

The following table links each public module, lists its exports and gives their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`spatial`](src/spatial.qvr.md) | re-exports the two modules below | |
| [`spatial.support`](src/spatial/support.qvr.md) | `Geometry`, `Edges`, `Support`, `Problem`, `valid_edges`, `aggregation_matrix`, `aggregate` | weighted graphs of locations; regional means |
| [`spatial.priors`](src/spatial/priors.qvr.md) | `graph_laplacian`, `icar_precision`, `proper_car_precision`, `spde_precision` | $L = D - A$, $\tau L$, $\tau(D - \rho A)$, and $\tau^2(\kappa^2 C + L)C^{-1}(\kappa^2 C + L)$ |

Every function is pure. Those that can fail return a `Result` whose error is a `Problem`: `InvalidEdge` for an endpoint outside the support, a self-loop, or a negative or non-finite weight; `EmptyRegion` for a region without locations; and `InvalidPrecision` for a scale, correlation, $\kappa$ or mass outside its admissible range, or for a proper conditional autoregression on a graph in which some location has zero degree.

The client chooses the edges and their weights, the region membership, and the parameters of each prior. The package does not derive edges from coordinates, and it does not check that the edge weights discretize a differential operator. Whether `spde_precision` approximates a continuous field thus depends on the weights the client supplies.

### Related packages

[`patterns`](https://github.com/quivers-dev/timeseries/tree/main/packages/patterns) compares patterns of activity across locations. [`eeg`](https://github.com/quivers-dev/timeseries/tree/main/packages/eeg), [`meg`](https://github.com/quivers-dev/timeseries/tree/main/packages/meg), and [`fmri`](https://github.com/quivers-dev/timeseries/tree/main/packages/fmri) relate activity at each location to a recording.

[MIT license](LICENSE) · [References](src/spatial.qvr.md#package-references) · [Changelog](CHANGELOG.md)

## Examples

- [Validating a spatial edge](src/spatial/examples/graph_edges.qvr.md) checks which single edges on two locations `valid_edges` accepts. The edge of unit weight from location 0 to location 1 is accepted, and the self-loop at location 0 is refused.

## Checks

Run `qvr ci source --member spatial` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

The tests compare the regional means and selected entries of the conditional autoregressive precisions of a three-location path with hand calculations by exact equality, and they compare the entries of one two-location `spde_precision` with a hand calculation to an absolute tolerance of $10^{-12}$. Three properties check, on 60 generated cases each and to a tolerance of $10^{-9}$ scaled by the size of the inputs, that the Laplacian's rows sum to zero, that its quadratic form ignores a common shift, that duplicate edges add, and that $D - A$ equals the incidence form. These checks support the claims for the tested graphs and the generated weights only.

## Versions

The manifest identifies version 0.1.0, which requires Quivers >=0.91. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT license. The [package license](LICENSE) gives the copyright notice.
