# Spatial

A model of a map over the brain should be able to say that nearby locations have similar values. `spatial` gives [QVR](https://quivers.dev/reference/qvr/) programs a representation of locations and their weighted neighbor edges, matrices that average values over regions, and the precision matrices of three Gaussian Markov random field priors ([Rue and Held, 2005](https://doi.org/10.1201/9780203492024)) under which the values at neighboring locations are similar.

Each module is a [literate program](https://quivers.dev/reference/qvr/literate-modules/), and `qvr test` runs the tests and properties it contains.

## Getting started

Use Quivers >=0.100 with its `layers` extra. In a local project, set the `spatial` dependency to the path of this package and then run `qvr lock`. A QVR module that needs both submodules can `import spatial`, and one that needs only the priors can `import spatial.priors as P` and call `P.icar_precision[n, m](edges, scale)` for `n` locations and `m` edges.

The [first worked example](src/spatial/examples/graph_edges.qvr.md) is a checked call to the edge validator.

Install Quivers with the `layers` extra using Python 3.14 or later, and run `qvr add` from the directory containing your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.100'
qvr add timeseries/spatial
```

## Interface

The package has two principal abstractions. A `Support` pairs the coordinates of `n` locations with `m` weighted edges and records in its type whether the locations are voxels of a volume, vertices of a surface or parcels. A `FieldPrior` takes the edges and its own parameters to a dense `n` by `n` precision matrix and to the projector onto the null space of that precision. The client can pass the precision to its own Gaussian density, or it can score a field with `field_log_density`, which also covers the singular precision of the intrinsic prior.

The following table links each public module, lists its exports and gives their mathematical content.

| Module | Provides | Mathematical content |
|---|---|---|
| [`spatial`](src/spatial.qvr.md) | re-exports the two modules below | |
| [`spatial.support`](src/spatial/support.qvr.md) | `Geometry`, `Edges`, `Support`, `Problem`, `valid_edges`, `aggregation_matrix`, `aggregate` | weighted graphs of locations; regional means |
| [`spatial.priors`](src/spatial/priors.qvr.md) | `graph_laplacian`, `icar_precision`, `proper_car_precision`, `spde_precision`, `level_projector`, `FieldPrior`, `Intrinsic`, `ProperCar`, `Spde`, `field_law`, `field_log_density` | $L = D - A$, $\tau L$, $\tau(D - \rho A)$, and $\tau^2(\kappa^2 C + L)C^{-1}(\kappa^2 C + L)$; the log density of a field under a precision that may be singular |

No exported function has an effect. `field_law` is a program that observes a field and performs only `score`, and `field_log_density` returns its log weight. The functions that can fail return a `Result` whose error is a `Problem`: `InvalidEdge` for an endpoint outside the support, a self-loop, or a negative or non-finite weight; `EmptyRegion` for a region without locations; and `InvalidPrecision` for a scale, correlation, $\kappa$ or mass outside its admissible range, or for a proper conditional autoregression on a graph in which some location has zero degree.

The client chooses the edges and their weights, the region membership, and the parameters of each prior. The package does not derive edges from coordinates, and it does not check that the edge weights discretize a differential operator. Whether `spde_precision` approximates a continuous field thus depends on the weights the client supplies.

[`patterns`](../patterns/README.md) compares patterns of activity across locations. [`eeg`](../eeg/README.md), [`meg`](../meg/README.md), and [`fmri`](../fmri/README.md) relate activity at each location to a recording.

## Examples

- [Validating a spatial edge](src/spatial/examples/graph_edges.qvr.md) checks which single edges on two locations `valid_edges` accepts. The edge of unit weight from location 0 to location 1 is accepted, and the self-loop at location 0 is refused.

## Checks

Run `qvr ci source --member spatial` at the workspace root to stage dependencies and check this package. With a lockfile in this package, `qvr test --no-cache src` runs the literate checks.

The tests compare the regional means and the entries of the conditional autoregressive precisions of a three-location path with hand calculations by exact equality, and they compare the entries of one two-location `spde_precision` with a hand calculation to an absolute tolerance of $10^{-12}$. Three properties check, on 60 generated cases each and to a tolerance of $10^{-9}$ scaled by the size of the inputs, that the Laplacian's rows sum to zero (to $10^{-9}$ absolutely), that its quadratic form ignores a common shift, that duplicate edges add, and that $D - A$ equals the incidence form.

Eight further properties, on 30 or 40 generated cases each, check the quadratic form and the log densities of the three priors against values derived without the Gaussian density of the precision, and they run four laws of a field prior at each of the three instances. One test compares the intrinsic log density on a graph with a cycle, to within $10^{-12}$, with a value that the host check `checks/test_intrinsic_density.py` computes from the eigenvalues of the precision with NumPy. Run `python -m pytest -q checks` in this package directory for the host check. These checks support the claims for the tested graphs and the generated values only.

## Versions

The manifest identifies version 0.1.0, which requires Quivers >=0.100. Workspace release 0.1.0 publishes version 0.1.0 of `spatial` under `quivers.dev`, and `qvr add timeseries/spatial` adds it. See the [changelog](CHANGELOG.md) for changes and migration notes.

## License

The package is distributed under the MIT license. The [package license](LICENSE) gives the copyright notice.
