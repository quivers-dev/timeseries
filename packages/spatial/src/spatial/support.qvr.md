---
title: "Locations and regions"
description: "Locations with coordinates and weighted neighbor edges for volumes, surfaces, or parcels, and matrices that average values over regions."
---

On what set of locations is a map defined, and which of those locations count as neighbors? The locations at which a quantity is measured or estimated may be voxels in a volume, vertices on the cortical surface, or parcels that each combine many of these. This module represents all three as a weighted graph with coordinates, so that the [priors](priors.qvr.md) are defined once for every kind of location.

## Locations and neighbors

A support has $n$ locations, each with three coordinates, and $m$ edges. Edge $e$ joins the locations `first[e]` and `second[e]`, which are indices in $0, \ldots, n - 1$, and has a weight $w_e$ that states how strongly the values at its two ends should resemble each other. An edge is valid if its two ends are different locations of the support and its weight is finite and nonnegative. If a pair of locations is listed more than once, the [graph Laplacian](priors.qvr.md) adds the weights.

The following block defines the exported types and the edge validator. `Edges[m]` is the record of the three edge arrays. `Support[n, m](g)`, constructed by `SpatialSupport`, pairs the coordinates with the edges, and its index `g` records whether the support is a `Volume`, a `Surface` or a set of `Parcels`. `Problem` lists the three errors that the functions of this package return.

`valid_edges[n, m]` returns true exactly when every edge satisfies the conditions above, and so it returns true for an empty list of edges. The type checker establishes only the lengths of the arrays. The constructor `SpatialSupport` does not itself run `valid_edges`, and the functions in [`spatial.priors`](priors.qvr.md) thus validate the edges they receive.

```qvr
import std.data as D
import std.math as Math

export index Geometry = Volume | Surface | Parcels

export family Edges[m : Nat] : Type = {first : Int[Fin m], second : Int[Fin m], weight : Real[Fin m]}

export family Support[n : Nat, m : Nat](g : Geometry) : Type
    constructor SpatialSupport[k : Geometry] : Real[Fin n, Fin 3] * Edges[m] -> Support[n, m](k)

export family Problem : Type deriving (Eq)
    constructor InvalidEdge : Problem
    constructor EmptyRegion : Problem
    constructor InvalidPrecision : Problem

export define valid_edges[n : Nat, m : Nat](edges : Edges[m]) : Bool !{} =
    let bound <- Math.inf()
    let units = for u : Fin n. u
    let size = length(units)
    let count = sum over e : Fin m. real(edges.first[e] >= 0 && edges.first[e] < size && edges.second[e] >= 0 && edges.second[e] < size && edges.first[e] != edges.second[e] && edges.weight[e] >= 0.0 && edges.weight[e] < bound)
    return count == real(length(edges.first))
```

## Averages over regions

Let $M_{ri}$ be true if location $i$ belongs to region $r$, and let $n_r = \sum_i M_{ri}$ be the number of locations in the region. `aggregation_matrix` returns

$$W_{ri} = \frac{M_{ri}}{n_r},$$

so that each row of $W$ sums to one and $(Wy)_r$ is the mean of $y$ over region $r$. `aggregate` applies $W$ to an array with one row for each location and one column for each time, which yields one row for each region.

Regions may overlap, and they need not cover every location. A region without any locations has no mean, and both functions then return `Err(EmptyRegion)`. Neither function inspects the values, so a non-finite value at a location propagates to the mean of every region that contains it.

```qvr
export define aggregation_matrix[r : Nat, n : Nat](members : Bool[Fin r, Fin n]) : D.Result[Problem, Real[Fin r, Fin n]] !{} =
    let sizes = for region : Fin r. sum over location : Fin n. real(members[region, location])
    let nonempty = sum over region : Fin r. real(sizes[region] > 0.0)
    if nonempty == real(length(sizes)) then
        let weights = for region : Fin r, location : Fin n. real(members[region, location]) / sizes[region]
        return D.Ok(weights)
    else
        return D.Err(EmptyRegion)

export define aggregate[r : Nat, n : Nat, t : Nat](
    members : Bool[Fin r, Fin n], values : Real[Fin n, Fin t],
) : D.Result[Problem, Real[Fin r, Fin t]] !{} =
    let weights <- aggregation_matrix[r, n](members)
    case weights
        D.Ok(matrix) =>
            return D.Ok(matmul(matrix, values))
        D.Err(problem) =>
            return D.Err(problem)
```

## Example

Suppose that, of three locations, the first two form one region and the last two another, so that the middle location contributes to both means. With the values $(2, 4, 8)$ at the first time and $(4, 8, 12)$ at the second, the regional means are $(3, 6)$ at the first time and $(6, 10)$ at the second.

The test below checks these four means and the two row sums of $W$ by exact equality, which holds here because every quantity involved is a small dyadic rational. It also checks that a region with no members yields `EmptyRegion`.

```qvr
define regional_means() : Bool !{} =
    let members : Bool[Fin 2, Fin 3] = [[true, true, false], [false, true, true]]
    let weights <- aggregation_matrix[2, 3](members)
    let means <- aggregate[2, 3, 2](members, [[2.0, 4.0], [4.0, 8.0], [8.0, 12.0]])
    case (weights, means)
        (D.Ok(w), D.Ok(y)) =>
            return sum(w[0]) == 1.0 && sum(w[1]) == 1.0 && y[0, 0] == 3.0 && y[0, 1] == 6.0 && y[1, 0] == 6.0 && y[1, 1] == 10.0
        _ =>
            return false

define rejects_empty_region() : Bool !{} =
    let weights <- aggregation_matrix[1, 2]([[false, false]])
    case weights
        D.Ok(_) =>
            return false
        D.Err(problem) =>
            return problem == EmptyRegion

test "regional aggregation normalizes each nonempty row" [numbers=float64] =
    expect regional_means()
    expect rejects_empty_region()
```
