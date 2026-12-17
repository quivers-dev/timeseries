---
title: "Locations and regions"
description: "Locations with coordinates and weighted neighbor edges for volumes, surfaces, or parcels, and matrices that average values over regions."
---

The locations at which a quantity is measured or estimated may be voxels in a volume, vertices on the cortical surface, or parcels that each combine many of these. This module represents them in one way, so that the [priors](priors.qvr.md) do not depend on which is used.

## Locations and neighbors

A `Support`, constructed by `SpatialSupport`, gives three coordinates for each of $n$ locations and a list of $m$ edges. An edge $e$ joins two different locations and has a finite weight $w_e \geq 0$, which states how strongly the two should resemble each other. If a pair is listed more than once, the weights add. The type records whether the support is a volume, a surface, or a set of parcels.

`valid_edges` checks that every edge satisfies these conditions.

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

Let $M_{ri}$ be true if location $i$ belongs to region $r$, and let $n_r$ be the number of locations in the region. `aggregation_matrix` returns

$$W_{ri} = \frac{M_{ri}}{n_r},$$

so that $(Wy)_r$ is the mean of $y$ over region $r$. `aggregate` applies it to a value at each location and time. Regions may overlap, and they need not cover every location. A region without any locations has no mean, and the functions then return the error `EmptyRegion`.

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

Of three locations, the first two form one region and the last two another, so the middle location contributes to both means.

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
