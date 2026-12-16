# Units, edges, and aggregation

A volume, a surface, and a collection of parcels each have one coordinate
triplet per unit. An edge joins two distinct units and carries a
nonnegative finite weight. Repeated edges contribute their weights
additively.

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

A membership matrix has one row per region and one column per unit. Each
included unit receives weight $1/n_r$ in a region of size $n_r$. The
weighted sum thus gives the region mean, and a unit may contribute to
more than one region. An empty region has no mean.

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

## Tests

The first two units give the first regional mean, and the last two give
the second. The second unit belongs to both regions. Each row of the
aggregation matrix sums to one.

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
