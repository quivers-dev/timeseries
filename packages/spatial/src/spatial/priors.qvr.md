---
title: "Spatial priors"
description: "Precision matrices for intrinsic and proper conditional autoregressions, and an SPDE-derived Gaussian field prior on a weighted graph."
---

Some Gaussian priors on a map make the value at each location depend directly only on the values at its neighbors. A Gaussian prior on a map $x$ can be specified by its precision matrix $Q$, the inverse of the covariance, and for $i \neq j$ the entry $Q_{ij}$ is zero exactly when $x_i$ and $x_j$ are independent given all the other values ([Rue and Held, 2005](https://doi.org/10.1201/9780203492024)). A prior with this local dependence, which Rue and Held term a Gaussian Markov random field, thus has a precision whose nonzero off-diagonal entries lie on the edges of a graph.

This module constructs three such precisions from the edges of a [support](support.qvr.md): the intrinsic conditional autoregression, the proper conditional autoregression, and a precision that [Lindgren et al. (2011)](https://doi.org/10.1111/j.1467-9868.2011.00777.x) derive from a stochastic partial differential equation. The nonzero off-diagonal entries of the two autoregressive precisions lie on the edges of the support. The third precision is a product of two matrices with that pattern, and so its graph also joins two locations that share a neighbor.

Each precision is returned as a dense matrix, with the neighbor structure visible only in its pattern of zeros.

## The graph Laplacian

Let $A_{ij}$ be the total weight of the edges between $i$ and $j$, and let $D$ be the diagonal matrix of degrees $D_{ii} = \sum_j A_{ij}$. The graph Laplacian $L = D - A$ has the quadratic form

$$x^{\mathsf T} L x = \sum_{e = \{i, j\}} w_e\, (x_i - x_j)^2,$$

which is nonnegative and is small when neighbors have similar values.

`graph_laplacian[n, m]` computes $D - A$ directly. `segment_sum` adds the weight of each edge to the degrees of its two ends. `scatter_add` adds the same weight to the row of a matrix for the edge's first end, at the column of its second end, and the sum of this matrix and its transpose is the symmetric adjacency $A$. Equivalently, $L = B^{\mathsf T} \operatorname{diag}(w) B$, where $B$ has a row for each edge with $+1$ and $-1$ at its two ends, and a property in the Examples section compares the two forms.

The function returns `Err(InvalidEdge)` unless [`valid_edges`](support.qvr.md) accepts the edges. A location that no edge touches is allowed, and its row and column of $L$ are zero.

## Conditional autoregressions

The intrinsic conditional autoregression has precision $\tau L$. Given the other values, each value with positive degree is normal around the weighted mean of its neighbors, with precision $\tau D_{ii}$. The prior says nothing about the overall level, since adding a constant to all the values in a connected part of the graph leaves the quadratic form unchanged. Its precision is thus singular, and the prior is improper.

With unit weights, the quadratic form of $L$ is the sum of squared differences over neighboring pairs in the density of PyMC's [`ICAR`](https://www.pymc.io/projects/docs/en/stable/api/distributions/generated/pymc.ICAR.html) distribution. That density also has a term that holds the sum of the values near zero, and so it constrains the overall level that $\tau L$ leaves free.

The proper conditional autoregression has precision $\tau(D - \rho A)$ with $|\rho| < 1$, which is strictly diagonally dominant, and so positive definite, when every location has positive degree. Given the other values,

$$x_i \mid x_{-i} \sim \mathcal{N}\!\Big( \rho \sum_j \frac{A_{ij}}{D_{ii}}\, x_j,\; \frac{1}{\tau D_{ii}} \Big).$$

In the code below, $\tau$ is `scale` and $\rho$ is `correlation`. `icar_precision` returns `Err(InvalidPrecision)` unless `scale` is finite and positive, and otherwise passes on the result of `graph_laplacian`. It does not require the graph to be connected.

`proper_car_precision` uses the identity $D - \rho A = \rho L + (1 - \rho) D$, reading $D$ from the diagonal of $L$. It returns `Err(InvalidPrecision)` unless `scale` is finite and positive and $|\rho| < 1$, and it returns the same error if the support is empty or some location has zero degree, which includes a location whose edges all have zero weight.

```qvr
import std.data as D
import std.math as Math
import spatial.support as S
import std.weights as weights

export define graph_laplacian[n : Nat, m : Nat](edges : S.Edges[m]) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let valid <- S.valid_edges[n, m](edges)
    if valid then
        let degree = segment_sum(edges.weight, edges.first, count=n) + segment_sum(edges.weight, edges.second, count=n)
        let rows = for e : Fin m, v : Fin n. edges.weight[e] * real(int(v) == edges.second[e])
        let ends = for e : Fin m, v : Fin n. edges.first[e]
        let empty = for u : Fin n, v : Fin n. 0.0
        let adjacency = scatter_add(empty, ends, rows, axis=0)
        return D.Ok(diag(degree) - adjacency - transpose(adjacency))
    else
        return D.Err(S.InvalidEdge)

export define icar_precision[n : Nat, m : Nat](edges : S.Edges[m], scale : Real) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let finite <- Math.finite(scale)
    if finite && scale > 0.0 then
        let graph <- graph_laplacian[n, m](edges)
        case graph
            D.Ok(laplacian) =>
                return D.Ok(scale * laplacian)
            D.Err(problem) =>
                return D.Err(problem)
    else
        return D.Err(S.InvalidPrecision)

export define proper_car_precision[n : Nat, m : Nat](edges : S.Edges[m], scale : Real, correlation : Real) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let finite <- Math.finite(scale)
    if finite && scale > 0.0 && abs(correlation) < 1.0 then
        let graph <- graph_laplacian[n, m](edges)
        case graph
            D.Ok(laplacian) =>
                let degrees = diagonal(laplacian)
                let populated = sum over u : Fin n. real(degrees[u] > 0.0)
                let size = length(degrees)
                if size > 0 && populated == real(size) then
                    let degree = for u : Fin n, v : Fin n. select(u == v, laplacian[u, u], 0.0)
                    return D.Ok(scale * (correlation * laplacian + (1.0 - correlation) * degree))
                else
                    return D.Err(S.InvalidPrecision)
            D.Err(problem) =>
                return D.Err(problem)
    else
        return D.Err(S.InvalidPrecision)
```


## A prior based on a differential equation

The two priors above are defined on the graph, and so the field they describe changes with how finely the space is divided. [Lindgren et al. (2011)](https://doi.org/10.1111/j.1467-9868.2011.00777.x) instead start from a continuous field, defined by a stochastic partial differential equation, and derive the precision of its values on a mesh. For the operator $\kappa^2 - \Delta$ driven by white noise, the precision takes the form

$$
Q=\tau^2\, (\kappa^2 C + L)\, C^{-1}\, (\kappa^2 C + L),
$$

where $C$ is a diagonal matrix with the volume, or area, that each location represents, and $L$ is a discrete version of $-\Delta$. A larger $\kappa$ gives a field whose correlation decays over a shorter distance.

`spde_precision` computes $Q$ from the masses on the diagonal of $C$ and the weighted edges of the graph, with the graph Laplacian in the place of $L$. In the code, $\tau$ is `scale`. The function forms $W = \tau\, C^{-1/2} (\kappa^2 C + L)$ and returns $W^{\mathsf T} W$, which equals $Q$ because $\kappa^2 C + L$ is symmetric.

The result approximates the continuous field only if the edge weights are chosen to discretize $-\Delta$, for instance by finite elements, and the function cannot check this. With other weights, $Q$ is still a valid prior on the graph: it is positive definite for positive masses, $\kappa$, and $\tau$, and under it the components of $(\kappa^2 C + L)x$ are independent with variances $C_{ii}/\tau^2$.

`spde_precision` returns `Err(InvalidPrecision)` unless there is at least one location, every mass is finite and positive, and `kappa` and `scale` are finite and positive. An invalid edge yields `Err(InvalidEdge)`.

```qvr
export define spde_precision[n : Nat, m : Nat](
    edges : S.Edges[m], mass : Real[Fin n], kappa : Real, scale : Real,
) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let finite_kappa <- Math.finite(kappa)
    let finite_scale <- Math.finite(scale)
    let bound <- Math.inf()
    let valid_mass = sum over i : Fin n. real(mass[i] > 0.0 && mass[i] < bound)
    let size = length(mass)
    if size > 0 && valid_mass == real(size) && finite_kappa && kappa > 0.0 && finite_scale && scale > 0.0 then
        let graph <- graph_laplacian[n, m](edges)
        case graph
            D.Ok(laplacian) =>
                let shifted = for i : Fin n, j : Fin n. laplacian[i, j] + select(i == j, kappa * kappa * mass[i], 0.0)
                let whitened = for i : Fin n, j : Fin n. scale * shifted[i, j] / sqrt(mass[i])
                return D.Ok(matmul(transpose(whitened), whitened))
            D.Err(problem) =>
                return D.Err(problem)
    else
        return D.Err(S.InvalidPrecision)
```

## Examples

Consider a path of three locations with unit weights, whose degrees are $(1, 2, 1)$. The rows of the intrinsic precision sum to zero, and its entry between the first two locations is $-1$ at $\tau = 1$. With $\tau = 2$, the middle diagonal entry of the proper precision is $\tau D_{11} = 2 \times 2 = 4$, a value that does not depend on $\rho$.

The test below has three parts. The first checks these values by exact equality, and it checks that the Cholesky factor of the proper precision at $\rho = 1/2$ reproduces the matrix to within $10^{-12}$ in summed absolute error, which supports positive definiteness for this one matrix. The second checks that, when the third location has no edge, `proper_car_precision` returns `InvalidPrecision`.

The third part compares every entry of the proper precision at $\tau = 2$ and $\rho = 1/4$ with $\tau(D - \rho A)$, whose off-diagonal entries are $-1/2$, by exact equality. At this value of $\rho$ the expected entries differ from those that $1 - \rho$ would give.

```qvr
define path_precisions() : Bool !{} =
    let path : S.Edges[2] = {first = [0, 1], second = [1, 2], weight = [1.0, 1.0]}
    let intrinsic <- icar_precision[3, 2](path, 1.0)
    let proper <- proper_car_precision[3, 2](path, 2.0, 0.5)
    case (intrinsic, proper)
        (D.Ok(a), D.Ok(b)) =>
            let chol = cholesky(b)
            let reconstructed = matmul(chol, transpose(chol))
            let row_errors = sum(abs(reconstructed - b))
            let residual = sum(row_errors)
            return sum(a[0]) == 0.0 && sum(a[1]) == 0.0 && sum(a[2]) == 0.0 && a[0, 1] == -1.0 && b[1, 1] == 4.0 && residual < 1e-12
        _ =>
            return false

define rejects_isolated_unit() : Bool !{} =
    let path : S.Edges[1] = {first = [0], second = [1], weight = [1.0]}
    let proper <- proper_car_precision[3, 1](path, 1.0, 0.5)
    case proper
        D.Ok(_) =>
            return false
        D.Err(problem) =>
            return problem == S.InvalidPrecision

define path_proper_entries() : Bool !{} =
    let path : S.Edges[2] = {first = [0, 1], second = [1, 2], weight = [1.0, 1.0]}
    let proper <- proper_car_precision[3, 2](path, 2.0, 0.25)
    case proper
        D.Ok(b) =>
            let expected : Real[Fin 3, Fin 3] = [[2.0, -0.5, 0.0], [-0.5, 4.0, -0.5], [0.0, -0.5, 2.0]]
            let error = sum over i : Fin 3. sum over j : Fin 3. abs(b[i, j] - expected[i, j])
            return error == 0.0
        D.Err(_) =>
            return false

test "the intrinsic and proper precisions use the path Laplacian" [numbers=float64] =
    expect path_precisions()
    expect rejects_isolated_unit()
    expect path_proper_entries()
```


For a single edge of unit weight between locations with masses 2 and 3, $\kappa = 2$ gives

$$\kappa^2 C + L = \begin{pmatrix} 9 & -1\\ -1 & 13\end{pmatrix}, \qquad Q = \frac{1}{24} \begin{pmatrix} 245 & -53\\ -53 & 341 \end{pmatrix}$$

at $\tau = 1/2$. The test compares all four entries with these values to a summed absolute tolerance of $10^{-12}$, and it checks that a mass of zero yields `InvalidPrecision`.

```qvr
define known_mass_precision() : Bool !{} =
    let edge : S.Edges[1] = {first = [0], second = [1], weight = [1.0]}
    let answer <- spde_precision[2, 1](edge, [2.0, 3.0], 2.0, 0.5)
    let invalid <- spde_precision[2, 1](edge, [0.0, 3.0], 2.0, 0.5)
    case (answer, invalid)
        (D.Ok(precision), D.Err(problem)) =>
            let expected : Real[Fin 2, Fin 2] = [[245.0, -53.0], [-53.0, 341.0]]
            let error = sum over i : Fin 2. sum over j : Fin 2. abs(precision[i, j] - expected[i, j] / 24.0)
            return error < 1e-12 && problem == S.InvalidPrecision
        _ =>
            return false

test "the mass-weighted precision matches a direct two-unit calculation" [numbers=float64] =
    expect known_mass_precision()
```

The intrinsic prior relies on three facts about the graph Laplacian. First, its rows sum to zero. Second, and as a consequence, the quadratic form $x^{\mathsf T} L x$ does not change when a constant is added to $x$. Third, two edges between the same pair of locations act as one edge with the sum of their weights.

The properties below check these facts, and the equality of $D - A$ with the incidence form $B^{\mathsf T} \operatorname{diag}(w) B$, in floating point with generated weights made nonnegative by an absolute value. The first two properties use a path of three locations in which the edge between the first two is listed twice. The third draws its four edges among four locations from three fixed lists of first ends and three of second ends. Some of the nine combinations contain a self-loop, and `graph_laplacian` then returns an error, which the property accepts only when a self-loop is present.

Each property runs 60 cases with a tolerance of $10^{-9}$ scaled by the size of the quantities compared, apart from the row sums, which are held to $10^{-9}$ absolutely. The properties thus support the three facts for these graphs and this generator, and the general statements follow from the definition of $L$.

```qvr
define laplacian_of(first : Int[Fin 3], second : Int[Fin 3], weight : Real[Fin 3]) : Real[Fin 3, Fin 3] !{} =
    let edges : S.Edges[3] = {first = first, second = second, weight = weight}
    let graph <- graph_laplacian[3, 3](edges)
    case graph
        D.Ok(laplacian) =>
            return laplacian
        D.Err(_) =>
            let missing <- Math.nan()
            return for i : Fin 3, j : Fin 3. missing

define shift_invariant(weight : Real[Fin 3], state : Real[Fin 3], shift : Real) : Bool !{} =
    let laplacian <- laplacian_of([0, 1, 0], [1, 2, 1], abs(weight))
    let moved = state + shift
    let before = sum(state * matmul(laplacian, state))
    let after = sum(moved * matmul(laplacian, moved))
    let rows = sum(laplacian, axis=1)
    return abs(after - before) <= 1e-9 * (1.0 + abs(before)) && max(abs(rows)) <= 1e-9

property "the Laplacian's rows sum to zero and its energy ignores a common shift" [numbers=float64, cases=60, seed=13] forall (weight : Real[Fin 3], state : Real[Fin 3], shift : Real) =
    expect shift_invariant(weight, state, shift)

define duplicates_add(weight : Real[Fin 3]) : Bool !{} =
    let w = abs(weight)
    let split <- laplacian_of([0, 1, 0], [1, 2, 1], w)
    let merged <- laplacian_of([0, 1, 0], [1, 2, 1], [w[0] + w[2], w[1], 0.0])
    return max(max(abs(split - merged))) <= 1e-9 * (1.0 + sum(w))

property "two edges between one pair act as one edge with the summed weight" [numbers=float64, cases=60, seed=17] forall (weight : Real[Fin 3]) =
    expect duplicates_add(weight)

define incidence_form(first : Int[Fin 4], second : Int[Fin 4], weight : Real[Fin 4]) : Bool !{} =
    let edges : S.Edges[4] = {first = first, second = second, weight = abs(weight)}
    let graph <- graph_laplacian[4, 4](edges)
    let incidence = for e : Fin 4, u : Fin 4. real(int(u) == first[e]) - real(int(u) == second[e])
    let weighted = for e : Fin 4, u : Fin 4. abs(weight[e]) * incidence[e, u]
    let expected = matmul(transpose(incidence), weighted)
    case graph
        D.Ok(laplacian) =>
            return max(max(abs(laplacian - expected))) <= 1e-9 * (1.0 + sum(abs(weight)))
        D.Err(_) =>
            let loops = for e : Fin 4. real(first[e] == second[e])
            return sum(loops) > 0.0

property "degrees minus adjacency equal the weighted incidence form" [numbers=float64, cases=60, seed=31] forall (first : Int[Fin 4] in [[0, 1, 2, 0], [0, 0, 3, 1], [3, 2, 1, 1]], second : Int[Fin 4] in [[1, 2, 3, 3], [1, 1, 2, 2], [0, 1, 0, 3]], weight : Real[Fin 4]) =
    expect incidence_form(first, second, weight)
```


## The family of field priors

The three constructions are instances of one family: each takes the edges of a support and its own parameters to a precision on the locations. The signature `FieldPrior` states that family, with parameters indexed by the number of locations, since the masses of the SPDE prior have one entry per location. Its instances are `Intrinsic`, `ProperCar` and `Spde`, whose `precision` operations call the three functions above.

Each prior also states, as `levels`, the orthogonal projector onto the null space of its precision. The projector is zero for the proper and SPDE priors. For the intrinsic prior it is `level_projector`, which projects onto the fields that are constant on each part of the graph that edges of positive weight connect: its entry for two locations is the reciprocal of the size of their part when they lie in one part, and zero otherwise. `level_projector` returns `Err(InvalidEdge)` for edges that `graph_laplacian` refuses.

The program `field_law` scores a field with the density that [Rue and Held (2005)](https://doi.org/10.1201/9780203492024) give for a Gaussian Markov random field whose precision may be singular: $(2\pi)^{-(n-k)/2} \lvert Q\rvert^{*1/2} \exp(-x^{\mathsf T} Q x / 2)$, where $k$ is the dimension of the null space and $\lvert Q\rvert^*$ is the product of the nonzero eigenvalues of $Q$. It does so by observing the field, with its projection onto the null space removed, under the Gaussian law with precision $Q + 2\pi P$, where $P$ is the projector. For a proper prior this is the Gaussian density with precision $Q$.

`field_log_density` is written once against the signature. It builds the precision and the projector of the given instance, removes the projection from the field, and returns the log weight of `field_law`. It returns the `Problem` of the precision when the precision is refused, and otherwise that of the projector.

```qvr
object Map : FinSet 1

# The orthogonal projector onto the null space of the graph Laplacian. That
# null space is spanned by the indicators of the parts that edges of positive
# weight connect, so the projector's entry (u, v) is 1 / |part| when u and v
# lie in one part and 0 otherwise. Reachability is closed by n steps along
# linked pairs; an edge of zero weight links nothing.
export define level_projector[n : Nat, m : Nat](edges : S.Edges[m]) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let graph <- graph_laplacian[n, m](edges)
    case graph
        D.Ok(laplacian) =>
            let linked = for u : Fin n, v : Fin n. select(u == v || laplacian[u, v] < 0.0, 1.0, 0.0)
            let steps = for k : Fin n. int(k)
            let reach = fold(steps, linked, r -> k -> select(matmul(r, linked) > 0.0, 1.0, 0.0))
            let sizes = sum(reach, axis=1)
            return D.Ok(for u : Fin n, v : Fin n. reach[u, v] / sizes[u])
        D.Err(problem) =>
            return D.Err(problem)

export signature FieldPrior
    family Params[Location : Nat] : Type
    define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{}
    # The orthogonal projector onto the null space of the precision: the
    # directions along which the prior leaves the field free.
    define levels[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{}

export module Intrinsic : FieldPrior
    export family Params[Location : Nat] : Type = {scale : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        icar_precision[Location, Edge](edges, p.scale)
    export define levels[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        level_projector[Location, Edge](edges)

export module ProperCar : FieldPrior
    export family Params[Location : Nat] : Type = {scale : Real, correlation : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        proper_car_precision[Location, Edge](edges, p.scale, p.correlation)
    export define levels[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        return D.Ok(for u : Fin Location, v : Fin Location. 0.0)

export module Spde : FieldPrior
    export family Params[Location : Nat] : Type = {mass : Real[Fin Location], kappa : Real, scale : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        spde_precision[Location, Edge](edges, p.mass, p.kappa, p.scale)
    export define levels[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        return D.Ok(for u : Fin Location, v : Fin Location. 0.0)

# The density of Rue and Held (2005) for a Gaussian Markov random field of
# precision Q whose null space has the projector P and dimension k:
# (2 pi)^(-(n - k) / 2) |Q|*^(1/2) exp(-x' Q x / 2), with |Q|* the product of
# the nonzero eigenvalues of Q. It is the Gaussian density with precision
# Q + 2 pi P at the contrast x - P x: on the free directions that law has
# variance 1 / (2 pi), whose density at zero is one, and on the rest it is the
# prior. With P = 0 it is the Gaussian density with precision Q at x.
program field_law[Location : Nat](contrast : Real[Fin Location], precision : Real[Fin Location, Fin Location], levels : Real[Fin Location, Fin Location]) : Map -> Real 1
    let turn <- Math.tau()
    let origin = 0.0 * contrast
    let joined = precision + turn * levels
    observe contrast <- MultivariateNormal(loc=origin, precision_matrix=joined)
    return contrast

export field_law

define field_run[Location : Nat](contrast : Real[Fin Location], precision : Real[Fin Location, Fin Location], levels : Real[Fin Location, Fin Location]) : Real[Fin Location] * LogWeight !{} =
    handle score with weights.weigh in
        field_law[Location](contrast, precision, levels)

export define field_log_density[Location : Nat, Edge : Nat](module P : FieldPrior, edges : S.Edges[Edge], p : P.Params[Location], field : Real[Fin Location]) : D.Result[S.Problem, Real] !{} =
    let built <- P.precision[Location, Edge](edges, p)
    let free <- P.levels[Location, Edge](edges, p)
    case (built, free)
        (D.Ok(precision), D.Ok(levels)) =>
            let contrast = field - matmul(levels, field)
            let run <- field_run[Location](contrast, precision, levels)
            return D.Ok(weight_value(run[1]))
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)
```

The three properties below each check one statement of the sections above for one instance, against a value derived without the Gaussian density of the precision. Each runs 40 cases with generated fields, with the remaining arguments taken from the listed values, to a tolerance of $10^{-9}$ scaled by the size of the quantities compared.

The first checks that the intrinsic quadratic form on a path of three locations is unchanged by a common shift of the field. The second checks that, under the proper prior on the same path, replacing the middle value changes the log density by the change in the log density of its normal full conditional. The third uses the fact that, under the SPDE prior, the components of $(\kappa^2 C + L)x$ are independent normals with variances $C_{ii}/\tau^2$, so that the field's log density is theirs plus $\log\lvert\det(\kappa^2 C + L)\rvert$, and it checks this equality on two locations with masses 2 and 3.

```qvr
define intrinsic_level(field : Real[Fin 3], shift : Real, scale : Real) : Bool !{} =
    let path : S.Edges[2] = {first = [0, 1], second = [1, 2], weight = [1.0, 2.0]}
    let built <- Intrinsic.precision[3, 2](path, {scale = scale})
    let moved = field + shift
    case built
        D.Ok(q) =>
            let before = sum(field * matmul(q, field))
            let after = sum(moved * matmul(q, moved))
            return abs(before - after) <= 1e-9 * (1.0 + abs(before) + shift * shift)
        D.Err(_) =>
            return false

property "the intrinsic prior does not see the level of a connected field" [numbers=float64, cases=40, seed=43] forall (field : Real[Fin 3], shift : Real in [-5, 0, 1/2, 30], scale : Real in [1/2, 1, 4]) =
    expect intrinsic_level(field, shift, scale)

define full_conditional(field : Real[Fin 3], replacement : Real, scale : Real, correlation : Real) : Bool !{} =
    let path : S.Edges[2] = {first = [0, 1], second = [1, 2], weight = [1.0, 2.0]}
    let p : ProperCar.Params[3] = {scale = scale, correlation = correlation}
    let changed = for i : Fin 3. select(int(i) == 1, replacement, field[i])
    let before <- field_log_density[3, 2](ProperCar, path, p, field)
    let after <- field_log_density[3, 2](ProperCar, path, p, changed)
    let degree = 3.0
    let center = correlation * (1.0 * field[0] + 2.0 * field[2]) / degree
    let spread = 1.0 / sqrt(scale * degree)
    let expected = weight_value(log_prob(Normal(loc=center, scale=spread), replacement)) - weight_value(log_prob(Normal(loc=center, scale=spread), field[1]))
    case (before, after)
        (D.Ok(a), D.Ok(b)) =>
            return abs((b - a) - expected) <= 1e-9 * (1.0 + abs(a) + abs(b))
        _ =>
            return false

property "a proper prior changes with one value as that value's full conditional does" [numbers=float64, cases=40, seed=47] forall (field : Real[Fin 3], replacement : Real in [-2, 0, 1/3, 4], scale : Real in [1/2, 2], correlation : Real in [-9/10, 0, 1/2, 99/100]) =
    expect full_conditional(field, replacement, scale, correlation)

define spde_innovations(field : Real[Fin 2], kappa : Real, scale : Real) : Bool !{} =
    let edge : S.Edges[1] = {first = [0], second = [1], weight = [1.0]}
    let mass = [2.0, 3.0]
    let p : Spde.Params[2] = {mass = mass, kappa = kappa, scale = scale}
    let density <- field_log_density[2, 1](Spde, edge, p, field)
    let operator = [[kappa * kappa * 2.0 + 1.0, -1.0], [-1.0, kappa * kappa * 3.0 + 1.0]]
    let innovation = matmul(operator, field)
    let first = weight_value(log_prob(Normal(loc=0.0, scale=sqrt(2.0) / scale), innovation[0]))
    let second = weight_value(log_prob(Normal(loc=0.0, scale=sqrt(3.0) / scale), innovation[1]))
    let jacobian = log(abs(operator[0, 0] * operator[1, 1] - operator[0, 1] * operator[1, 0]))
    let expected = first + second + jacobian
    case density
        D.Ok(value) =>
            return abs(value - expected) <= 1e-9 * (1.0 + abs(expected))
        D.Err(_) =>
            return false

property "the SPDE field is a linear image of independent innovations" [numbers=float64, cases=40, seed=53] forall (field : Real[Fin 2], kappa : Real in [1/2, 1, 2, 5], scale : Real in [1/4, 1, 3]) =
    expect spde_innovations(field, kappa, scale)
```

## The intrinsic density

The two properties below check the intrinsic density against values computed from the differences along the edges, without its precision. On a tree, $x^{\mathsf T} L x$ is the weighted sum of squared differences along the edges, and the differences of a field on a tree with $n$ locations are coordinates of the space orthogonal to the constant field in which the volume element scales by $\sqrt{n}$. The intrinsic density is thus the product of independent normal densities of the edge differences, with precisions $\tau w_e$, times $\sqrt{n}$.

The first property checks this product on a star of four locations with weights $1$, $2$ and $1/2$. A graph of separate parts gives the product of the parts' densities, an isolated location contributes nothing, and an edge of zero weight joins nothing. The second property checks these three statements on five locations that form two pairs and an isolated location, where the edge between the pairs has zero weight, and it checks that the density is unchanged when each part is moved by its own generated level. Each property runs 40 cases to a tolerance of $10^{-9}$ scaled by the size of the quantities compared.

The test then compares the density on a graph with a cycle, to within $10^{-12}$, with a value that `checks/test_intrinsic_density.py` computes from the eigenvalues of the precision and that shares no code with the projector or the Gaussian law of `field_law`.

```qvr
define star_density(field : Real[Fin 4], scale : Real) : Bool !{} =
    let star : S.Edges[3] = {first = [0, 0, 0], second = [1, 2, 3], weight = [1.0, 2.0, 0.5]}
    let density <- field_log_density[4, 3](Intrinsic, star, {scale = scale}, field)
    let a = weight_value(log_prob(Normal(loc=0.0, scale=1.0 / sqrt(scale * 1.0)), field[1] - field[0]))
    let b = weight_value(log_prob(Normal(loc=0.0, scale=1.0 / sqrt(scale * 2.0)), field[2] - field[0]))
    let c = weight_value(log_prob(Normal(loc=0.0, scale=1.0 / sqrt(scale * 0.5)), field[3] - field[0]))
    let expected = a + b + c + 0.5 * log(4.0)
    case density
        D.Ok(value) =>
            return abs(value - expected) <= 1e-9 * (1.0 + abs(expected))
        D.Err(_) =>
            return false

property "on a tree the intrinsic density is that of independent edge differences" [numbers=float64, cases=40, seed=59] forall (field : Real[Fin 4], scale : Real in [1/4, 1, 3]) =
    expect star_density(field, scale)

define parted_density(field : Real[Fin 5], levels : Real[Fin 3], scale : Real) : Bool !{} =
    let parts : S.Edges[3] = {first = [0, 1, 2], second = [1, 2, 3], weight = [1.0, 0.0, 2.0]}
    let p : Intrinsic.Params[5] = {scale = scale}
    let moved = [field[0] + levels[0], field[1] + levels[0], field[2] + levels[1], field[3] + levels[1], field[4] + levels[2]]
    let density <- field_log_density[5, 3](Intrinsic, parts, p, field)
    let shifted <- field_log_density[5, 3](Intrinsic, parts, p, moved)
    let a = weight_value(log_prob(Normal(loc=0.0, scale=1.0 / sqrt(scale * 1.0)), field[1] - field[0]))
    let b = weight_value(log_prob(Normal(loc=0.0, scale=1.0 / sqrt(scale * 2.0)), field[3] - field[2]))
    let expected = a + b + 0.5 * log(2.0) + 0.5 * log(2.0)
    case (density, shifted)
        (D.Ok(value), D.Ok(moved_value)) =>
            return abs(value - expected) <= 1e-9 * (1.0 + abs(expected)) && abs(moved_value - expected) <= 1e-9 * (1.0 + abs(expected) + sum(abs(levels)))
        _ =>
            return false

property "separate parts multiply, and each part's level is free" [numbers=float64, cases=40, seed=61] forall (field : Real[Fin 5], levels : Real[Fin 3], scale : Real in [1/2, 1, 5]) =
    expect parted_density(field, levels, scale)

define cycle_density() : Bool !{} =
    let graph : S.Edges[4] = {first = [0, 1, 0, 2], second = [1, 2, 2, 3], weight = [1.0, 2.0, 3.0, 0.5]}
    let density <- field_log_density[4, 4](Intrinsic, graph, {scale = 1.5}, [0.3, -1.2, 0.8, 2.0])
    case density
        D.Ok(value) =>
            return abs(value - (-9.393096710772614)) <= 1e-12
        D.Err(_) =>
            return false

test "the intrinsic density on a graph with a cycle matches its eigenvalue form" [numbers=float64] =
    expect cycle_density()
```

`prior_laws` states four laws of every field prior once against the signature, and three properties run it at the three instances on 30 cases each. The laws are that (i) the precision is symmetric; (ii) the stated levels form a symmetric idempotent matrix that the precision annihilates; (iii) the precision plus the levels is positive definite, so that the levels span the whole null space; and (iv) the log density does not change when the field moves along the levels. The intrinsic instance is run on the five locations in three parts used above, the proper instance on a weighted path of three locations, and the SPDE instance on two locations.

```qvr
define prior_laws[L : Nat, E : Nat](module P : FieldPrior, edges : S.Edges[E], p : P.Params[L], field : Real[Fin L], shift : Real[Fin L]) : Bool !{} =
    let built <- P.precision[L, E](edges, p)
    let free <- P.levels[L, E](edges, p)
    case (built, free)
        (D.Ok(q), D.Ok(levels)) =>
            let moved = field + matmul(levels, shift)
            let before <- field_log_density[L, E](P, edges, p, field)
            let after <- field_log_density[L, E](P, edges, p, moved)
            let size = 1.0 + max(max(abs(q)))
            let symmetric = max(max(abs(q - transpose(q)))) <= 1e-12 * size
            let projector = max(max(abs(matmul(levels, levels) - levels))) <= 1e-12 && max(max(abs(levels - transpose(levels)))) <= 1e-12
            let annihilated = max(max(abs(matmul(q, levels)))) <= 1e-12 * size
            let completed = q + levels
            let spectrum = eigvalsh(completed)
            let definite = spectrum[0] > 1e-9 * size
            case (before, after)
                (D.Ok(a), D.Ok(b)) =>
                    return symmetric && projector && annihilated && definite && abs(b - a) <= 1e-9 * (1.0 + abs(a) + sum(abs(shift)))
                _ =>
                    return false
        _ =>
            return false

define intrinsic_laws(field : Real[Fin 5], shift : Real[Fin 5], scale : Real) : Bool !{} =
    let parts : S.Edges[3] = {first = [0, 1, 2], second = [1, 2, 3], weight = [1.0, 0.0, 2.0]}
    prior_laws[5, 3](Intrinsic, parts, {scale = scale}, field, shift)

define proper_laws(field : Real[Fin 3], shift : Real[Fin 3], correlation : Real) : Bool !{} =
    let path : S.Edges[2] = {first = [0, 1], second = [1, 2], weight = [1.0, 2.0]}
    prior_laws[3, 2](ProperCar, path, {scale = 2.0, correlation = correlation}, field, shift)

define spde_laws(field : Real[Fin 2], shift : Real[Fin 2], kappa : Real) : Bool !{} =
    let edge : S.Edges[1] = {first = [0], second = [1], weight = [1.0]}
    prior_laws[2, 1](Spde, edge, {mass = [2.0, 3.0], kappa = kappa, scale = 0.5}, field, shift)

property "the intrinsic prior satisfies the field-prior laws" [numbers=float64, cases=30, seed=67] forall (field : Real[Fin 5], shift : Real[Fin 5], scale : Real in [1/2, 1, 4]) =
    expect intrinsic_laws(field, shift, scale)

property "the proper prior satisfies the field-prior laws" [numbers=float64, cases=30, seed=71] forall (field : Real[Fin 3], shift : Real[Fin 3], correlation : Real in [-9/10, 0, 1/2, 99/100]) =
    expect proper_laws(field, shift, correlation)

property "the SPDE prior satisfies the field-prior laws" [numbers=float64, cases=30, seed=73] forall (field : Real[Fin 2], shift : Real[Fin 2], kappa : Real in [1/2, 1, 2, 5]) =
    expect spde_laws(field, shift, kappa)
```

## References

- Lindgren, F., Rue, H., & Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: The stochastic partial differential equation approach. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 73(4), 423–498. [doi:10.1111/j.1467-9868.2011.00777.x](https://doi.org/10.1111/j.1467-9868.2011.00777.x)
- Rue, H., & Held, L. (2005). *Gaussian Markov random fields: Theory and applications*. Chapman and Hall/CRC. [doi:10.1201/9780203492024](https://doi.org/10.1201/9780203492024)
