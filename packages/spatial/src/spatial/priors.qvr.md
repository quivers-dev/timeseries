---
title: "Spatial priors"
description: "Precision matrices for intrinsic and proper conditional autoregressions, and an SPDE-derived Gaussian field prior on a weighted graph."
---

Some Gaussian priors on a map make the value at each location depend directly only on the values at its neighbors. A Gaussian prior on a map $x$ can be specified by its precision matrix $Q$, the inverse of the covariance, and for $i \neq j$ the entry $Q_{ij}$ is zero exactly when $x_i$ and $x_j$ are independent given all the other values ([Rue & Held, 2005](https://doi.org/10.1201/9780203492024)). A prior with this local dependence, which Rue and Held term a Gaussian Markov random field, thus has a precision whose nonzero off-diagonal entries lie on the edges of a graph.

This module constructs three such precisions from the edges of a [support](support.qvr.md): the intrinsic conditional autoregression, the proper conditional autoregression, and a precision that [Lindgren et al. (2011)](https://doi.org/10.1111/j.1467-9868.2011.00777.x) derive from a stochastic partial differential equation. Each is returned as a dense matrix, with the neighbor structure visible only in its pattern of zeros.

## The graph Laplacian

Let $A_{ij}$ be the total weight of the edges between $i$ and $j$, and let $D$ be the diagonal matrix of degrees $D_{ii} = \sum_j A_{ij}$. The graph Laplacian $L = D - A$ has the quadratic form

$$x^{\mathsf T} L x = \sum_{e = \{i, j\}} w_e\, (x_i - x_j)^2,$$

which is nonnegative and is small when neighbors have similar values.

`graph_laplacian[n, m]` computes $D - A$ directly. `segment_sum` adds the weight of each edge to the degrees of its two ends. `scatter_add` adds the same weight to the row of a matrix for the edge's first end, at the column of its second end, and the sum of this matrix and its transpose is the symmetric adjacency $A$. Equivalently, $L = B^{\mathsf T} \operatorname{diag}(w) B$, where $B$ has a row for each edge with $+1$ and $-1$ at its two ends, and a property at the end of this module compares the two forms.

The function returns `Err(InvalidEdge)` unless [`valid_edges`](support.qvr.md) accepts the edges. A location that no edge touches is allowed, and its row and column of $L$ are zero.

## Conditional autoregressions

The intrinsic conditional autoregression has precision $\tau L$. Given the other values, each value with positive degree is normal around the weighted mean of its neighbors, with precision $\tau D_{ii}$. The prior says nothing about the overall level, since adding a constant to all the values in a connected part of the graph leaves the quadratic form unchanged. Its precision is thus singular, and the prior is improper.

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
        let rows = for e : Fin m, v : Fin n. edges.weight[e] * real(v == edges.second[e])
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

The two priors above are defined on the graph, and so the field they describe changes with how finely the space is divided. Lindgren et al. (2011) instead start from a continuous field, defined by a stochastic partial differential equation, and derive the precision of its values on a mesh. For the operator $\kappa^2 - \Delta$ driven by white noise, the precision takes the form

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

The first test below checks these values by exact equality. It also checks that the Cholesky factor of the proper precision at $\rho = 1/2$ reproduces the matrix to within $10^{-12}$ in summed absolute error, which supports positive definiteness for this one matrix. It then compares every entry of the proper precision at $\tau = 2$ and $\rho = 1/4$ with $\tau(D - \rho A)$, whose off-diagonal entries are $-1/2$; this value of $\rho$ distinguishes $\rho$ from $1 - \rho$. A second helper checks that, when the third location has no edge, `proper_car_precision` returns `InvalidPrecision`.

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

Each property runs 60 cases with a tolerance of $10^{-9}$ scaled by the size of the quantities compared, apart from the row sums, which are held to $10^{-9}$ absolutely. The properties thus support the three facts for these graphs and this generator; the general statements follow from the definition of $L$.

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
    let incidence = for e : Fin 4, u : Fin 4. real(u == first[e]) - real(u == second[e])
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

The three constructions are instances of one family: each takes the edges of a support and its own parameters to a precision on the locations. The signature `FieldPrior` states that family, with parameters indexed by the number of locations, since the masses of the SPDE prior have one entry per location. `field_log_density` is written once against the signature. It runs `field_law`, the program that observes a field under the Gaussian law with the prior's precision, and so it needs a positive definite precision: the proper and SPDE priors give one, while the intrinsic prior's precision is singular.

```qvr
object Map : FinSet 1

export signature FieldPrior
    family Params[Location : Nat] : Type
    define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{}

export module Intrinsic : FieldPrior
    export family Params[Location : Nat] : Type = {scale : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        icar_precision[Location, Edge](edges, p.scale)

export module ProperCar : FieldPrior
    export family Params[Location : Nat] : Type = {scale : Real, correlation : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        proper_car_precision[Location, Edge](edges, p.scale, p.correlation)

export module Spde : FieldPrior
    export family Params[Location : Nat] : Type = {mass : Real[Fin Location], kappa : Real, scale : Real}
    export define precision[Location : Nat, Edge : Nat](edges : S.Edges[Edge], p : Params[Location]) : D.Result[S.Problem, Real[Fin Location, Fin Location]] !{} =
        spde_precision[Location, Edge](edges, p.mass, p.kappa, p.scale)

program field_law[Location : Nat](field : Real[Fin Location], precision : Real[Fin Location, Fin Location]) : Map -> Map
    let origin = 0.0 * field
    observe field <- MultivariateNormal(loc=origin, precision_matrix=precision)
    return field

export field_law

define field_run[Location : Nat](field : Real[Fin Location], precision : Real[Fin Location, Fin Location]) : Real[Fin Location] * LogWeight !{} =
    handle score with weights.weigh in
        field_law[Location](field, precision)

export define field_log_density[Location : Nat, Edge : Nat](module P : FieldPrior, edges : S.Edges[Edge], p : P.Params[Location], field : Real[Fin Location]) : D.Result[S.Problem, Real] !{} =
    let built <- P.precision[Location, Edge](edges, p)
    case built
        D.Ok(precision) =>
            let run <- field_run[Location](field, precision)
            return D.Ok(weight_value(run[1]))
        D.Err(problem) =>
            return D.Err(problem)
```

The properties below check the laws that the prose above states for each instance, each against a value derived without the precision's Gaussian density. The intrinsic quadratic form is unchanged by a common shift of a connected field. Under the proper prior, changing one value changes the log density by the change in its normal full conditional. Under the SPDE prior, the components of $(\kappa^2 C + L)x$ are independent normals with variances $C_{ii}/\tau^2$, so the field's log density is theirs plus $\log\lvert\det(\kappa^2 C + L)\rvert$.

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

## References

- Lindgren, F., Rue, H., & Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: The stochastic partial differential equation approach. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 73(4), 423–498. [doi:10.1111/j.1467-9868.2011.00777.x](https://doi.org/10.1111/j.1467-9868.2011.00777.x)
- Rue, H., & Held, L. (2005). *Gaussian Markov random fields*. [doi:10.1201/9780203492024](https://doi.org/10.1201/9780203492024)
