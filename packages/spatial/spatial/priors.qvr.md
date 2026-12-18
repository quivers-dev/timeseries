---
title: "Spatial priors"
description: "Precision matrices for intrinsic and proper conditional autoregressions, and an SPDE-derived Gaussian field prior on a weighted graph."
---

A Gaussian prior on a map $x$ can be specified by its precision matrix $Q$, the inverse of the covariance. The entry $Q_{ij}$ is zero exactly when $x_i$ and $x_j$ are independent given all the other values ([Rue & Held, 2005](https://doi.org/10.1201/9780203492024)). A prior in which each location depends directly only on its neighbors thus has a precision with few nonzero entries. This module constructs three precisions from the edges of a [support](support.qvr.md).

## The graph Laplacian

Let $A_{ij}$ be the total weight of the edges between $i$ and $j$, and let $D$ be the diagonal matrix of degrees $D_{ii} = \sum_j A_{ij}$. The graph Laplacian $L = D - A$ has the quadratic form

$$x^{\mathsf T} L x = \sum_{e = \{i, j\}} w_e\, (x_i - x_j)^2,$$

which is small when neighbors have similar values. The code computes $L = D - A$ directly. `segment_sum` adds each edge's weight to the degrees of its two ends, and `scatter_add` adds it to the row of $A$ for its first end at the column of its second, so that $A + A^{\mathsf T}$ is the symmetric adjacency. Equivalently $L = B^{\mathsf T} \operatorname{diag}(w) B$, where $B$ has a row for each edge with $+1$ and $-1$ at its two ends, and a property below checks that the two agree.

## Conditional autoregressions

The intrinsic conditional autoregression has precision $\tau L$. Given the others, each value is normal around the weighted mean of its neighbors. The prior says nothing about the overall level, since adding a constant to all the values in a connected part of the graph leaves the quadratic form unchanged. Its precision is thus singular, and the prior is improper.

The proper version has precision $\tau(D - \rho A)$ with $|\rho| < 1$, which is positive definite if every location has a neighbor. Given the other values,

$$x_i \mid x_{-i} \sim \mathcal{N}\!\Big( \rho \sum_j \frac{A_{ij}}{D_{ii}}\, x_j,\; \frac{1}{\tau D_{ii}} \Big).$$

`proper_car_precision` uses the identity $D - \rho A = \rho L + (1 - \rho) D$ and returns an error if some location has no neighbor. In the code, $\tau$ is `scale` and $\rho$ is `correlation`.

```qvr
import std.data as D
import std.math as Math
import spatial.support as S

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

The priors above depend on how finely the space is divided. [Lindgren et al. (2011)](https://doi.org/10.1111/j.1467-9868.2011.00777.x) instead start from a continuous field, defined by a stochastic partial differential equation, and derive the precision for values on a mesh. For the operator $\kappa^2 - \Delta$ driven by white noise, this takes the form

$$
Q=\tau^2\, (\kappa^2 C + L)\, C^{-1}\, (\kappa^2 C + L),
$$

where $C$ is a diagonal matrix with the volume, or area, that each location represents, and $L$ is a discrete version of $-\Delta$. A larger $\kappa$ gives a field whose correlation decays over a shorter distance.

`spde_precision` computes $Q$ from the masses on the diagonal of $C$ and the weighted edges of the graph, whose Laplacian serves as $L$. It approximates the continuous field only if the edge weights are chosen to discretize $-\Delta$, for instance by finite elements. With other weights, it is still a valid prior on the graph: $Q$ is positive definite for positive masses, $\kappa$, and $\tau$, and the components of $(\kappa^2 C + L)x$ are independent with variances $C_{ii}/\tau^2$.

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

A path of three locations with unit weights has degrees $(1, 2, 1)$. The rows of the intrinsic precision sum to zero. With $\tau = 2$ and $\rho = 1/2$, the middle diagonal entry of the proper precision is $2 \times 2 = 4$. If the third location is disconnected, the proper precision does not exist.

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

test "the intrinsic and proper precisions use the path Laplacian" [numbers=float64] =
    expect path_precisions()
    expect rejects_isolated_unit()
```


For a single edge between locations with masses 2 and 3, $\kappa = 2$ gives

$$\kappa^2 C + L = \begin{pmatrix} 9 & -1\\ -1 & 13\end{pmatrix}, \qquad Q = \frac{1}{24} \begin{pmatrix} 245 & -53\\ -53 & 341 \end{pmatrix}$$

at $\tau = 1/2$. A mass of zero is an error.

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

The graph Laplacian has three properties that the intrinsic prior relies on, and it equals the incidence form $B^{\mathsf T} \operatorname{diag}(w) B$. Its rows sum to zero, so the quadratic form $x^{\mathsf T} L x$ does not change when a constant is added to $x$. Two edges between the same pair of units act as one edge with the sum of their weights. The properties check these in floating point with drawn nonnegative weights, on a path of three units and, for the incidence form, on all edges among four units.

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

## References

- Lindgren, F., Rue, H., & Lindström, J. (2011). An explicit link between Gaussian fields and Gaussian Markov random fields: The stochastic partial differential equation approach. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 73(4), 423–498. [doi:10.1111/j.1467-9868.2011.00777.x](https://doi.org/10.1111/j.1467-9868.2011.00777.x)
- Rue, H., & Held, L. (2005). *Gaussian Markov random fields*. [doi:10.1201/9780203492024](https://doi.org/10.1201/9780203492024)
