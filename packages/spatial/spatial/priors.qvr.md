# Spatial precisions

Let $B$ have one row per edge, with entries $+1$ and $-1$ at its
endpoints. For weights $w$, the weighted graph Laplacian is
$L=B^\top\operatorname{diag}(w)B$, where $L=D-A$ for degree matrix $D$
and adjacency matrix $A$.

An intrinsic conditional autoregressive precision is $\tau L$. Its
quadratic form is $\tau\sum_e w_e(x_{e_1}-x_{e_2})^2$, which vanishes
when $x$ is constant on each component connected by positive weights.
A proper conditional autoregressive precision is $\tau(D-\rho A)$
with $|\rho|<1$ and positive degree at every unit. The function uses
$D-\rho A=\rho L+(1-\rho)D$ to reuse the same Laplacian.

```qvr
import std.data as D
import std.math as Math
import spatial.support as S

export define graph_laplacian[n : Nat, m : Nat](edges : S.Edges[m]) : D.Result[S.Problem, Real[Fin n, Fin n]] !{} =
    let valid <- S.valid_edges[n, m](edges)
    if valid then
        let incidence = for e : Fin m, u : Fin n. real(u == edges.first[e]) - real(u == edges.second[e])
        let weighted = for e : Fin m, u : Fin n. edges.weight[e] * incidence[e, u]
        return D.Ok(matmul(transpose(incidence), weighted))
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


## A precision with a lumped mass matrix

Let $C=\operatorname{diag}(c)$ contain the positive masses of the spatial
units, and let $L$ be the weighted graph Laplacian. For $\kappa>0$, the
shifted operator $B=\kappa^2 C+L$ is positive definite, including on a
disconnected support. With $\tau>0$, the precision is

$$
Q=\tau^2 B^\top C^{-1}B.
$$

This is the precision of the field $x$ for which $B x$ has independent
Gaussian components with variances $c_i/\tau^2$. The masses and the edges
are separate inputs, so changing the units' volumes need not change which
units are adjacent.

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

## Tests

The unweighted path with three units has degree diagonal $(1,2,1)$.
The intrinsic precision has zero row sums and annihilates the constant
vector. A Cholesky factor reconstructs the proper precision at
$\tau=2$ and $\rho=1/2$.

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


For one edge between two units with masses 2 and 3, the shifted matrix at
$\kappa=2$ has diagonal $(9,13)$ and off-diagonal $-1$. With $\tau=1/2$,
the precision is $\bigl(\begin{smallmatrix}245&-53\\-53&341\end{smallmatrix}\bigr)/24$.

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
