# Noise in retained sensor coordinates

A reference or projector can remove sensor directions. Let the columns of
$U\in\mathbb R^{C\times K}$ form an orthonormal basis of the surviving range.
The residual in that range is $Z=(Y-\widehat Y)U$. Under isotropic Gaussian
noise of standard deviation $\sigma>0$, the log density with respect to
Lebesgue measure on the retained coordinates is
$-\lVert Z\rVert_F^2/(2\sigma^2)-TK\log(\sigma\sqrt{2\pi})$.

The input basis fixes the measure of the density. Callers construct $U$ from
the same acquisition map that determines the observation, and provide the
observation and prediction in that map's range. The coordinates can themselves
be passed to a multivariate, autoregressive, or robust noise law.

```qvr
export define coordinates[Time : Nat, Channel : Nat, Rank : Nat](
    values : Real[Fin Time, Fin Channel],
    basis : Real[Fin Channel, Fin Rank],
) : Real[Fin Time, Fin Rank] !{} =
    return matmul(values, basis)

export define referenced_gaussian[Time : Nat, Channel : Nat, Rank : Nat](
    observed : Real[Fin Time, Fin Channel],
    predicted : Real[Fin Time, Fin Channel],
    basis : Real[Fin Channel, Fin Rank],
    scale : Real,
) : Real !{} =
    let residual <- coordinates[Time, Channel, Rank](observed - predicted, basis)
    let standardized = residual / scale
    let per_time = sum(0.0 - 0.5 * standardized * standardized - log(scale) - 0.9189385332046727)
    return sum(per_time)
```

The two-channel average-reference range has the single unit basis vector
$(1,-1)/\sqrt 2$. With a zero prediction and unit scale, observation $(1,-1)$
has squared residual $2$ and log density $-1.9189385332046727$.

```qvr
define reference_score() : Real !{} =
    let inverse_root = 1.0 / sqrt(2.0)
    let result <- referenced_gaussian[1, 2, 1](
        [[1.0, -1.0]], [[0.0, 0.0]], [[inverse_root], [0.0 - inverse_root]], 1.0,
    )
    return result

test "referenced Gaussian uses one retained coordinate" [numbers=float64] =
    expect reference_score() == -1.9189385332046727 within 1e-12
```
