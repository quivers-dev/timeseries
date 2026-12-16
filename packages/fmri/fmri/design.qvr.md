# Design columns and contrast efficiency

A design has one row per measurement and one column per regressor.
Convolved basis columns can be scaled by their sum, largest absolute
value, or integrated area. A polynomial modulator uses successive
powers of a trial value. Second-order interactions use the products
of two first-order columns at each measurement.

```qvr
import std.data as D
import std.math as Math

export family Normalization : Type deriving (Eq)
    constructor UnitSum : Normalization
    constructor UnitPeak : Normalization
    constructor UnitArea : Normalization
    constructor Unscaled : Normalization

export family DesignProblem : Type deriving (Eq)
    constructor InvalidNormalization : DesignProblem
    constructor InvalidDesign : DesignProblem
    constructor InvalidContrast : DesignProblem

define divide_column[n : Nat](values : Real[Fin n], scale : Real) : D.Result[DesignProblem, Real[Fin n]] !{} =
    let finite <- Math.finite(scale)
    if finite && scale != 0.0 then
        return D.Ok(values / scale)
    else
        return D.Err(InvalidNormalization)

export define normalize[n : Nat](values : Real[Fin n], area : Real, convention : Normalization) : D.Result[DesignProblem, Real[Fin n]] !{} =
    case convention
        UnitSum =>
            divide_column[n](values, sum(values))
        UnitPeak =>
            if length(values) > 0 then
                divide_column[n](values, max(abs(values)))
            else
                return D.Err(InvalidNormalization)
        UnitArea =>
            divide_column[n](values, area)
        Unscaled =>
            return D.Ok(values)

export define modulated[n : Nat, k : Nat](values : Real[Fin n]) : Real[Fin n, Fin k] !{} =
    return for i : Fin n, j : Fin k. pow(values[i], real(j))

export define volterra[n : Nat, k : Nat](design : Real[Fin n, Fin k]) : Real[Fin n, Fin k, Fin k] !{} =
    return for i : Fin n, j : Fin k, l : Fin k. design[i, j] * design[i, l]
```

## Orthogonalization and single-trial columns

The QR decomposition $X=QR$ gives the Gram-Schmidt
orthogonalization of the design in column order. Multiplying the $j$th
column of $Q$ by $R_{jj}$ restores the residual column's scale.

For a separate single-trial fit, the first column is the trial's
regressor and the second sums the other trials' regressors. The two
columns thus sum to the row totals of the all-trial design.

```qvr
export define orthogonalize[n : Nat, k : Nat](design : Real[Fin n, Fin k]) : D.Result[DesignProblem, Real[Fin n, Fin k]] !{} =
    let rows = for i : Fin n. i
    let columns = for j : Fin k. j
    if length(rows) >= length(columns) && length(columns) > 0 then
        let factors = qr(design, mode="complete")
        let scaled = for i : Fin n, j : Fin k. factors.q[i, j] * factors.r[j, j]
        return D.Ok(scaled)
    else
        return D.Err(InvalidDesign)

export define single_trial[n : Nat, k : Nat](design : Real[Fin n, Fin k], trial : Int) : D.Result[DesignProblem, Real[Fin n, Fin 2]] !{} =
    let columns = for j : Fin k. j
    if trial >= 0 && trial < length(columns) then
        let total = sum(design, axis=1)
        let selected = for i : Fin n. design[i, trial]
        let separate = for i : Fin n, j : Fin 2. select(j == 0, selected[i], total[i] - selected[i])
        return D.Ok(separate)
    else
        return D.Err(InvalidDesign)

export define ppi_columns[n : Nat](seed : Real[Fin n], condition : Real[Fin n]) : Real[Fin n, Fin 3] !{} =
    let interaction = seed * condition
    return transpose([seed, condition, interaction])
```

## Contrast efficiency

For observation covariance $V$, the variance of a contrast $c$ under
generalized least squares is $c^\top(X^\top V^{-1}X)^{-1}c$.
Efficiency is the reciprocal of this variance. The calculation uses
linear solves with the covariance and information matrix.

```qvr
export define efficiency[n : Nat, k : Nat](
    design : Real[Fin n, Fin k], covariance : Real[Fin n, Fin n], contrast : Real[Fin k],
) : D.Result[DesignProblem, Real] !{} =
    let information = matmul(transpose(design), solve(covariance, design))
    let variance = sum(contrast * solve(information, contrast))
    let finite <- Math.finite(variance)
    if finite && variance > 0.0 then
        return D.Ok(1.0 / variance)
    else
        return D.Err(InvalidContrast)
```

## Tests

A contrast $(1,2)$ against an orthonormal design and identity covariance
has variance five. The single-trial columns retain each row's total.

```qvr
define design_example() : Bool !{} =
    let x : Real[Fin 3, Fin 2] = [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]]
    let v : Real[Fin 3, Fin 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let detection <- efficiency[3, 2](x, v, [1.0, 2.0])
    let separate <- single_trial[3, 2](x, 1)
    let orthogonal <- orthogonalize[3, 2]([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
    case (detection, separate, orthogonal)
        (D.Ok(e), D.Ok(s), D.Ok(q)) =>
            let gram = matmul(transpose(q), q)
            return abs(e - 0.2) < 1e-12 && sum(abs(sum(s, axis=1) - sum(x, axis=1))) < 1e-12 && abs(gram[0, 1]) < 1e-12
        _ =>
            return false

test "an orthonormal design estimates a contrast with the stated efficiency" [numbers=float64] =
    expect design_example()
```
