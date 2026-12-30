---
title: "Design columns and contrast efficiency"
description: "Normalizes, modulates, and orthogonalizes convolved regressors, builds single-trial and PPI columns, and computes a design's efficiency for a contrast."
---

An analysis must scale and combine the columns of a design, and it needs to know how precisely the resulting design estimates a contrast. A design matrix states what a regression assumes about a recording: each row is a volume, and each column is the predicted time course of one effect. This module provides operations on columns that have already been convolved with a [response](response.qvr.md), and it computes the efficiency of a design for a contrast.

## Scaling and products of columns

A coefficient is interpretable only relative to the scale of its column, and each convention for scaling a column is a choice of divisor. `Scaling` is the signature of that choice. An instance gives a parameter type and a `divisor` operation, which returns the divisor of a column or `None` when the column has none.

The module defines four instances. The divisor of `SumScaling` is the sum of the column, and that of `PeakScaling` is its largest absolute value, which a column of length zero lacks. The divisor of `AreaScaling` is an area that the caller supplies as the parameter of the instance, and that of `NoScaling` is one. The three instances other than `AreaScaling` take `unit` as their parameter.

`normalize` takes an instance, its parameter and a column, and it divides the column by the divisor. It returns `InvalidNormalization` when the divisor is missing, zero or not finite.

`modulated` gives the $k$ powers $1, x, \ldots, x^{k-1}$ of a value $x$ that varies across trials, such as the surprisal of a word. `volterra` gives the products $X_{tj} X_{tl}$ of every ordered pair of columns, including each column with itself, which allow the response to one event to depend on another ([Friston et al., 2000](https://doi.org/10.1006/nimg.2000.0630)). Since the products are symmetric in $j$ and $l$, a regression should use only one of each pair.

```qvr
import std.data as D
import std.math as Math

export family DesignProblem : Type deriving (Eq)
    constructor InvalidNormalization : DesignProblem
    constructor InvalidDesign : DesignProblem
    constructor InvalidContrast : DesignProblem

# The divisor of a column under one convention, or None when it has none.
export signature Scaling
    family Parameters : Type
    define divisor[n : Nat](p : Parameters, values : Real[Fin n]) : D.Option[Real] !{}

export module SumScaling : Scaling
    export family Parameters : Type = Unit
    export define divisor[n : Nat](p : Parameters, values : Real[Fin n]) : D.Option[Real] !{} =
        return D.Some(sum(values))

export module PeakScaling : Scaling
    export family Parameters : Type = Unit
    export define divisor[n : Nat](p : Parameters, values : Real[Fin n]) : D.Option[Real] !{} =
        if length(values) > 0 then
            return D.Some(max(abs(values)))
        else
            return D.None

# The area is the parameter of this convention: the caller states it.
export module AreaScaling : Scaling
    export family Parameters : Type = Real
    export define divisor[n : Nat](p : Parameters, values : Real[Fin n]) : D.Option[Real] !{} =
        return D.Some(p)

export module NoScaling : Scaling
    export family Parameters : Type = Unit
    export define divisor[n : Nat](p : Parameters, values : Real[Fin n]) : D.Option[Real] !{} =
        return D.Some(1.0)

export define normalize[n : Nat](module S : Scaling, p : S.Parameters, values : Real[Fin n]) : D.Result[DesignProblem, Real[Fin n]] !{} =
    let found <- S.divisor[n](p, values)
    case found
        D.Some(scale) =>
            let finite <- Math.finite(scale)
            if finite && scale != 0.0 then
                return D.Ok(values / scale)
            else
                return D.Err(InvalidNormalization)
        D.None =>
            return D.Err(InvalidNormalization)

export define modulated[n : Nat, k : Nat](values : Real[Fin n]) : Real[Fin n, Fin k] !{} =
    return for i : Fin n, j : Fin k. pow(values[i], real(int(j)))

export define volterra[n : Nat, k : Nat](design : Real[Fin n, Fin k]) : Real[Fin n, Fin k, Fin k] !{} =
    return for i : Fin n, j : Fin k, l : Fin k. design[i, j] * design[i, l]
```

## Orthogonalization, single trials, and interactions

`orthogonalize` removes from each column its projection onto the columns before it. With the decomposition $X = QR$, column $j$ of the result is $R_{jj}$ times column $j$ of $Q$. When the columns are linearly independent, their span is unchanged and so are the fitted values, but variance shared by two columns is attributed to the earlier one, so the order of the columns is part of the model. The function returns `InvalidDesign` for a design with no columns or with more columns than rows. A column that depends linearly on the earlier ones is returned as zero, up to rounding.

Estimating a response to every trial in one regression is unstable when trials are close together, since their columns are highly correlated. [Mumford et al. (2012)](https://doi.org/10.1016/j.neuroimage.2011.08.076) compare this with fitting a separate regression for each trial, in which one column is the trial and a second is the sum of all the others. `single_trial` gives these two columns for a trial index, and it returns `InvalidDesign` when the index is not that of a column.

`ppi_columns` gives the columns of a psychophysiological interaction ([Friston et al., 1997](https://doi.org/10.1006/nimg.1997.0291)): the series of a seed region, a condition, and their product. The coefficient of the product measures how the relation between the seed and the modeled region differs with the condition. The product is taken between the two series as given, so any centering of the condition or deconvolution of the seed is the caller's to apply beforehand.

```qvr
export define orthogonalize[n : Nat, k : Nat](design : Real[Fin n, Fin k]) : D.Result[DesignProblem, Real[Fin n, Fin k]] !{} =
    let rows = for i : Fin n. int(i)
    let columns = for j : Fin k. int(j)
    if length(rows) >= length(columns) && length(columns) > 0 then
        let factors = qr(design, mode="complete")
        let scaled = for i : Fin n, j : Fin k. factors.q[i, int(j)] * factors.r[int(j), j]
        return D.Ok(scaled)
    else
        return D.Err(InvalidDesign)

export define single_trial[n : Nat, k : Nat](design : Real[Fin n, Fin k], trial : Int) : D.Result[DesignProblem, Real[Fin n, Fin 2]] !{} =
    let columns = for j : Fin k. int(j)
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

## Efficiency

Under generalized least squares with noise covariance $V$, the estimate of a contrast $c^{\mathsf T}\beta$ has variance $c^{\mathsf T}(X^{\mathsf T} V^{-1} X)^{-1} c$. The efficiency of a design for the contrast ([Friston et al., 1999](https://doi.org/10.1006/nimg.1999.0498)) is the reciprocal,

$$\frac{1}{c^{\mathsf T} (X^{\mathsf T} V^{-1} X)^{-1} c}.$$

It depends on the design and the noise but not on the data, so designs can be compared before an experiment is run. Efficiencies for different contrasts are comparable only if the contrasts are on the same scale.

`efficiency` takes the design, the covariance $V$ itself, and the contrast. It returns `InvalidContrast` when the computed variance is not positive and finite, which includes a contrast of zero.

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

## Examples

For an orthonormal design with independent unit-variance noise, the contrast $(1, 2)$ has variance $1 + 4 = 5$ and efficiency $0.2$. For the rows $(1, 0)$, $(1, 1)$, $(1, 2)$ and noise variances $1$, $1$, $2$, the information matrix is $\begin{pmatrix}2.5 & 2\\ 2 & 3\end{pmatrix}$, and the contrast $(0, 1)$ has variance $5/7$ and efficiency $1.4$. The first test checks these two values, that the two single-trial columns sum to the total of the design in every row, and that the two orthogonalized columns of a second design have a zero inner product, each to within $10^{-12}$.

Three further tests cover the remaining exports. The second applies `normalize` at each of the four instances and compares the results with exact expected values. It requires `InvalidNormalization` for a column whose sum is zero under `SumScaling`, an empty column under `PeakScaling`, and a zero area and an infinite area under `AreaScaling`. The third compares `modulated`, `volterra` and `ppi_columns` with arrays worked by hand, by exact equality.

The fourth checks that `orthogonalize` keeps the first column and returns the residual $(0.5, -0.5, 1)$ of the second to within $10^{-12}$. It also checks that a design with more columns than rows and the trial indices $2$ and $-1$ of a design with two columns are refused with `InvalidDesign`, and a zero contrast with `InvalidContrast`.

```qvr
define design_example() : Bool !{} =
    let x : Real[Fin 3, Fin 2] = [[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]]
    let v : Real[Fin 3, Fin 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let detection <- efficiency[3, 2](x, v, [1.0, 2.0])
    let separate <- single_trial[3, 2](x, 1)
    let orthogonal <- orthogonalize[3, 2]([[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]])
    let trend : Real[Fin 3, Fin 2] = [[1.0, 0.0], [1.0, 1.0], [1.0, 2.0]]
    let uneven : Real[Fin 3, Fin 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]]
    let slope <- efficiency[3, 2](trend, uneven, [0.0, 1.0])
    case (detection, separate, orthogonal, slope)
        (D.Ok(e), D.Ok(s), D.Ok(q), D.Ok(f)) =>
            let gram = matmul(transpose(q), q)
            return abs(e - 0.2) < 1e-12 && abs(f - 1.4) < 1e-12 && sum(abs(sum(s, axis=1) - sum(x, axis=1))) < 1e-12 && abs(gram[0, 1]) < 1e-12
        _ =>
            return false

test "an orthonormal design estimates a contrast with the stated efficiency" [numbers=float64] =
    expect design_example()

define scaled_to[n : Nat](result : D.Result[DesignProblem, Real[Fin n]], expected : Real[Fin n]) : Bool !{} =
    case result
        D.Ok(values) =>
            return sum(abs(values - expected)) == 0.0
        D.Err(_) =>
            return false

define refused_as[A : Type](result : D.Result[DesignProblem, A], expected : DesignProblem) : Bool !{} =
    case result
        D.Err(problem) =>
            return problem == expected
        D.Ok(_) =>
            return false

define normalization_example() : Bool !{} =
    let infinity <- Math.inf()
    let by_sum <- normalize[3](SumScaling, unit, [1.0, 2.0, 1.0])
    let by_peak <- normalize[3](PeakScaling, unit, [1.0, -4.0, 2.0])
    let by_area <- normalize[3](AreaScaling, 2.0, [1.0, 2.0, 1.0])
    let unscaled <- normalize[3](NoScaling, unit, [1.0, -4.0, 2.0])
    let balanced <- normalize[2](SumScaling, unit, [1.0, -1.0])
    let empty <- normalize[0](PeakScaling, unit, for i : Fin 0. 0.0)
    let no_area <- normalize[3](AreaScaling, 0.0, [1.0, 2.0, 1.0])
    let unbounded_area <- normalize[3](AreaScaling, infinity, [1.0, 2.0, 1.0])
    let a <- scaled_to[3](by_sum, [0.25, 0.5, 0.25])
    let b <- scaled_to[3](by_peak, [0.25, -1.0, 0.5])
    let c <- scaled_to[3](by_area, [0.5, 1.0, 0.5])
    let d <- scaled_to[3](unscaled, [1.0, -4.0, 2.0])
    let e <- refused_as(balanced, InvalidNormalization)
    let f <- refused_as(empty, InvalidNormalization)
    let g <- refused_as(no_area, InvalidNormalization)
    let h <- refused_as(unbounded_area, InvalidNormalization)
    return a && b && c && d && e && f && g && h

test "each normalization divides by its stated scale and refuses a zero, unbounded, or empty divisor" [numbers=float64] =
    expect normalization_example()

define products_example() : Bool !{} =
    let powers <- modulated[2, 3]([2.0, 3.0])
    let pairs <- volterra[1, 2]([[2.0, 3.0]])
    let interaction <- ppi_columns[3]([1.0, 2.0, 3.0], [1.0, -1.0, 0.5])
    let expected_powers : Real[Fin 2, Fin 3] = [[1.0, 2.0, 4.0], [1.0, 3.0, 9.0]]
    let expected_pairs : Real[Fin 1, Fin 2, Fin 2] = [[[4.0, 6.0], [6.0, 9.0]]]
    let expected_interaction : Real[Fin 3, Fin 3] = [[1.0, 1.0, 1.0], [2.0, -1.0, -2.0], [3.0, 0.5, 1.5]]
    return sum(sum(abs(powers - expected_powers))) == 0.0 && sum(sum(sum(abs(pairs - expected_pairs)))) == 0.0 && sum(sum(abs(interaction - expected_interaction))) == 0.0

test "modulation gives powers, Volterra terms give ordered products, and the interaction column is the product of seed and condition" [numbers=float64] =
    expect products_example()

define orthogonal_example() : Bool !{} =
    let x : Real[Fin 3, Fin 2] = [[1.0, 1.0], [1.0, 0.0], [0.0, 1.0]]
    let orthogonal <- orthogonalize[3, 2](x)
    let wide <- orthogonalize[1, 2]([[1.0, 2.0]])
    let beyond <- single_trial[3, 2](x, 2)
    let before <- single_trial[3, 2](x, -1)
    let zero <- efficiency[3, 2](x, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0, 0.0])
    let a <- refused_as(wide, InvalidDesign)
    let b <- refused_as(beyond, InvalidDesign)
    let c <- refused_as(before, InvalidDesign)
    let d <- refused_as(zero, InvalidContrast)
    let residual : Real[Fin 3] = [0.5, -0.5, 1.0]
    case orthogonal
        D.Ok(q) =>
            let first = for i : Fin 3. q[i, 0] - x[i, 0]
            let second = for i : Fin 3. q[i, 1] - residual[i]
            return a && b && c && d && sum(abs(first)) < 1e-12 && sum(abs(second)) < 1e-12
        D.Err(_) =>
            return false

test "orthogonalization keeps the first column and removes its projection from the second, and invalid designs and contrasts are refused" [numbers=float64] =
    expect orthogonal_example()
```

## Laws of a scaling

Every instance of `Scaling` divides the column by one number. A scaled column is thus proportional to the column it came from, and multiplying it by the divisor recovers that column. Under `SumScaling` and `PeakScaling`, scaling a column that has already been scaled leaves it unchanged, since its sum, or its largest absolute value, is then one.

The property below checks three laws on 40 cases, each a generated column of three entries with an area of $1/2$, $3$ or $-2$. `proportional` states the first law once against the signature, and the property checks it at the four instances on the generated column with 10 added to each entry. `idempotent` states the second, which the property checks at `SumScaling` and `PeakScaling` on the same column.

The third law fixes what each instance divides by: a sum-scaled column sums to one, a peak-scaled column has largest absolute value one, an area-scaled column times the area is the column, and an unscaled column equals the column exactly. `pinned` checks it on a column with a positive sum whose largest absolute value is at a negative entry, so that an instance that divided by a sum of absolute values or by a largest signed value would fail.

The comparison for `NoScaling` is exact, and every other comparison has a tolerance of $10^{-12}$. The comparisons of `proportional` and `idempotent` and the comparison for `AreaScaling` multiply that tolerance by one plus the sum of the absolute entries of the column compared.

```qvr
define proportional[n : Nat](module S : Scaling, p : S.Parameters, values : Real[Fin n]) : Bool !{} =
    let result <- normalize[n](S, p, values)
    let found <- S.divisor[n](p, values)
    case (result, found)
        (D.Ok(column), D.Some(scale)) =>
            return sum(abs(column * scale - values)) <= 1e-12 * (1.0 + sum(abs(values)))
        _ =>
            return false

define idempotent[n : Nat](module S : Scaling, p : S.Parameters, values : Real[Fin n]) : Bool !{} =
    let once <- normalize[n](S, p, values)
    case once
        D.Ok(column) =>
            let twice <- normalize[n](S, p, column)
            case twice
                D.Ok(again) =>
                    return sum(abs(again - column)) <= 1e-12 * (1.0 + sum(abs(column)))
                D.Err(_) =>
                    return false
        D.Err(_) =>
            return false

# The laws that pin each instance: a sum-scaled column sums to one, a
# peak-scaled column has largest absolute value one, an area-scaled column
# times the area is the column, and no scaling leaves the column as it is.
# The drawn column has a positive sum and its largest absolute value at a
# negative entry, so a sum of absolute values or a largest signed value
# would fail.
define pinned[n : Nat](values : Real[Fin n], area : Real) : Bool !{} =
    let by_sum <- normalize[n](SumScaling, unit, values)
    let by_peak <- normalize[n](PeakScaling, unit, values)
    let by_area <- normalize[n](AreaScaling, area, values)
    let none <- normalize[n](NoScaling, unit, values)
    let size = 1.0 + sum(abs(values))
    case (by_sum, by_peak, by_area, none)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Ok(d)) =>
            return abs(sum(a) - 1.0) <= 1e-12 && abs(max(abs(b)) - 1.0) <= 1e-12 && sum(abs(area * c - values)) <= 1e-12 * size && sum(abs(d - values)) == 0.0
        _ =>
            return false

define scaling_laws(raw : Real[Fin 3], area : Real) : Bool !{} =
    let values = raw + 10.0
    let by_sum <- proportional[3](SumScaling, unit, values)
    let by_peak <- proportional[3](PeakScaling, unit, values)
    let by_area <- proportional[3](AreaScaling, area, values)
    let none <- proportional[3](NoScaling, unit, values)
    let sum_again <- idempotent[3](SumScaling, unit, values)
    let peak_again <- idempotent[3](PeakScaling, unit, values)
    let mixed = [raw[0] + 100.0, raw[1] - 150.0, raw[2] + 100.0]
    let instances <- pinned[3](mixed, area)
    return by_sum && by_peak && by_area && none && sum_again && peak_again && instances

property "every scaling divides by its divisor, the sum and peak scalings are idempotent, and each instance scales to its own unit" [numbers=float64, cases=40, seed=71, size=3] forall (raw : Real[Fin 3], area : Real in [1/2, 3, -2]) =
    expect scaling_laws(raw, area)
```


## References

- Friston, K. J., Buechel, C., Fink, G. R., Morris, J., Rolls, E., & Dolan, R. J. (1997). Psychophysiological and modulatory interactions in neuroimaging. *NeuroImage*, 6(3), 218–229. [doi:10.1006/nimg.1997.0291](https://doi.org/10.1006/nimg.1997.0291)
- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
- Friston, K. J., Zarahn, E., Josephs, O., Henson, R. N. A., & Dale, A. M. (1999). Stochastic designs in event-related fMRI. *NeuroImage*, 10(5), 607–619. [doi:10.1006/nimg.1999.0498](https://doi.org/10.1006/nimg.1999.0498)
- Mumford, J. A., Turner, B. O., Ashby, F. G., & Poldrack, R. A. (2012). Deconvolving BOLD activation in event-related designs for multivoxel pattern classification analyses. *NeuroImage*, 59(3), 2636–2643. [doi:10.1016/j.neuroimage.2011.08.076](https://doi.org/10.1016/j.neuroimage.2011.08.076)
