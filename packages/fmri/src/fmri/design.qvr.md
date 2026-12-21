---
title: "Design columns and contrast efficiency"
description: "Normalizes, modulates, and orthogonalizes convolved regressors, builds single-trial and PPI columns, and computes a design's efficiency for a contrast."
---

How should the columns of a design be scaled and combined, and how precisely does the resulting design estimate a contrast? A design matrix states what a regression assumes about a recording: each row is a volume, and each column is the predicted time course of one effect. This module provides operations on columns that have already been convolved with a [response](response.qvr.md), and it computes the efficiency of a design for a contrast.

## Scaling and products of columns

A coefficient is interpretable only relative to the scale of its column. `normalize` divides a column by its sum (`UnitSum`), by its largest absolute value (`UnitPeak`), or by an area that the caller supplies (`UnitArea`), and it returns the column unchanged under `Unscaled`. The `area` argument is read only under `UnitArea`. The result is `InvalidNormalization` when the divisor is zero or not finite, or when `UnitPeak` is requested for a column of length zero.

`modulated` gives the $k$ powers $1, x, \ldots, x^{k-1}$ of a value $x$ that varies across trials, such as the surprisal of a word. `volterra` gives the products $X_{tj} X_{tl}$ of every ordered pair of columns, including each column with itself, which allow the response to one event to depend on another ([Friston et al., 2000](https://doi.org/10.1006/nimg.2000.0630)). Since the products are symmetric in $j$ and $l$, a regression should use only one of each pair.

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

## Orthogonalization, single trials, and interactions

`orthogonalize` removes from each column its projection onto the columns before it. With the decomposition $X = QR$, column $j$ of the result is $R_{jj}$ times column $j$ of $Q$. When the columns are linearly independent, their span is unchanged and so are the fitted values, but variance shared by two columns is attributed to the earlier one, so the order of the columns is part of the model. The function returns `InvalidDesign` for a design with no columns or with more columns than rows. A column that depends linearly on the earlier ones is returned as zero, up to rounding.

Estimating a response to every trial in one regression is unstable when trials are close together, since their columns are highly correlated. [Mumford et al. (2012)](https://doi.org/10.1016/j.neuroimage.2011.08.076) compare this with fitting a separate regression for each trial, in which one column is the trial and a second is the sum of all the others. `single_trial` gives these two columns for a trial index, and it returns `InvalidDesign` when the index is not that of a column.

`ppi_columns` gives the columns of a psychophysiological interaction ([Friston et al., 1997](https://doi.org/10.1006/nimg.1997.0291)): the series of a seed region, a condition, and their product. The coefficient of the product measures how the relation between the seed and the modeled region differs with the condition. The product is taken between the two series as given, so any centering of the condition or deconvolution of the seed is the caller's to apply beforehand.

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

For an orthonormal design with independent unit-variance noise, the contrast $(1, 2)$ has variance $1 + 4 = 5$ and efficiency $0.2$. The test checks this value, that the two single-trial columns sum to the total of the design in every row, and that the two orthogonalized columns of a second design have a zero inner product, each to within $10^{-12}$. It does not exercise `normalize`, `modulated`, `volterra`, `ppi_columns`, or any of the error results.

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

## References

- Friston, K. J., Buechel, C., Fink, G. R., Morris, J., Rolls, E., & Dolan, R. J. (1997). Psychophysiological and modulatory interactions in neuroimaging. *NeuroImage*, 6(3), 218–229. [doi:10.1006/nimg.1997.0291](https://doi.org/10.1006/nimg.1997.0291)
- Friston, K. J., Mechelli, A., Turner, R., & Price, C. J. (2000). Nonlinear responses in fMRI: The balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
- Friston, K. J., Zarahn, E., Josephs, O., Henson, R. N. A., & Dale, A. M. (1999). Stochastic designs in event-related fMRI. *NeuroImage*, 10(5), 607–619. [doi:10.1006/nimg.1999.0498](https://doi.org/10.1006/nimg.1999.0498)
- Mumford, J. A., Turner, B. O., Ashby, F. G., & Poldrack, R. A. (2012). Deconvolving BOLD activation in event-related designs for multivoxel pattern classification analyses. *NeuroImage*, 59(3), 2636–2643. [doi:10.1016/j.neuroimage.2011.08.076](https://doi.org/10.1016/j.neuroimage.2011.08.076)
