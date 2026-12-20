---
title: "Tabulated and spline bases"
description: "Lag bases from a table of heights with trapezoid integrals, and B-splines of any degree with integrals from splines of one higher degree."
---

Some responses are known only as a table, and others are smooth but of unknown shape. This module gives two [lag bases](../convolution.qvr.md) for them: a kernel interpolated linearly in a table, and B-splines on a sequence of knots. Each check of the knots or lags compares adjacent entries.

## Tabulated kernels

`tabulated` takes a kernel measured or computed elsewhere as a table of lags and heights. Between two lags the kernel is linear, and its integral is the sum of the trapezoids up to $\ell$, with a partial trapezoid at the end. Outside the table the kernel is zero.

```qvr
import convolution as Cv
import std.data as D
import std.math as Math

define table_piece[m : Nat](lags : Real[Fin m], heights : Real[Fin m], lag : Real, i : Int) : Real !{} =
    if i + 1 < length(lags) then
        let low = lags[i]
        let high = lags[i + 1]
        if lag >= low && lag < high then
            let fraction = (lag - low) / (high - low)
            return (1.0 - fraction) * heights[i] + fraction * heights[i + 1]
        else
            return 0.0
    else
        return select(lag == lags[i], heights[i], 0.0)

define table_area[m : Nat](lags : Real[Fin m], heights : Real[Fin m], lag : Real, i : Int) : Real !{} =
    if i + 1 < length(lags) then
        let width = lags[i + 1] - lags[i]
        let travel = min(width, max(0.0, lag - lags[i]))
        let end = heights[i] + travel / width * (heights[i + 1] - heights[i])
        return 0.5 * (heights[i] + end) * travel
    else
        return 0.0

define increasing[m : Nat](values : Real[Fin m]) : Bool !{} =
    let last = length(values) - 1
    let steps = for i : Fin m. i >= last || values[min(i + 1, last)] > values[i]
    return fold(steps, true, valid -> step -> valid && step)

export define tabulated_value[m : Nat](lags : Real[Fin m], heights : Real[Fin m], lag : Real) : Real !{} =
    let indices = for i : Fin m. i
    let pieces <- traverse(indices, i -> table_piece(lags, heights, lag, i))
    return sum(pieces)

export define tabulated[m : Nat](lags : Real[Fin m], heights : Real[Fin m]) : D.Result[Cv.Problem, Cv.Basis[1]] !{} =
    let count = length(lags)
    let lags_ok <- Cv.finite_array[m](lags)
    let heights_ok <- Cv.finite_array[m](heights)
    let ordered <- increasing[m](lags)
    if count >= 2 && lags_ok && heights_ok && ordered then
        return D.Ok({values = values, integrals = integrals, low = lags[0], high = lags[count - 1]})
    else
        return D.Err(Cv.InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- tabulated_value[m](lags, heights, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        let indices = for i : Fin m. i
        let pieces <- traverse(indices, i -> table_area(lags, heights, lag, i))
        return [sum(pieces)]
```

## B-splines

Spline bases describe smooth responses of unknown shape with few components. For a nondecreasing sequence of knots $t_0 \leq t_1 \leq \cdots \leq t_{m-1}$, the B-splines of degree $p$ are defined by the recursion of [de Boor (1972)](https://doi.org/10.1016/0021-9045(72)90080-9). The components of degree zero are the indicators $B_{i,0}(\ell) = [t_i \leq \ell < t_{i+1}]$, and

$$B_{i,p}(\ell) = \frac{\ell - t_i}{t_{i+p} - t_i}\,B_{i,p-1}(\ell) + \frac{t_{i+p+1} - \ell}{t_{i+p+1} - t_{i+1}}\,B_{i+1,p-1}(\ell),$$

where a term whose denominator is zero is dropped. There are $K = m - p - 1$ components. Component $i$ is zero outside $[t_i, t_{i+p+1}]$, so each weight affects the response only locally.

The integral of a B-spline is a sum of B-splines of one higher degree:

$$\int_{-\infty}^{\ell} B_{i,p}(u)\,\mathrm{d}u = \frac{t_{i+p+1} - t_i}{p + 1} \sum_{j \geq i} B_{j,p+1}(\ell).$$

The sum requires components beyond the last knot, which the implementation obtains by repeating that knot.

```qvr
define spline_start[m : Nat](knots : Real[Fin m], lag : Real, i : Int) : Real !{} =
    let count = length(knots)
    if i + 1 < count then
        let low = knots[i]
        let high = knots[i + 1]
        return select(low < high && lag >= low && (lag < high || (lag == high && high == knots[count - 1])), 1.0, 0.0)
    else
        return 0.0

define spline_step[m : Nat](knots : Real[Fin m], previous : Real[Fin m], lag : Real, degree : Int, i : Int) : Real !{} =
    if i + degree + 1 < length(knots) then
        let left = knots[i + degree] - knots[i]
        let right = knots[i + degree + 1] - knots[i + 1]
        let first = select(left > 0.0, (lag - knots[i]) * previous[i] / select(left > 0.0, left, 1.0), 0.0)
        let second = select(right > 0.0, (knots[i + degree + 1] - lag) * previous[i + 1] / select(right > 0.0, right, 1.0), 0.0)
        return first + second
    else
        return 0.0

define spline_level[m : Nat](knots : Real[Fin m], previous : Real[Fin m], lag : Real, degree : Int, level : Int) : Real[Fin m] !{} =
    if level > degree then
        return previous
    else
        let indices = for i : Fin m. i
        traverse(indices, i -> spline_step(knots, previous, lag, level, i))

define spline_row[m : Nat](knots : Real[Fin m], degree : Int, lag : Real) : Real[Fin m] !{} =
    let indices = for i : Fin m. i
    let initial <- traverse(indices, i -> spline_start(knots, lag, i))
    let levels = for level : Fin m. level + 1
    let raised <- fold(levels, initial, previous -> level -> spline_level(knots, previous, lag, degree, level))
    return raised

export define bspline_value[K : Nat, m : Nat](degree : Int, knots : Real[Fin m], lag : Real) : Real[Fin K] !{} =
    let row <- spline_row[m](knots, degree, lag)
    return for i : Fin K. row[i]

define spline_area[m : Nat](knots : Real[Fin m], raised : Real[Fin nat_mul(m, 2)], degree : Int, lag : Real, i : Int) : Real !{} =
    let low = knots[i]
    let high = knots[i + degree + 1]
    let area = (high - low) / real(degree + 1)
    if lag >= high then
        return area
    else
        if lag <= low then
            return 0.0
        else
            let tail = for j : Fin nat_mul(m, 2). select(j >= i, raised[j], 0.0)
            return area * sum(tail)

define ordered_knots[m : Nat](knots : Real[Fin m]) : Bool !{} =
    let last = length(knots) - 1
    let steps = for i : Fin m. i >= last || knots[i] <= knots[min(i + 1, last)]
    return fold(steps, true, valid -> step -> valid && step)

export define bspline[K : Nat, m : Nat](degree : Int, knots : Real[Fin m]) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    let indices = for i : Fin K. i
    let count = length(knots)
    let finite <- Cv.finite_array[m](knots)
    let ordered <- ordered_knots[m](knots)
    if finite && ordered && degree >= 0 && length(indices) > 0 && count == length(indices) + degree + 1 then
        if knots[0] < knots[count - 1] then
            return D.Ok({values = values, integrals = integrals, low = knots[0], high = knots[count - 1]})
        else
            return D.Err(Cv.InvalidParameters)
    else
        return D.Err(Cv.InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        bspline_value[K, m](degree, knots, lag)
    define integrals(lag : Real) : Real[Fin K] !{} =
        let last = length(knots) - 1
        let extended = for j : Fin nat_mul(m, 2). knots[min(last, j)]
        let raised <- spline_row[nat_mul(m, 2)](extended, degree + 1, lag)
        let indices = for i : Fin K. i
        traverse(indices, i -> spline_area(knots, raised, degree, lag, i))
```

## Tests

A cubic B-spline on integer knots takes the values $2/3$ at its center and $1/6$ one knot away. The table with heights $0, 2, 0$ at lags $0, 1, 2$ has area $1.75$ up to $1.5$. Both bases pass back through `basis`, and lags that do not increase are refused.

```qvr
define derivatives[K : Nat](made : D.Result[Cv.Problem, Cv.Basis[K]], checkpoints : Real[Fin 5]) : Bool !{} =
    case made
        D.Err(_) =>
            return false
        D.Ok(constructed) =>
            let checked <- Cv.basis[K, 5](constructed.values, constructed.integrals, constructed.low, constructed.high, checkpoints, 1e-6)
            case checked
                D.Ok(_) =>
                    return true
                D.Err(_) =>
                    return false

define closed_forms() : Bool !{} =
    let spline <- bspline[4, 8](3, [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
    let table <- tabulated[3]([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
    case (spline, table)
        (D.Ok(b), D.Ok(t)) =>
            let center <- b.values(0.0)
            let neighbor <- b.values(1.0)
            let trapezoids <- t.integrals(1.5)
            return abs(center[1] - 2.0 / 3.0) < 1e-12 && abs(neighbor[1] - 1.0 / 6.0) < 1e-12 && abs(trapezoids[0] - 1.75) < 1e-12
        _ =>
            return false

define spline_derivatives() : Bool !{} =
    let spline_basis <- bspline[4, 8](3, [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
    let table_basis <- tabulated[3]([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
    let spline_ok <- derivatives[4](spline_basis, [-2.3, -0.5, 0.3, 1.5, 3.5])
    let table_ok <- derivatives[1](table_basis, [0.15, 0.55, 0.75, 1.25, 1.75])
    return spline_ok && table_ok

define refused(made : D.Result[Cv.Problem, Cv.Basis[1]]) : Bool !{} =
    case made
        D.Err(Cv.InvalidParameters) =>
            return true
        _ =>
            return false

define unordered() : Bool !{} =
    let repeated <- tabulated[3]([0.0, 1.0, 1.0], [0.0, 2.0, 0.0])
    let reversed <- tabulated[3]([0.0, 2.0, 1.0], [0.0, 2.0, 0.0])
    let knots <- bspline[1, 3](1, [0.0, 2.0, 1.0])
    let flat <- bspline[1, 3](1, [1.0, 1.0, 1.0])
    let a <- refused(repeated)
    let b <- refused(reversed)
    let c <- refused(knots)
    let d <- refused(flat)
    return a && b && c && d

test "the spline and tabulated bases match closed forms" [numbers=float64] =
    expect closed_forms()

test "the spline and tabulated integrals differentiate to their kernels at five interior lags" [numbers=float64] =
    expect spline_derivatives()

test "tabulated lags must increase and spline knots must not decrease" [numbers=float64] =
    expect unordered()
```

## References

- de Boor, C. (1972). On calculating with B-splines. *Journal of Approximation Theory*, 6(1), 50–62. [doi:10.1016/0021-9045(72)90080-9](https://doi.org/10.1016/0021-9045(72)90080-9)
