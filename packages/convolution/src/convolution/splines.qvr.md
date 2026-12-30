---
title: "Tabulated and spline bases"
description: "Lag bases from a table of heights with trapezoid integrals, and B-splines of any degree with integrals from splines of one higher degree."
---

A response may be known only as a table, or it may be smooth but of unknown shape. This module gives a [lag basis](../convolution.qvr.md) for each case: a kernel interpolated linearly in a table of heights, and B-splines on a sequence of knots. Both constructors check the order of their lags or knots by comparing adjacent entries.

## Tabulated kernels

`tabulated` takes a kernel measured or computed elsewhere as a table of $m$ lags $\ell_0 < \cdots < \ell_{m-1}$ and a height at each. Between two adjacent lags the kernel is linear, at $\ell_{m-1}$ it takes the last height, and outside $[\ell_0, \ell_{m-1}]$ it is zero. Its integral at $\ell$ is the sum of the areas of the trapezoids below $\ell$, with a partial trapezoid for the interval that contains $\ell$, so it is exact for this piecewise linear kernel.

The basis has one component and the bounds $\ell_0$ and $\ell_{m-1}$. `tabulated` returns `InvalidParameters` when the table has fewer than two rows, when a lag or a height is infinite or undefined, or when the lags do not increase strictly. `tabulated_value` evaluates the kernel at one lag without these checks.

`Tabulated` states this kernel as an instance of the signature `KernelFamily` of the [root module](../convolution.qvr.md). Its parameters are a `TableModel`, whose constructor `Table[m]` pairs $m$ lags with their heights, so that tables of any length belong to one type. `tabulated` passes the instance and a table to the root module's `single`.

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
    let steps = for i : Fin m. int(i) >= last || values[min(int(i) + 1, last)] > values[i]
    return fold(steps, true, valid -> step -> valid && step)

export define tabulated_value[m : Nat](lags : Real[Fin m], heights : Real[Fin m], lag : Real) : Real !{} =
    let indices = for i : Fin m. int(i)
    let pieces <- traverse(indices, i -> table_piece(lags, heights, lag, i))
    return sum(pieces)

# A table of heights at increasing lags, of any length.
export family TableModel : Type
    constructor Table[m : Nat] : Real[Fin m], Real[Fin m] -> TableModel

export module Tabulated : Cv.KernelFamily
    export family Parameters : Type = TableModel
    export define valid(p : Parameters) : Bool !{} =
        case p
            Table[m](lags, heights) =>
                let lags_ok <- Cv.finite_array[m](lags)
                let heights_ok <- Cv.finite_array[m](heights)
                let ordered <- increasing[m](lags)
                return length(lags) >= 2 && lags_ok && heights_ok && ordered
    export define value(p : Parameters, lag : Real) : Real !{} =
        case p
            Table[m](lags, heights) =>
                tabulated_value[m](lags, heights, lag)
    export define integral(p : Parameters, lag : Real) : Real !{} =
        case p
            Table[m](lags, heights) =>
                let indices = for i : Fin m. int(i)
                let pieces <- traverse(indices, i -> table_area(lags, heights, lag, i))
                return sum(pieces)
    export define low(p : Parameters) : Real !{} =
        case p
            Table[m](lags, _) =>
                return lags[0]
    export define high(p : Parameters) : Real !{} =
        case p
            Table[m](lags, _) =>
                return lags[length(lags) - 1]

export define tabulated[m : Nat](lags : Real[Fin m], heights : Real[Fin m]) : D.Result[Cv.Problem, Cv.Basis[1]] !{} =
    Cv.single(Tabulated, Table(lags, heights))
```

## B-splines

Spline bases describe smooth responses of unknown shape with few components. For a nondecreasing sequence of knots $t_0 \leq t_1 \leq \cdots \leq t_{m-1}$, the B-splines of degree $p$ are defined by the recursion of [de Boor (1972, Eq. 10)](https://doi.org/10.1016/0021-9045(72)90080-9). The components of degree zero are the indicators $B_{i,0}(\ell) = [t_i \leq \ell < t_{i+1}]$, and

$$B_{i,p}(\ell) = \frac{\ell - t_i}{t_{i+p} - t_i}\,B_{i,p-1}(\ell) + \frac{t_{i+p+1} - \ell}{t_{i+p+1} - t_{i+1}}\,B_{i+1,p-1}(\ell),$$

where a term whose denominator is zero is dropped. There are $K = m - p - 1$ components. Component $i$ is zero outside $[t_i, t_{i+p+1}]$, so each weight affects the response only locally.

The implementation departs from the half-open indicators at one point. The last interval of positive width is closed on the right, so that the basis at the last knot equals its limit from the left, where the half-open indicators would give zero.

The integral of a B-spline is a sum of B-splines of one higher degree on the same knots:

$$\int_{-\infty}^{\ell} B_{i,p}(u)\,\mathrm{d}u = \frac{t_{i+p+1} - t_i}{p + 1} \sum_{j \geq i} B_{j,p+1}(\ell), \qquad t_i \leq \ell \leq t_{i+p+1}.$$

The sum requires components that extend beyond the last knot, which the implementation obtains by repeating that knot. Below $t_i$ the integral is zero, and above $t_{i+p+1}$ it is the total area $(t_{i+p+1} - t_i)/(p + 1)$, which the implementation returns directly.

`bspline` returns a basis with $K$ components and the bounds $t_0$ and $t_{m-1}$. It returns `InvalidParameters` when a knot is infinite or undefined, when the knots decrease anywhere, when $p < 0$ or $K = 0$, when $m \neq K + p + 1$, or when all the knots are equal. Repeated knots are otherwise accepted. `bspline_value` evaluates the first $K$ components at one lag without these checks.

`BSpline` states the basis as an instance of the signature `ComponentFamily` of the root module. Its parameters are a `SplineModel`, whose constructor `Knots[m]` pairs a degree with $m$ knots, and its `valid` makes all of the checks above except $K = 0$, which the root module's `components` refuses. `bspline` passes the instance, the degree, and the knots to `components`.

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
        let indices = for i : Fin m. int(i)
        traverse(indices, i -> spline_step(knots, previous, lag, level, i))

define spline_row[m : Nat](knots : Real[Fin m], degree : Int, lag : Real) : Real[Fin m] !{} =
    let indices = for i : Fin m. int(i)
    let initial <- traverse(indices, i -> spline_start(knots, lag, i))
    let levels = for level : Fin m. int(level) + 1
    let raised <- fold(levels, initial, previous -> level -> spline_level(knots, previous, lag, degree, level))
    return raised

export define bspline_value[K : Nat, m : Nat](degree : Int, knots : Real[Fin m], lag : Real) : Real[Fin K] !{} =
    let row <- spline_row[m](knots, degree, lag)
    return for i : Fin K. row[int(i)]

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
            let tail = for j : Fin nat_mul(m, 2). select(int(j) >= i, raised[j], 0.0)
            return area * sum(tail)

define ordered_knots[m : Nat](knots : Real[Fin m]) : Bool !{} =
    let last = length(knots) - 1
    let steps = for i : Fin m. int(i) >= last || knots[i] <= knots[min(int(i) + 1, last)]
    return fold(steps, true, valid -> step -> valid && step)

# B-splines of one degree on a nondecreasing knot vector of any length.
export family SplineModel : Type
    constructor Knots[m : Nat] : Int, Real[Fin m] -> SplineModel

export module BSpline : Cv.ComponentFamily
    export family Parameters : Type = SplineModel
    # A basis of K splines needs K + degree + 1 knots.
    export define valid(p : Parameters, components : Int) : Bool !{} =
        case p
            Knots[m](degree, knots) =>
                let count = length(knots)
                if count >= 2 && degree >= 0 && count == components + degree + 1 then
                    let finite <- Cv.finite_array[m](knots)
                    let ordered <- ordered_knots[m](knots)
                    return finite && ordered && knots[0] < knots[count - 1]
                else
                    return false
    export define value(p : Parameters, component : Int, lag : Real) : Real !{} =
        case p
            Knots[m](degree, knots) =>
                let row <- spline_row[m](knots, degree, lag)
                return row[component]
    export define integral(p : Parameters, component : Int, lag : Real) : Real !{} =
        case p
            Knots[m](degree, knots) =>
                let last = length(knots) - 1
                let extended = for j : Fin nat_mul(m, 2). knots[min(last, int(j))]
                let raised <- spline_row[nat_mul(m, 2)](extended, degree + 1, lag)
                spline_area[m](knots, raised, degree, lag, component)
    export define low(p : Parameters, count : Int) : Real !{} =
        case p
            Knots[m](_, knots) =>
                return knots[0]
    export define high(p : Parameters, count : Int) : Real !{} =
        case p
            Knots[m](_, knots) =>
                return knots[length(knots) - 1]

export define bspline[K : Nat, m : Nat](degree : Int, knots : Real[Fin m]) : D.Result[Cv.Problem, Cv.Basis[K]] !{} =
    Cv.components[K](BSpline, Knots(degree, knots))
```

## Tests

The first test compares three values with closed forms to within $10^{-12}$. The cubic B-spline on the integer knots $-2, \ldots, 2$ takes the value $2/3$ at its center and $1/6$ one knot away, and the table with heights $0, 2, 0$ at lags $0, 1, 2$ has area $1.75$ up to $1.5$.

The second test requires `InvalidParameters` for a table with a repeated lag, a table with a decreasing lag, a table of one lag, knots that decrease, and knots that are all equal. It also requires `Tabulated.valid` itself to be false of the table of one lag.

The third test builds a quadratic basis on the clamped knots $(0, 0, 0, 1, 2, 2, 2)$. It compares the values at 0, 0.5 and 2 and the integrals at 1 and 2 with closed forms to within $10^{-12}$, among them the value $(0, 0, 0, 1)$ at the last knot, where it also requires the components to sum to one.

The property runs the root module's `kernel_laws` at a table of four lags and `component_laws` at the cubic and the clamped quadratic bases, each at twelve lags. The last test requires `InvalidParameters` from `components` for three and for five quadratic splines on the seven clamped knots, which admit exactly four. No test uses a repeated interior knot in a basis that is accepted.

```qvr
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

define refused(made : D.Result[Cv.Problem, Cv.Basis[1]]) : Bool !{} =
    case made
        D.Err(Cv.InvalidParameters) =>
            return true
        _ =>
            return false

define unordered() : Bool !{} =
    let repeated <- tabulated[3]([0.0, 1.0, 1.0], [0.0, 2.0, 0.0])
    let reversed <- tabulated[3]([0.0, 2.0, 1.0], [0.0, 2.0, 0.0])
    let lone <- tabulated[1]([0.0], [1.0])
    let lone_valid <- Tabulated.valid(Table([0.0], [1.0]))
    let knots <- bspline[1, 3](1, [0.0, 2.0, 1.0])
    let flat <- bspline[1, 3](1, [1.0, 1.0, 1.0])
    let a <- refused(repeated)
    let b <- refused(reversed)
    let c <- refused(knots)
    let d <- refused(flat)
    let e <- refused(lone)
    return a && b && c && d && e && not lone_valid

test "the spline and tabulated bases match closed forms" [numbers=float64] =
    expect closed_forms()

test "tabulated lags must increase and spline knots must not decrease" [numbers=float64] =
    expect unordered()

define clamped_quadratic() : Bool !{} =
    let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]
    let made <- bspline[4, 7](2, knots)
    case made
        D.Ok(b) =>
            let start <- b.values(0.0)
            let middle <- b.values(0.5)
            let last <- b.values(2.0)
            let partial <- b.integrals(1.0)
            let whole <- b.integrals(2.0)
            let start_error = sum(abs(start - [1.0, 0.0, 0.0, 0.0]))
            let middle_error = sum(abs(middle - [0.25, 0.625, 0.125, 0.0]))
            let last_error = sum(abs(last - [0.0, 0.0, 0.0, 1.0]))
            let partial_error = sum(abs(partial - [1.0 / 3.0, 0.5, 1.0 / 6.0, 0.0]))
            let whole_error = sum(abs(whole - [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0]))
            return start_error < 1e-12 && middle_error < 1e-12 && last_error < 1e-12 && abs(sum(last) - 1.0) < 1e-12 && partial_error < 1e-12 && whole_error < 1e-12
        D.Err(_) =>
            return false

test "a quadratic basis on clamped knots sums to one at the last knot and has closed-form integrals" [numbers=float64] =
    expect clamped_quadratic()

define spline_laws(lag : Real) : Bool !{} =
    let table = Table([0.0, 1.0, 2.0, 3.5], [0.0, 2.0, -0.5, 0.0])
    let cubic = Knots(3, [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
    let clamped = Knots(2, [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0])
    let tabulated_ok <- Cv.kernel_laws(Tabulated, table, lag)
    let cubic_ok <- Cv.component_laws[4](BSpline, cubic, lag)
    let clamped_ok <- Cv.component_laws[4](BSpline, clamped, lag)
    return tabulated_ok && cubic_ok && clamped_ok

property "tabulated kernels and B-splines obey the laws of a lag basis" [numbers=float64] forall (lag : Real in [-4, -23/10, -1/2, 3/20, 3/10, 7/10, 11/10, 3/2, 19/10, 3, 7/2, 5]) =
    expect spline_laws(lag)

define miscounted() : Bool !{} =
    let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]
    let short <- Cv.components[3](BSpline, Knots(2, knots))
    let long <- Cv.components[5](BSpline, Knots(2, knots))
    case (short, long)
        (D.Err(Cv.InvalidParameters), D.Err(Cv.InvalidParameters)) =>
            return true
        _ =>
            return false

test "a spline basis refuses a count other than the knots minus the degree minus one" [numbers=float64] =
    expect miscounted()
```

## References

- de Boor, C. (1972). On calculating with B-splines. *Journal of Approximation Theory*, 6(1), 50–62. [doi:10.1016/0021-9045(72)90080-9](https://doi.org/10.1016/0021-9045(72)90080-9)
