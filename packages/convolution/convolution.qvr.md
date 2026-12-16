# Lag bases

A lag basis represents a family of response kernels $h_c(\ell)$, each indexed by the lag $\ell$ from an entry to a prediction time. The basis stores both the kernels and their integrals $H_c(\ell)=\int_{-\infty}^{\ell}h_c(u)\,du$, so the same object describes responses to events and to values held over intervals. We first define the checked basis constructor, then give built-in bases and operations that compose them.

## Bounds and integrals

`basis` checks $H_c(\ell_{\min})=0$ and compares a centered difference of $H_c$ with $h_c$ at the specified interior checkpoints. The bounds enclose the support of the kernels, and the upper bound may be infinite for a causal kernel with a tail. A custom basis should give checkpoints on every smooth piece whose derivative it needs to check.

```qvr
import std.data as D
import std.math as Math
import timecourse as T

export family Problem : Type deriving (Eq)
    constructor TimeProblem : T.Problem -> Problem
    constructor InvalidParameters : Problem
    constructor NonFinite : Problem
    constructor Unreproducible : Problem

export family Kernel : Type = Real -> Real !{}

export family Basis[K : Nat] : Type = {values : Real -> Real[Fin K] !{}, integrals : Real -> Real[Fin K] !{}, low : Real, high : Real}

define within_error[K : Nat](residual : Real[Fin K], tolerance : Real) : Bool !{} =
    fold(residual, true, valid -> error -> valid && abs(error) <= tolerance)

define check_derivative[K : Nat](candidate : Basis[K], lag : Real, tolerance : Real) : Bool !{} =
    if lag > candidate.low && lag < candidate.high then
        let step = min(0.00001, 0.25 * min(lag - candidate.low, candidate.high - lag))
        let before <- candidate.integrals(lag - step)
        let after <- candidate.integrals(lag + step)
        let value <- candidate.values(lag)
        within_error[K]((after - before) / (2.0 * step) - value, tolerance)
    else
        return false

export define basis[K : Nat, m : Nat](
    values : Real -> Real[Fin K] !{}, integrals : Real -> Real[Fin K] !{}, low : Real, high : Real,
    checkpoints : Real[Fin m], tolerance : Real,
) : D.Result[Problem, Basis[K]] !{} =
    let low_ok <- Math.finite(low)
    let tolerance_ok <- Math.finite(tolerance)
    if low_ok && high > low && tolerance_ok && tolerance >= 0.0 then
        let candidate : Basis[K] = {values = values, integrals = integrals, low = low, high = high}
        let at_low <- integrals(low)
        let anchored <- within_error[K](at_low, tolerance)
        let checked <- traverse(checkpoints, lag -> check_derivative(candidate, lag, tolerance))
        let good <- fold(checked, anchored, valid -> one -> valid && one)
        if good then
            return D.Ok(candidate)
        else
            return D.Err(InvalidParameters)
    else
        return D.Err(InvalidParameters)
```

## Triangles, boxes, and evenly spaced bases

A triangular kernel rises linearly from zero to one over $[0,p]$ and falls to zero over $[p,e]$. Its integral is piecewise quadratic and equals $e/2$ at the end of support. A box takes value one on $[a,b)$ and has integral $\min(b-a,\max(0,\ell-a))$.

```qvr
export define triangle_value(peak : Real, end : Real, lag : Real) : Real !{} =
    return max(0.0, min(lag / peak, (end - lag) / (end - peak)))

define triangle_integral(peak : Real, end : Real, lag : Real) : Real !{} =
    let t = min(end, max(0.0, lag))
    let rise = min(t, peak)
    let fall = max(0.0, t - peak)
    return 0.5 * rise * rise / peak + fall * (1.0 - 0.5 * fall / (end - peak))

export define triangle(peak : Real, end : Real) : D.Result[Problem, Basis[1]] !{} =
    let end_ok <- Math.finite(end)
    if end_ok && peak > 0.0 && peak < end then
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = end})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- triangle_value(peak, end, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        let at <- triangle_integral(peak, end, lag)
        return [at]

export define box_value(low : Real, high : Real, lag : Real) : Real !{} =
    return select(lag >= low && lag < high, 1.0, 0.0)

define box_integral(low : Real, high : Real, lag : Real) : Real !{} =
    return min(high, max(low, lag)) - low

export define box(low : Real, high : Real) : D.Result[Problem, Basis[1]] !{} =
    let low_ok <- Math.finite(low)
    let high_ok <- Math.finite(high)
    if low_ok && high_ok && high > low then
        return D.Ok({values = values, integrals = integrals, low = low, high = high})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- box_value(low, high, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        let at <- box_integral(low, high, lag)
        return [at]

export define tents_value[K : Nat](first : Real, spacing : Real, lag : Real) : Real[Fin K] !{} =
    return for k : Fin K. max(0.0, 1.0 - abs(lag - (first + real(k) * spacing)) / spacing)

export define tents[K : Nat](first : Real, spacing : Real) : D.Result[Problem, Basis[K]] !{} =
    let indices = for k : Fin K. k
    let count = length(indices)
    let upper = first + real(count) * spacing
    let lower = first - spacing
    let lower_ok <- Math.finite(lower)
    let upper_ok <- Math.finite(upper)
    if lower_ok && upper_ok && spacing > 0.0 && count > 0 then
        return D.Ok({values = values, integrals = integrals, low = lower, high = upper})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        tents_value[K](first, spacing, lag)
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> triangle_integral(spacing, 2.0 * spacing, lag - first + (1.0 - real(k)) * spacing))

export define fir_value[K : Nat](start : Real, width : Real, lag : Real) : Real[Fin K] !{} =
    let indices = for k : Fin K. k
    traverse(indices, k -> box_value(start + real(k) * width, start + real(k + 1) * width, lag))

export define fir[K : Nat](start : Real, width : Real) : D.Result[Problem, Basis[K]] !{} =
    let indices = for k : Fin K. k
    let count = length(indices)
    let upper = start + real(count) * width
    let low_ok <- Math.finite(start)
    let high_ok <- Math.finite(upper)
    if low_ok && high_ok && width > 0.0 && count > 0 then
        return D.Ok({values = values, integrals = integrals, low = start, high = upper})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        fir_value[K](start, width, lag)
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> box_integral(start + real(k) * width, start + real(k + 1) * width, lag))
```

## Causal densities and composition

The Erlang basis is the gamma density of integer shape $k$ and scale $\theta$, whose integral is the regularized incomplete gamma function $P(k,\ell/\theta)$. Scaling multiplies both the kernel and its integral, delaying shifts both, and stacking concatenates the components in their original order.

```qvr
export define erlang_value(shape : Int, scale : Real, lag : Real) : Real !{} =
    if lag > 0.0 then
        let x = lag / scale
        return exp(real(shape - 1) * log(x) - x - lgamma(real(shape))) / scale
    else
        return select(lag == 0.0 && shape == 1, 1.0 / scale, 0.0)

export define erlang(shape : Int, scale : Real) : D.Result[Problem, Basis[1]] !{} =
    let scale_ok <- Math.finite(scale)
    if scale_ok && scale > 0.0 && shape > 0 then
        let high <- Math.inf()
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = high})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- erlang_value(shape, scale, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        return [gammainc(real(shape), max(0.0, lag / scale))]

define stacked_component[A : Nat, B : Nat](left : Real[Fin A], right : Real[Fin B], component : Int) : Real !{} =
    let boundary = length(left)
    if component < boundary then
        return left[component]
    else
        return right[component - boundary]

define stacked_row[A : Nat, B : Nat](left : Real[Fin A], right : Real[Fin B]) : Real[Fin nat_add(A, B)] !{} =
    let indices = for k : Fin nat_add(A, B). k
    traverse(indices, k -> stacked_component(left, right, k))

export define stack[A : Nat, B : Nat](left : Basis[A], right : Basis[B]) : Basis[nat_add(A, B)] !{} =
    return {values = values, integrals = integrals, low = min(left.low, right.low), high = max(left.high, right.high)}
where
    define values(lag : Real) : Real[Fin nat_add(A, B)] !{} =
        let a <- left.values(lag)
        let b <- right.values(lag)
        stacked_row[A, B](a, b)
    define integrals(lag : Real) : Real[Fin nat_add(A, B)] !{} =
        let a <- left.integrals(lag)
        let b <- right.integrals(lag)
        stacked_row[A, B](a, b)

export define scaled[K : Nat](source : Basis[K], scale : Real) : D.Result[Problem, Basis[K]] !{} =
    let valid <- Math.finite(scale)
    if valid then
        return D.Ok({values = values, integrals = integrals, low = source.low, high = source.high})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        let at <- source.values(lag)
        return scale * at
    define integrals(lag : Real) : Real[Fin K] !{} =
        let at <- source.integrals(lag)
        return scale * at

export define delayed[K : Nat](source : Basis[K], shift : Real) : D.Result[Problem, Basis[K]] !{} =
    let valid <- Math.finite(shift)
    let lower = source.low + shift
    let low_ok <- Math.finite(lower)
    let upper = source.high + shift
    if valid && low_ok && upper > lower then
        return D.Ok({values = values, integrals = integrals, low = lower, high = upper})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        source.values(lag - shift)
    define integrals(lag : Real) : Real[Fin K] !{} =
        source.integrals(lag - shift)
```

## Fourier, tabulated, and state-space bases

The Fourier basis orders its components as the constant followed by sine and cosine pairs at positive integer frequencies. A Hann taper multiplies each component by half of one minus the first cosine. The product formulas express each tapered harmonic as a sum of three ordinary harmonics, which gives its integral on arbitrary intervals. A tabulated kernel linearly interpolates consecutive values and integrates the resulting trapezoids, including the partial trapezoid up to the current lag.

```qvr
define frequency(component : Int, duration : Real) : Real !{} =
    return 6.283185307179586 * floor(real(component + 1) / 2.0) / duration

define harmonic(component : Int, duration : Real, lag : Real) : Real !{} =
    if lag < 0.0 || lag >= duration then
        return 0.0
    else
        if component == 0 then
            return 1.0
        else
            let w <- frequency(component, duration)
            return select(component % 2 == 1, sin(w * lag), cos(w * lag))

define harmonic_integral(component : Int, duration : Real, lag : Real) : Real !{} =
    let t = min(duration, max(0.0, lag))
    if component == 0 then
        return t
    else
        let w <- frequency(component, duration)
        let half = sin(0.5 * w * t)
        return select(component % 2 == 1, 2.0 * half * half / w, sin(w * t) / w)

export define fourier_value[K : Nat](duration : Real, lag : Real) : Real[Fin K] !{} =
    let indices = for k : Fin K. k
    traverse(indices, k -> harmonic(k, duration, lag))

export define fourier[K : Nat](duration : Real) : D.Result[Problem, Basis[K]] !{} =
    let indices = for k : Fin K. k
    let finite <- Math.finite(duration)
    if finite && duration > 0.0 && length(indices) > 0 then
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = duration})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        fourier_value[K](duration, lag)
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> harmonic_integral(k, duration, lag))

define hann_integral(component : Int, duration : Real, lag : Real) : Real !{} =
    let base <- harmonic_integral(component, duration, lag)
    if component == 0 then
        let cosine <- harmonic_integral(2, duration, lag)
        return 0.5 * (base - cosine)
    else
        let upper <- harmonic_integral(component + 2, duration, lag)
        if component == 1 then
            return 0.5 * base - 0.25 * upper
        else
            let lower <- harmonic_integral(component - 2, duration, lag)
            return 0.5 * base - 0.25 * (lower + upper)

export define hann_fourier[K : Nat](duration : Real) : D.Result[Problem, Basis[K]] !{} =
    let indices = for k : Fin K. k
    let finite <- Math.finite(duration)
    if finite && duration > 0.0 && length(indices) > 0 then
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = duration})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin K] !{} =
        if lag >= 0.0 && lag < duration then
            let row <- fourier_value[K](duration, lag)
            return row * (0.5 - 0.5 * cos(6.283185307179586 * lag / duration))
        else
            return for k : Fin K. 0.0
    define integrals(lag : Real) : Real[Fin K] !{} =
        let indices = for k : Fin K. k
        traverse(indices, k -> hann_integral(k, duration, lag))

define finite_array[m : Nat](values : Real[Fin m]) : Bool !{} =
    let bound <- Math.inf()
    fold(values, true, valid -> value -> valid && value < bound && value > -bound)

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

define increasing[m : Nat](values : Real[Fin m], i : Int) : Bool !{} =
    if i + 1 < length(values) then
        if values[i + 1] > values[i] then
            increasing[m](values, i + 1)
        else
            return false
    else
        return true

export define tabulated_value[m : Nat](lags : Real[Fin m], heights : Real[Fin m], lag : Real) : Real !{} =
    let indices = for i : Fin m. i
    let pieces <- traverse(indices, i -> table_piece(lags, heights, lag, i))
    return sum(pieces)

export define tabulated[m : Nat](lags : Real[Fin m], heights : Real[Fin m]) : D.Result[Problem, Basis[1]] !{} =
    let count = length(lags)
    let lags_ok <- finite_array[m](lags)
    let heights_ok <- finite_array[m](heights)
    let ordered <- increasing[m](lags, 0)
    if count >= 2 && lags_ok && heights_ok && ordered then
        return D.Ok({values = values, integrals = integrals, low = lags[0], high = lags[count - 1]})
    else
        return D.Err(InvalidParameters)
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

The Cox–de Boor recursion obtains a degree-$p$ component by combining two adjacent degree-$(p-1)$ components, giving a zero contribution to either term whose knot interval has zero width. To integrate component $i$, we append copies of the final knot, evaluate the degree-$(p+1)$ basis, and sum its tail starting at $i$. The integral is this tail times $(t_{i+p+1}-t_i)/(p+1)$, the total area of the component. One copy per original knot provides enough right-end knots for every admitted degree.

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
        let next <- traverse(indices, i -> spline_step(knots, previous, lag, level, i))
        spline_level[m](knots, next, lag, degree, level + 1)

define spline_row[m : Nat](knots : Real[Fin m], degree : Int, lag : Real) : Real[Fin m] !{} =
    let indices = for i : Fin m. i
    let initial <- traverse(indices, i -> spline_start(knots, lag, i))
    spline_level[m](knots, initial, lag, degree, 1)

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

define ordered_knots[m : Nat](knots : Real[Fin m], i : Int) : Bool !{} =
    if i + 1 < length(knots) then
        if knots[i] <= knots[i + 1] then
            ordered_knots[m](knots, i + 1)
        else
            return false
    else
        return true

export define bspline[K : Nat, m : Nat](degree : Int, knots : Real[Fin m]) : D.Result[Problem, Basis[K]] !{} =
    let indices = for i : Fin K. i
    let count = length(knots)
    let finite <- finite_array[m](knots)
    let ordered <- ordered_knots[m](knots, 0)
    if finite && ordered && degree >= 0 && length(indices) > 0 && count == length(indices) + degree + 1 then
        if knots[0] < knots[count - 1] then
            return D.Ok({values = values, integrals = integrals, low = knots[0], high = knots[count - 1]})
        else
            return D.Err(InvalidParameters)
    else
        return D.Err(InvalidParameters)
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

For a linear system with transition generator $A$, input vector $b$, and readout $c$, the response at a nonnegative lag is $c^\mathsf{T}\exp(A\ell)b$. The integral uses the upper-right column of the exponential of the block matrix with first row of blocks $(A,b)$ and lower row zero, a construction that also applies when $A$ is singular.

```qvr
export define linear_system_value[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], c : Real[Fin d], lag : Real) : Real !{} =
    if lag >= 0.0 then
        let propagated = matmul(expm(lag * a), b)
        return sum(c * propagated)
    else
        return 0.0

define augmented_entry[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], i : Int, j : Int) : Real !{} =
    let extent = length(b)
    if i == extent then
        return 0.0
    else
        if j == extent then
            return b[i]
        else
            return a[i, j]

define augmented_row[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], i : Int) : Real[Fin nat_add(d, 1)] !{} =
    let indices = for j : Fin nat_add(d, 1). j
    traverse(indices, j -> augmented_entry(a, b, i, j))

define finite_row[d : Nat](valid : Bool, row : Real[Fin d]) : Bool !{} =
    let finite <- finite_array[d](row)
    return valid && finite

export define linear_system[d : Nat](a : Real[Fin d, Fin d], b : Real[Fin d], c : Real[Fin d]) : D.Result[Problem, Basis[1]] !{} =
    let a_ok <- fold(a, true, valid -> row -> finite_row(valid, row))
    let b_ok <- finite_array[d](b)
    let c_ok <- finite_array[d](c)
    if a_ok && b_ok && c_ok && length(b) > 0 then
        let high <- Math.inf()
        return D.Ok({values = values, integrals = integrals, low = 0.0, high = high})
    else
        return D.Err(InvalidParameters)
where
    define values(lag : Real) : Real[Fin 1] !{} =
        let at <- linear_system_value[d](a, b, c, lag)
        return [at]
    define integrals(lag : Real) : Real[Fin 1] !{} =
        if lag > 0.0 then
            let indices = for i : Fin nat_add(d, 1). i
            let augmented <- traverse(indices, i -> augmented_row(a, b, i))
            let integral = expm(lag * augmented)
            let extent = length(b)
            let column = for i : Fin d. integral[i, extent]
            return [sum(c * column)]
        else
            return [0.0]
```

## Tests

The closed-form cases check the triangular peak, the partition formed by adjacent tents, the cubic spline on uniform knots, and the accumulated response of the tabulated and causal kernels. Each derivative check uses five lags away from the constructor's discontinuities.

```qvr
define derivatives[K : Nat](made : D.Result[Problem, Basis[K]], checkpoints : Real[Fin 5]) : Bool !{} =
    case made
        D.Err(_) =>
            return false
        D.Ok(constructed) =>
            let checked <- basis[K, 5](constructed.values, constructed.integrals, constructed.low, constructed.high, checkpoints, 1e-6)
            case checked
                D.Ok(_) =>
                    return true
                D.Err(_) =>
                    return false

define triangle_example() : Bool !{} =
    let made <- triangle(0.5, 1.0)
    case made
        D.Err(_) =>
            return false
        D.Ok(b) =>
            let peak <- b.values(0.5)
            let before <- b.values(-0.1)
            let after <- b.values(1.1)
            let area <- b.integrals(1.0)
            return peak[0] == 1.0 && before[0] == 0.0 && after[0] == 0.0 && area[0] == 0.5

define tent_example() : Bool !{} =
    let made <- tents[7](0.1, 0.1)
    case made
        D.Err(_) =>
            return false
        D.Ok(b) =>
            let values <- b.values(0.35)
            return abs(values[2] + values[3] - 1.0) < 1e-12 && abs(sum(values) - 1.0) < 1e-12

define integrated_examples() : Bool !{} =
    let spline <- bspline[4, 8](3, [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
    let gamma <- erlang(2, 1.0)
    let table <- tabulated[3]([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
    let system <- linear_system[1]([[-1.0]], [1.0], [1.0])
    case (spline, gamma, table, system)
        (D.Ok(b), D.Ok(g), D.Ok(t), D.Ok(s)) =>
            let center <- b.values(0.0)
            let neighbor <- b.values(1.0)
            let cumulative <- g.integrals(1.0)
            let trapezoids <- t.integrals(1.5)
            let decay <- s.values(1.0)
            let integrated <- s.integrals(1.0)
            return abs(center[1] - 2.0 / 3.0) < 1e-12 && abs(neighbor[1] - 1.0 / 6.0) < 1e-12 && abs(cumulative[0] - 0.26424111765711533) < 1e-12 && abs(trapezoids[0] - 1.75) < 1e-12 && abs(decay[0] - exp(-1.0)) < 1e-12 && abs(integrated[0] - (1.0 - exp(-1.0))) < 1e-12
        _ =>
            return false

define all_derivatives() : Bool !{} =
    let triangle_basis <- triangle(0.5, 1.0)
    let box_basis <- box(0.0, 1.0)
    let tent_basis <- tents[7](0.1, 0.1)
    let fir_basis <- fir[3](0.0, 1.0)
    let spline_basis <- bspline[4, 8](3, [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0])
    let periodic_basis <- fourier[3](1.0)
    let gamma_basis <- erlang(2, 1.0)
    let table_basis <- tabulated[3]([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
    let system_basis <- linear_system[1]([[-1.0]], [1.0], [1.0])
    let checkpoints = [0.11, 0.23, 0.36, 0.61, 0.83]
    let triangular <- derivatives[1](triangle_basis, checkpoints)
    let rectangular <- derivatives[1](box_basis, checkpoints)
    let tents_ok <- derivatives[7](tent_basis, [0.05, 0.15, 0.25, 0.35, 0.45])
    let fir_ok <- derivatives[3](fir_basis, [0.15, 0.45, 1.25, 1.75, 2.5])
    let spline_ok <- derivatives[4](spline_basis, [-2.3, -0.5, 0.3, 1.5, 3.5])
    let periodic <- derivatives[3](periodic_basis, checkpoints)
    let gamma_ok <- derivatives[1](gamma_basis, checkpoints)
    let table_ok <- derivatives[1](table_basis, [0.15, 0.55, 0.75, 1.25, 1.75])
    let system_ok <- derivatives[1](system_basis, checkpoints)
    return triangular && rectangular && tents_ok && fir_ok && spline_ok && periodic && gamma_ok && table_ok && system_ok

define composed_example() : Bool !{} =
    let pulse <- triangle(0.5, 1.0)
    let taps <- fir[2](0.0, 1.0)
    case (pulse, taps)
        (D.Ok(p), D.Ok(t)) =>
            let shifted <- delayed[2](t, 0.5)
            let enlarged <- scaled[1](p, 3.0)
            case (shifted, enlarged)
                (D.Ok(d), D.Ok(s)) =>
                    let combined <- stack[1, 2](s, d)
                    let values <- combined.values(0.5)
                    let areas <- combined.integrals(1.75)
                    return combined.low == 0.0 && combined.high == 2.5 && values[0] == 3.0 && values[1] == 1.0 && values[2] == 0.0 && areas[0] == 1.5 && areas[1] == 1.0 && areas[2] == 0.25
                _ =>
                    return false
        _ =>
            return false

test "the triangle has a unit peak and the integral of its support" [numbers=float64] =
    expect triangle_example()

test "neighboring tents sum to one between their peaks" [numbers=float64] =
    expect tent_example()

test "the spline, Erlang, tabulated, and dynamical bases match closed forms" [numbers=float64] =
    expect integrated_examples()

test "the basis integrals differentiate to their kernels at five interior lags" [numbers=float64] =
    expect all_derivatives()

test "stacking retains scaled and delayed kernel components in order" [numbers=float64] =
    expect composed_example()
```


A full cycle integrates the taper to half the duration. Its product with
the first cosine integrates to minus one quarter of the duration. The
first sine and the higher harmonics have integral zero over the cycle.

```qvr
define hann_fixture() : Bool !{} =
    let candidate <- hann_fourier[5](4.0)
    case candidate
        D.Ok(tapered) =>
            let quarter <- tapered.values(1.0)
            let area <- tapered.integrals(5.0)
            let before <- tapered.integrals(-1.0)
            return abs(quarter[0] - 0.5) < 1e-12 && abs(quarter[1] - 0.5) < 1e-12 && abs(quarter[2]) < 1e-12 && sum(abs(area - [2.0, 0.0, -1.0, 0.0, 0.0])) < 1e-12 && sum(abs(before)) == 0.0
        D.Err(_) =>
            return false

test "Hann-tapered harmonics give the integrated first cosine and constant" [numbers=float64] =
    expect hann_fixture()
```
