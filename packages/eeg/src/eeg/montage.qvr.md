---
title: "Spherical spline montages"
description: "Spherical spline weights for interpolating failed electrodes and for the reference-free surface Laplacian and current source density."
---

An analysis often needs the scalp potential at a site that has no working electrode. Electrodes sample the potential at a limited number of sites, and an estimate elsewhere serves two purposes. It replaces a channel that failed during a recording, and it yields the surface Laplacian, a second spatial derivative that does not depend on the reference. This module computes both with the spherical splines of [Perrin et al. (1989)](https://doi.org/10.1016/0013-4694(89)90180-6).

## Spherical splines

Electrode positions are measured from the center of the head and projected onto a unit sphere, so that electrode $i$ is a unit vector $e_i$. The interpolant is a constant plus a weighted sum of functions centered at the electrodes,

$$V(x) = b + \sum_i c_i\, g_m(x \cdot e_i), \qquad
g_m(x) = \frac{1}{4\pi} \sum_{n=1}^{N} \frac{2n+1}{[n(n+1)]^m} P_n(x),$$

where $P_n$ is the Legendre polynomial of degree $n$ and the argument of $g_m$ is the cosine of the angle between a point and an electrode. A larger order $m$ gives the higher degrees less weight and thus a smoother surface. The implementation truncates the series at degree $N$.

`spline_kernel` evaluates $g_m$ at one cosine, which it first clamps to $[-1, 1]$ so that rounding in a dot product of unit vectors cannot leave the domain of the polynomials. The static parameter `Degree` is $N + 1$, since it counts degree zero, whose weight is zero. An order of 4 with $N = 50$, for instance, is `Degree = 51` and `order = 4.0`. The order is a real number and need not be an integer.

```qvr
import std.data as D
import std.math as Math

define kernel_table[Left : Nat, Right : Nat, Degree : Nat](
    cosine : Real[Fin Left, Fin Right], order : Real,
) : Real[Fin Left, Fin Right] !{} =
    let bounded = select(cosine < -1.0, -1.0, select(cosine > 1.0, 1.0, cosine))
    let degrees = for n : Fin Degree. real(int(n))
    let positive = select(degrees > 0.0, degrees, 1.0)
    let weights = select(degrees > 0.0, (2.0 * positive + 1.0) / pow(positive * (positive + 1.0), order), 0.0)
    let polynomials = legendre_table(bounded, size=Degree)
    return for i : Fin Left, j : Fin Right. sum(polynomials[i, j] * weights) / 12.566370614359172

export define spline_kernel[Degree : Nat](cosine : Real, order : Real) : Real !{} =
    let value <- kernel_table[1, 1, Degree]([[cosine]], order)
    return value[0, 0]

define unit_directions[Site : Nat](positions : Real[Fin Site, Fin 3]) : Real[Fin Site, Fin 3] !{} =
    return map(positions, point -> point / sqrt(sum(point * point)))
```

## Weights

Let $G_{ij} = g_m(e_i \cdot e_j)$, and let $\lambda \geq 0$ be a smoothing constant. Given potentials $y$ at the electrodes, the coefficients solve ([Kayser and Tenke, 2006](https://doi.org/10.1016/j.clinph.2005.08.034))

$$(G + \lambda I)\, c + b\,\mathbf{1} = y, \qquad \mathbf{1}^{\mathsf T} c = 0.$$

The solution is linear in $y$, so that the interpolated potentials at a set of targets are $yW$ for a matrix $W$ that depends only on the positions, the order, the truncation, and $\lambda$. `interpolate` returns $W$ in `Ok`, with a row for each electrode and a column for each target. To replace failed channels, pass the working electrodes as `electrodes` and the positions of the failed ones as `targets`. With $\lambda = 0$ the interpolant passes through the measured values, and a positive $\lambda$ trades that agreement for smoothness.

The spherical Laplacian of $P_n(x \cdot e_i)$ on a sphere of radius $r$ is $-n(n+1)/r^2$ times the function itself. Applying it to the interpolant thus removes $b$ and lowers the order of each kernel by one,

$$\nabla^2 V(x) = -\frac{1}{r^2} \sum_i c_i\, g_{m-1}(x \cdot e_i).$$

A change of reference adds the same constant to every electrode, which changes only $b$, and so the Laplacian does not depend on the reference. `surface_laplacian` returns the weights of this expression, with the coefficients $c$ still fitted at order $m$. `current_source_density` returns their negatives, following the convention that current flowing outward through the scalp is positive. Both results are in units of potential per squared unit of `radius`, and neither is multiplied by a conductivity.

The implementation adds $\mathbf{1}\mathbf{1}^{\mathsf T}/C$ to $G + \lambda I$, for $C$ electrodes. This does not change the solution, since $\mathbf{1}^{\mathsf T} c = 0$, and it permits a Cholesky factorization when the constant vector is the only direction in which $G + \lambda I$ is singular. The factorization fails if the matrix is singular in another direction, which happens with $\lambda = 0$ when two electrodes project to the same point or when $N$ is too small for the number of electrodes. The functions do not detect that case, and the failure of the factorization is not one of the problems below.

An electrode or target at the center of the head has no projection, and the three functions refuse it. Each returns a `Result` whose error is a `MontageProblem`, and it refuses its inputs for the first of the following reasons that applies: (i) a position that is not finite or that is at the center of the head (`InvalidPosition`); (ii) a smoothing constant that is negative or not finite (`InvalidSmoothing`); (iii) an order that is not finite (`InvalidOrder`); and (iv) for the Laplacian and the current source density, a radius that is not positive and finite (`InvalidRadius`). The block below defines the problems, the private checks `placed` and `input_issue`, the private solve `weights`, and the three exported functions.

```qvr
export family MontageProblem : Type deriving (Eq)
    constructor InvalidPosition : MontageProblem
    constructor InvalidSmoothing : MontageProblem
    constructor InvalidOrder : MontageProblem
    constructor InvalidRadius : MontageProblem

define placed[Site : Nat](positions : Real[Fin Site, Fin 3]) : Bool !{} =
    let ok = for i : Fin Site. int(sum(abs(positions[i] - positions[i])) == 0.0 && sum(positions[i] * positions[i]) > 0.0)
    return sum(ok) == length(ok)

define input_issue[Channel : Nat, Site : Nat](electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3], order : Real, smoothing : Real) : D.Option[MontageProblem] !{} =
    let measured <- placed[Channel](electrodes)
    let queried <- placed[Site](targets)
    let smooth_ok <- Math.finite(smoothing)
    let order_ok <- Math.finite(order)
    if not (measured && queried) then
        return D.Some(InvalidPosition)
    else
        if not smooth_ok || smoothing < 0.0 then
            return D.Some(InvalidSmoothing)
        else
            if not order_ok then
                return D.Some(InvalidOrder)
            else
                return D.None

define weights[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real, constant : Real, exponent : Real,
) : Real[Fin Channel, Fin Site] !{} =
    let measured <- unit_directions[Channel](electrodes)
    let query <- unit_directions[Site](targets)
    let gram <- kernel_table[Channel, Channel, Degree](matmul(measured, transpose(measured)), order)
    let cross <- kernel_table[Channel, Site, Degree](matmul(measured, transpose(query)), exponent)
    let common = for channel : Fin Channel. 1.0
    let lower = cholesky(gram + smoothing * diag(common) + outer(common, common) / sum(common))
    let shared = cholesky_solve(lower, common)
    let unadjusted = cholesky_solve(lower, cross)
    let offset = (constant - sum(unadjusted, axis=0)) / sum(shared)
    return unadjusted + outer(shared, offset)

export define interpolate[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real,
) : D.Result[MontageProblem, Real[Fin Channel, Fin Site]] !{} =
    let issue <- input_issue[Channel, Site](electrodes, targets, order, smoothing)
    case issue
        D.Some(problem) =>
            return D.Err(problem)
        D.None =>
            let matrix <- weights[Channel, Site, Degree](electrodes, targets, order, smoothing, 1.0, order)
            return D.Ok(matrix)

export define surface_laplacian[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real, radius : Real,
) : D.Result[MontageProblem, Real[Fin Channel, Fin Site]] !{} =
    let issue <- input_issue[Channel, Site](electrodes, targets, order, smoothing)
    let radius_ok <- Math.finite(radius)
    case issue
        D.Some(problem) =>
            return D.Err(problem)
        D.None =>
            if radius_ok && radius > 0.0 then
                let matrix <- weights[Channel, Site, Degree](electrodes, targets, order, smoothing, 0.0, order - 1.0)
                return D.Ok(-matrix / (radius * radius))
            else
                return D.Err(InvalidRadius)

export define current_source_density[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real, radius : Real,
) : D.Result[MontageProblem, Real[Fin Channel, Fin Site]] !{} =
    let laplacian <- surface_laplacian[Channel, Site, Degree](electrodes, targets, order, smoothing, radius)
    case laplacian
        D.Ok(matrix) =>
            return D.Ok(-matrix)
        D.Err(problem) =>
            return D.Err(problem)
```

## Examples

With electrodes at the two poles and $N = 1$, each kernel is proportional to $z$, and the interpolant of potentials $(2, 4)$ is $V = 3 - z$. The first test checks its value at three targets, two of which lie beyond the poles at three times the radius and are projected onto them. The measured values $2$ and $4$ are recovered there, and the value at the equator is $3$.

On a sphere of radius 2, the Laplacian of $-z$ is $-2/r^2 = -1/2$ times $-z$, or $z/2$, which is $1/2$ at the north pole and $-1/2$ at the south. The second test checks these values, checks that adding 10 to both potentials leaves them unchanged, and checks that the current source density has the opposite sign.

Both tests compare sums of absolute errors with $10^{-12}$. With a single degree, the factor $1/(4\pi)$ and the weight $2n + 1$ cancel between the fit and the evaluation, and so the first two tests constrain the exponent $m - 1$ of the Laplacian and the treatment of $b$ alone.

Two further tests fix the relative weights of the degrees. The third test requires `spline_kernel[3](1.0, 1.0)` to equal $(3/2 + 5/6)/(4\pi)$ to within $10^{-12}$. The fourth fits four electrodes at $(0,0,1)$, $(1,0,0)$, $(0,1,0)$, and $(-1,0,0)$ with the potentials 1, 2, 3, and 4, with order 2, three degrees, and no smoothing, and compares the interpolated values at three points with reference values. Those values come from the host check `checks/test_eeg_reference_values.py`, which solves the bordered system above directly, with $b$ as an unknown, where `weights` adds the rank-one term and uses a Cholesky factorization.

The fifth test repeats the four-electrode fit with the smoothing constant $\lambda = 1/2$ and compares it with the values of the same check at that constant, which differ from the unsmoothed values at every target. Without smoothing, the factor $1/(4\pi)$ cancels between the fit and the evaluation whatever the number of degrees, and so only the third and the fifth tests constrain it.

The last test checks the refusals. An electrode at the center of the head and a target with an undefined coordinate give `InvalidPosition`, smoothing constants of $-0.1$ and $\infty$ give `InvalidSmoothing`, an undefined order gives `InvalidOrder`, and radii of $0$ and $-2$ give `InvalidRadius`. A negative smoothing constant with a zero radius gives `InvalidSmoothing`, since the smoothing constant is checked before the radius.

```qvr
define interpolation_example() : Bool !{} =
    let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
    let targets = [[0.0, 0.0, 3.0], [1.0, 0.0, 0.0], [0.0, 0.0, -3.0]]
    let fitted <- interpolate[2, 3, 2](poles, targets, 4.0, 0.0)
    case fitted
        D.Ok(w) =>
            let y = matmul([[2.0, 4.0]], w)
            return sum(sum(abs(y - [[2.0, 3.0, 4.0]]))) < 1e-12
        D.Err(_) =>
            return false

define laplacian_example() : Bool !{} =
    let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
    let laplacian <- surface_laplacian[2, 2, 2](poles, poles, 4.0, 0.0, 2.0)
    let density <- current_source_density[2, 2, 2](poles, poles, 4.0, 0.0, 2.0)
    case (laplacian, density)
        (D.Ok(w), D.Ok(csd)) =>
            let x = matmul([[2.0, 4.0], [12.0, 14.0]], w)
            let y = matmul([[2.0, 4.0]], csd)
            return sum(sum(abs(x - [[0.5, -0.5], [0.5, -0.5]]))) < 1e-12 && sum(sum(abs(y - [[-0.5, 0.5]]))) < 1e-12
        _ =>
            return false

test "spherical interpolation recovers the measured values and a missing location" [numbers=float64] =
    expect interpolation_example()

test "the Laplacian follows the harmonic eigenvalue and removes any constant reference" [numbers=float64] =
    expect laplacian_example()

define four_electrodes(smoothing : Real, expected : Real[Fin 3]) : Bool !{} =
    let electrodes = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]]
    let targets = [[0.0, 0.0, -1.0], [1.0, 1.0, 1.0], [0.0, 0.0, 2.0]]
    let fitted <- interpolate[4, 3, 4](electrodes, targets, 2.0, smoothing)
    case fitted
        D.Ok(w) =>
            let y = matmul([[1.0, 2.0, 3.0, 4.0]], w)
            return sum(abs(y[0] - expected)) < 1e-12
        D.Err(_) =>
            return false

define higher_degree_example() : Bool !{} =
    four_electrodes(0.0, [3.7081581160639194, 1.6064943966034493, 1.0])

define smoothed_example() : Bool !{} =
    four_electrodes(0.5, [2.644258784344463, 2.356720598650543, 2.310995985480249])

define montage_refusals() : Bool !{} =
    let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
    let centered = [[0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]
    let undefined <- Math.nan()
    let infinity <- Math.inf()
    let unplaced = [[0.0, 0.0, 1.0], [0.0, undefined, -1.0]]
    let center <- interpolate[2, 2, 2](centered, poles, 4.0, 0.0)
    let target <- interpolate[2, 2, 2](poles, unplaced, 4.0, 0.0)
    let negative <- interpolate[2, 2, 2](poles, poles, 4.0, -0.1)
    let unbounded <- interpolate[2, 2, 2](poles, poles, 4.0, infinity)
    let order <- interpolate[2, 2, 2](poles, poles, undefined, 0.0)
    let flat <- surface_laplacian[2, 2, 2](poles, poles, 4.0, 0.0, 0.0)
    let inverted <- current_source_density[2, 2, 2](poles, poles, 4.0, 0.0, -2.0)
    let both <- surface_laplacian[2, 2, 2](poles, poles, 4.0, -1.0, 0.0)
    case (center, target, negative, unbounded, order, flat, inverted, both)
        (D.Err(InvalidPosition), D.Err(InvalidPosition), D.Err(InvalidSmoothing), D.Err(InvalidSmoothing), D.Err(InvalidOrder), D.Err(InvalidRadius), D.Err(InvalidRadius), D.Err(InvalidSmoothing)) =>
            return true
        _ =>
            return false

define kernel_value() : Real !{} =
    let value <- spline_kernel[3](1.0, 1.0)
    return value

test "the kernel weights each degree by its order and normalization" [numbers=float64] =
    expect kernel_value() == (3.0 / 2.0 + 5.0 / 6.0) / 12.566370614359172 within 1e-12

test "interpolation through four electrodes weights three degrees" [numbers=float64] =
    expect higher_degree_example()

test "a smoothing constant trades the measured values for a smoother surface" [numbers=float64] =
    expect smoothed_example()

test "positions, smoothing constants, orders and radii outside their domains are refused in order" [numbers=float64] =
    expect montage_refusals()
```

## References

- Kayser, J., & Tenke, C. E. (2006). Principal components analysis of Laplacian waveforms as a generic method for identifying ERP generator patterns: I. Evaluation with auditory oddball tasks. *Clinical Neurophysiology*, 117(2), 348–368. [doi:10.1016/j.clinph.2005.08.034](https://doi.org/10.1016/j.clinph.2005.08.034)
- Perrin, F., Pernier, J., Bertrand, O., & Echallier, J. F. (1989). Spherical splines for scalp potential and current density mapping. *Electroencephalography and Clinical Neurophysiology*, 72(2), 184–187. [doi:10.1016/0013-4694(89)90180-6](https://doi.org/10.1016/0013-4694(89)90180-6)
