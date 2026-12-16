# Spherical spline montages

An electrode location is a direction from the declared center of the head.
The spline projects each nonzero location onto the unit sphere. It uses the
kernel

$$
g_m(x) = \frac{1}{4\pi} \sum_{n=1}^{N}
  \frac{2n+1}{[n(n+1)]^m} P_n(x).
$$

The static `Degree` extent includes degree zero, whose weight is zero.
Use `Degree = 51` for 50 terms, `order = 4` for the spline order, and a
nonnegative smoothing constant. For the surface Laplacian, each term is
multiplied by the eigenvalue $-n(n+1)/r^2$. Current source density (CSD)
uses the opposite sign. The radius $r$ is positive and determines the
length unit of the derivative.
[Kayser and Tenke (2006, §2.4 and Appendix A2)](https://doi.org/10.1016/j.clinph.2005.08.034)

```qvr
define kernel_table[Left : Nat, Right : Nat, Degree : Nat](
    cosine : Real[Fin Left, Fin Right], order : Real,
) : Real[Fin Left, Fin Right] !{} =
    let bounded = select(cosine < -1.0, -1.0, select(cosine > 1.0, 1.0, cosine))
    let degrees = for n : Fin Degree. real(n)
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

Let $A=G+\lambda I$ be the smoothed Gram matrix of the recorded montage.
The spline coefficients solve $Ac+b\mathbf 1=y$ with $\mathbf 1^\top c=0$.
Adding $\mathbf 1\mathbf 1^\top/C$ to $A$ preserves the constrained system
while allowing a Cholesky solve when only the constant mode is singular.
Each column of the returned matrix is the weight vector for one target.
Apply the matrix on the right of a recording with channel columns. To
fill bad channels, use the retained electrodes as inputs and the missing
locations as targets.

```qvr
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
) : Real[Fin Channel, Fin Site] !{} =
    let matrix <- weights[Channel, Site, Degree](electrodes, targets, order, smoothing, 1.0, order)
    return matrix

export define surface_laplacian[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real, radius : Real,
) : Real[Fin Channel, Fin Site] !{} =
    let matrix <- weights[Channel, Site, Degree](electrodes, targets, order, smoothing, 0.0, order - 1.0)
    return -matrix / (radius * radius)

export define current_source_density[Channel : Nat, Site : Nat, Degree : Nat](
    electrodes : Real[Fin Channel, Fin 3], targets : Real[Fin Site, Fin 3],
    order : Real, smoothing : Real, radius : Real,
) : Real[Fin Channel, Fin Site] !{} =
    let matrix <- surface_laplacian[Channel, Site, Degree](electrodes, targets, order, smoothing, radius)
    return -matrix
```

With only degree one and electrodes at the two poles, the interpolant of
$(2,4)$ is $3-z$. Its value at the equator is 3. The Laplacian of the
nonconstant part multiplies it by $-2/r^2$, so a shift in the voltages
leaves the Laplacian unchanged.

```qvr
define interpolation_example() : Bool !{} =
    let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
    let targets = [[0.0, 0.0, 3.0], [1.0, 0.0, 0.0], [0.0, 0.0, -3.0]]
    let w <- interpolate[2, 3, 2](poles, targets, 4.0, 0.0)
    let y = matmul([[2.0, 4.0]], w)
    return sum(sum(abs(y - [[2.0, 3.0, 4.0]]))) < 1e-12

define laplacian_example() : Bool !{} =
    let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]
    let w <- surface_laplacian[2, 2, 2](poles, poles, 4.0, 0.0, 2.0)
    let x = matmul([[2.0, 4.0], [12.0, 14.0]], w)
    let csd <- current_source_density[2, 2, 2](poles, poles, 4.0, 0.0, 2.0)
    let y = matmul([[2.0, 4.0]], csd)
    return sum(sum(abs(x - [[0.5, -0.5], [0.5, -0.5]]))) < 1e-12 && sum(sum(abs(y - [[-0.5, 0.5]]))) < 1e-12

test "spherical interpolation recovers the measured values and a missing location" [numbers=float64] =
    expect interpolation_example()

test "the Laplacian follows the harmonic eigenvalue and removes any constant reference" [numbers=float64] =
    expect laplacian_example()
```
