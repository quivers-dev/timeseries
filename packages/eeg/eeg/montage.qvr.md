---
title: "Spherical spline montages"
description: "Spherical spline weights for interpolating failed electrodes and for the reference-free surface Laplacian and current source density."
---

Electrodes sample the potential at a limited number of sites. Estimating it elsewhere serves two purposes: replacing a channel that failed during a recording, and computing the surface Laplacian, a spatial derivative that does not depend on the reference. This module does both with the spherical splines of [Perrin et al. (1989)](https://doi.org/10.1016/0013-4694(89)90180-6).

## Spherical splines

Electrode positions are measured from the center of the head and projected onto a unit sphere, so that electrode $i$ is a unit vector $e_i$. The interpolant is a constant plus a weighted sum of functions centered at the electrodes,

$$V(x) = b + \sum_i c_i\, g_m(x \cdot e_i), \qquad
g_m(x) = \frac{1}{4\pi} \sum_{n=1}^{N} \frac{2n+1}{[n(n+1)]^m} P_n(x),$$

where $P_n$ is the Legendre polynomial of degree $n$. A larger order $m$ suppresses the higher degrees and gives a smoother surface.

The parameter `Degree` is $N + 1$, since it counts degree zero, whose weight is zero. An order of 4 with $N = 50$, for instance, is `Degree = 51` and `order = 4.0`.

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

## Weights

Let $G_{ij} = g_m(e_i \cdot e_j)$, and let $\lambda \geq 0$ be a smoothing constant. Given potentials $y$ at the electrodes, the coefficients solve ([Kayser & Tenke, 2006, §2.4 and Appendix A2](https://doi.org/10.1016/j.clinph.2005.08.034))

$$(G + \lambda I)\, c + b\,\mathbf{1} = y, \qquad \mathbf{1}^{\mathsf T} c = 0.$$

The solution is linear in $y$, so the interpolated potentials are $yW$ for a matrix $W$ that depends only on the positions. `interpolate` returns $W$, with a row for each electrode and a column for each target. To replace failed channels, the working electrodes are passed as `electrodes` and the positions of the failed ones as `targets`.

The spherical Laplacian of $P_n(x \cdot e_i)$ on a sphere of radius $r$ is $-n(n+1)/r^2$ times the function itself. Applying it to the interpolant removes $b$ and lowers the order of each kernel by one,

$$\nabla^2 V(x) = -\frac{1}{r^2} \sum_i c_i\, g_{m-1}(x \cdot e_i).$$

A change of reference adds the same constant to every electrode, which changes only $b$, so the Laplacian does not depend on the reference. `surface_laplacian` returns its weights, and `current_source_density` returns their negatives, following the convention that current flowing outward through the scalp is positive. The result is in units of potential per squared unit of $r$.

The implementation adds $\mathbf{1}\mathbf{1}^{\mathsf T}/C$ to $G + \lambda I$, for $C$ electrodes. This does not change the solution, since $\mathbf{1}^{\mathsf T} c = 0$, and it allows a Cholesky factorization when the constant vector is the only direction in which $G$ is singular.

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

## Examples

With electrodes at the two poles and $N = 1$, the interpolant of potentials $(2, 4)$ is $V = 3 - z$, so its value at the equator is $3$. On a sphere of radius 2, its Laplacian is $-2/r^2 = -1/2$ times $-z$, or $z/2$. The second test also checks that adding 10 to both potentials leaves the Laplacian unchanged.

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

## References

- Kayser, J., & Tenke, C. E. (2006). Principal components analysis of Laplacian waveforms as a generic method for identifying ERP generator patterns: I. Evaluation with auditory oddball tasks. *Clinical Neurophysiology*, 117(2), 348–368. [doi:10.1016/j.clinph.2005.08.034](https://doi.org/10.1016/j.clinph.2005.08.034)
- Perrin, F., Pernier, J., Bertrand, O., & Echallier, J. F. (1989). Spherical splines for scalp potential and current density mapping. *Electroencephalography and Clinical Neurophysiology*, 72(2), 184–187. [doi:10.1016/0013-4694(89)90180-6](https://doi.org/10.1016/0013-4694(89)90180-6)
