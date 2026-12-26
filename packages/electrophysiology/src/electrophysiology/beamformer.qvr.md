---
title: "Unit-gain beamformers"
description: "LCMV weights from a channel covariance and DICS weights from a cross-spectral matrix, for estimating activity at one source location."
---

A beamformer estimates the activity at one location by a weighted sum of the channels, with weights that pass activity from that location and suppress everything else. Unlike the estimates in [`inverse`](inverse.qvr.md), it needs no model of the other sources, since their effect is measured by the covariance of the recording.

## Minimum-variance weights

Let $l$ be the lead field of the location for a fixed orientation, with one entry for each channel, and let $C$ be the covariance of the channels. The linearly constrained minimum variance (LCMV) beamformer of [Van Veen et al. (1997)](https://doi.org/10.1109/10.623056) has the weights

$$w = \operatorname*{arg\,min}_{w^{\mathsf T} l = 1} w^{\mathsf T} C w = \frac{C^{-1} l}{l^{\mathsf T} C^{-1} l}.$$

The constraint gives activity at the location unit gain, so any reduction in the variance of the output comes from other sources and noise. The variance that remains, $w^{\mathsf T} C w = 1/(l^{\mathsf T} C^{-1} l)$, is the estimate of power at the location. This estimate is unreliable when sources at two locations are strongly correlated, since the weights can then use one to cancel the other.

Van Veen et al. state the filter for a lead field with a column for each of three orientations. `lcmv` computes the case of a single column, and so a caller with a free orientation chooses the orientation before calling it.

`dics` applies the same construction in the frequency domain, as in the dynamic imaging of coherent sources (DICS) of [Gross et al. (2001)](https://doi.org/10.1073/pnas.98.2.694). There $C$ is the Hermitian cross-spectral matrix of the channels at a frequency, and conjugate transposes replace the transposes, so that the weights are $C^{-1} l / (l^{\mathsf H} C^{-1} l)$ and satisfy $w^{\mathsf H} l = 1$.

Both functions take the lead field and the matrix $C$ and return the weights, with one entry for each channel. The type checker establishes the shapes and nothing else. Neither function checks that $C$ is symmetric or Hermitian and positive definite, that it is invertible, or that $l$ is nonzero.

A covariance estimated from fewer samples than channels, or from referenced or projected data, is singular, and the linear solve then fails. Neither function adds a regularization term, so add one to $C$ before the call if it is wanted.

The two filters are one construction over two fields of scalars, and they differ in whether the gain $l^{*}w$ conjugates the lead field. `Scalars` is the signature of a field of scalars with the three operations that the construction uses. `linear_solve` solves a system against the matrix $C$, `gain` gives $l^{*}v$ for a vector $v$, and `scale` divides a vector by a scalar. `RealScalars` and `ComplexScalars` are its instances, and the gain of `ComplexScalars` conjugates the lead field.

`beam` takes the field of scalars as a module argument. It solves once for $C^{-1} l$, computes the gain of that vector, and divides the vector by the gain. `lcmv` and `dics` are `beam` over the two instances.

```qvr
export signature Scalars
    family Scalar : Type
    define linear_solve[C : Nat](covariance : Scalar[Fin C, Fin C], lead : Scalar[Fin C]) : Scalar[Fin C] !{}
    define gain[C : Nat](lead : Scalar[Fin C], weighted : Scalar[Fin C]) : Scalar !{}
    define scale[C : Nat](weighted : Scalar[Fin C], g : Scalar) : Scalar[Fin C] !{}

export module RealScalars : Scalars
    export family Scalar : Type = Real
    export define linear_solve[C : Nat](covariance : Real[Fin C, Fin C], lead : Real[Fin C]) : Real[Fin C] !{} =
        return solve(covariance, lead)
    export define gain[C : Nat](lead : Real[Fin C], weighted : Real[Fin C]) : Real !{} =
        return sum(lead * weighted)
    export define scale[C : Nat](weighted : Real[Fin C], g : Real) : Real[Fin C] !{} =
        return weighted / g

# The gain of a complex filter conjugates the lead field.
export module ComplexScalars : Scalars
    export family Scalar : Type = Complex
    export define linear_solve[C : Nat](covariance : Complex[Fin C, Fin C], lead : Complex[Fin C]) : Complex[Fin C] !{} =
        return solve(covariance, lead)
    export define gain[C : Nat](lead : Complex[Fin C], weighted : Complex[Fin C]) : Complex !{} =
        return sum(conj(lead) * weighted)
    export define scale[C : Nat](weighted : Complex[Fin C], g : Complex) : Complex[Fin C] !{} =
        return weighted / g

# The unit-gain filter: one solve against the covariance, divided by its gain.
export define beam[C : Nat](module F : Scalars, lead : F.Scalar[Fin C], covariance : F.Scalar[Fin C, Fin C]) : F.Scalar[Fin C] !{} =
    let weighted <- F.linear_solve[C](covariance, lead)
    let g <- F.gain[C](lead, weighted)
    F.scale[C](weighted, g)

export define lcmv[Channel : Nat](
    lead : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real[Fin Channel] !{} =
    beam[Channel](RealScalars, lead, covariance)

export define dics[Channel : Nat](
    lead : Complex[Fin Channel], cross_spectrum : Complex[Fin Channel, Fin Channel],
) : Complex[Fin Channel] !{} =
    beam[Channel](ComplexScalars, lead, cross_spectrum)
```

## Example

For $l = (1, 1)$ and $C = \operatorname{diag}(1, 3)$, the weights are $(3/4, 1/4)$, in inverse proportion to the variances of the channels. The variance of the output is $9/16 + 3/16 = 3/4$, less than that of either channel. The first test compares the weights that `lcmv` returns, their sum (the gain $w^{\mathsf T} l$), and the output variance with these values to within $10^{-12}$.

The second test takes the lead field $(1, 0)$ and the covariance $\begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$, for which the weights are $(1, -1/2)$ and the output variance is $3/2$. The third test calls `dics` with the lead field $(1, 2i)$ and the covariance $\begin{pmatrix} 2 & i \\ -i & 2 \end{pmatrix}$. The weights are $(2/7, 5i/14)$ and satisfy $w^{\mathsf H} l = 1$, where a filter that omitted the conjugate would give $(-2/3, -5i/6)$. All comparisons are to within $10^{-12}$.

```qvr
define beam_fixture() : Bool !{} =
    let covariance = [[1.0, 0.0], [0.0, 3.0]]
    let weights <- lcmv[2]([1.0, 1.0], covariance)
    let variance = sum(weights * matmul(covariance, weights))
    return abs(weights[0] - 0.75) < 1e-12 && abs(weights[1] - 0.25) < 1e-12 && abs(sum(weights) - 1.0) < 1e-12 && abs(variance - 0.75) < 1e-12

test "the unit-gain filter minimizes the diagonal noise variance" [numbers=float64] =
    expect beam_fixture()

define correlated_fixture() : Bool !{} =
    let covariance = [[2.0, 1.0], [1.0, 2.0]]
    let weights <- lcmv[2]([1.0, 0.0], covariance)
    let variance = sum(weights * matmul(covariance, weights))
    return abs(weights[0] - 1.0) < 1e-12 && abs(weights[1] + 0.5) < 1e-12 && abs(variance - 1.5) < 1e-12

define spectral_fixture() : Bool !{} =
    let lead = [complex(1.0, 0.0), complex(0.0, 2.0)]
    let cross_spectrum = [[complex(2.0, 0.0), complex(0.0, 1.0)], [complex(0.0, -1.0), complex(2.0, 0.0)]]
    let weights <- dics[2](lead, cross_spectrum)
    let gain = sum(conj(weights) * lead)
    let error = abs(weights[0] - complex(2.0 / 7.0, 0.0)) + abs(weights[1] - complex(0.0, 5.0 / 14.0))
    return error < 1e-12 && abs(gain - complex(1.0, 0.0)) < 1e-12

test "a correlated covariance gives the unit-gain filter a negative weight" [numbers=float64] =
    expect correlated_fixture()

test "the frequency-domain filter conjugates the lead field" [numbers=float64] =
    expect spectral_fixture()
```

## Laws

The filter has unit gain, $l^{\mathsf T}w = 1$, and among the filters with unit gain it has the least output variance, $w^{\mathsf T}Cw = 1/(l^{\mathsf T}C^{-1}l)$. The first property below checks both on 40 drawn cases, for covariances $C = AA^{\mathsf T} + I$ and lead fields of three channels whose first entry is at least one, so that no lead field is zero. It computes the variance bound from an explicit inverse. It also checks that a filter moved off $w$ along a direction that keeps the gain, $w + \delta(v - (l^{\mathsf T}v)\,w)$ with $\delta = 0.1$, has an output variance at least as large.

The second property checks the same three statements for `beam` over `ComplexScalars` on 30 drawn cases. The covariance is the Hermitian matrix $AA^{\mathsf H} + I$ for a drawn complex $A$, the lead field is complex with a first entry whose real part is at least one, and conjugate transposes replace the transposes in the gain, the variance, and the direction of the move. Both properties allow a difference of $10^{-10}$ in the gain and of $10^{-10}$ relative to the bound in the variances.

```qvr
define least_variance(lead : Real[Fin 3], a : Real[Fin 3, Fin 3], v : Real[Fin 3]) : Bool !{} =
    let covariance = matmul(a, transpose(a)) + [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let shifted = [1.0 + lead[0] * lead[0], lead[1], lead[2]]
    let w <- beam[3](RealScalars, shifted, covariance)
    let gain = sum(shifted * w)
    let variance = sum(w * matmul(covariance, w))
    let bound = 1.0 / sum(shifted * matmul(inverse(covariance), shifted))
    let moved = w + 0.1 * (v - sum(shifted * v) * w)
    let moved_variance = sum(moved * matmul(covariance, moved))
    let size = 1.0 + abs(bound)
    return abs(gain - 1.0) <= 1e-10 && abs(variance - bound) <= 1e-10 * size && moved_variance >= variance - 1e-10 * size

property "the unit-gain filter has the least output variance" [numbers=float64, cases=40, seed=67, size=3] forall (lead : Real[Fin 3], a : Real[Fin 3, Fin 3], v : Real[Fin 3]) =
    expect least_variance(lead, a, v)

# The same law over complex scalars, for a Hermitian covariance A A^H + I and a
# move along a direction that keeps the gain l^H w.
define least_variance_complex(lead_re : Real[Fin 3], lead_im : Real[Fin 3], a_re : Real[Fin 3, Fin 3], a_im : Real[Fin 3, Fin 3], v_re : Real[Fin 3], v_im : Real[Fin 3]) : Bool !{} =
    let a = for i : Fin 3, j : Fin 3. complex(a_re[i, j], a_im[i, j])
    let identity = for i : Fin 3, j : Fin 3. complex(select(i == j, 1.0, 0.0), 0.0)
    let covariance = matmul(a, transpose(conj(a))) + identity
    let lead = for i : Fin 3. complex(select(int(i) == 0, 1.0 + lead_re[i] * lead_re[i], lead_re[i]), lead_im[i])
    let v = for i : Fin 3. complex(v_re[i], v_im[i])
    let w <- beam[3](ComplexScalars, lead, covariance)
    let gain = sum(conj(w) * lead)
    let variance = re(sum(conj(w) * matmul(covariance, w)))
    let bound = 1.0 / re(sum(conj(lead) * matmul(inverse(covariance), lead)))
    let moved = w + complex(0.1, 0.0) * (v - sum(conj(lead) * v) * w)
    let moved_variance = re(sum(conj(moved) * matmul(covariance, moved)))
    let size = 1.0 + abs(bound)
    return abs(gain - complex(1.0, 0.0)) <= 1e-10 && abs(variance - bound) <= 1e-10 * size && moved_variance >= variance - 1e-10 * size

property "the complex unit-gain filter has the least output variance" [numbers=float64, cases=30, seed=67, size=3] forall (lead_re : Real[Fin 3], lead_im : Real[Fin 3], a_re : Real[Fin 3, Fin 3], a_im : Real[Fin 3, Fin 3], v_re : Real[Fin 3], v_im : Real[Fin 3]) =
    expect least_variance_complex(lead_re, lead_im, a_re, a_im, v_re, v_im)
```


## References

- Gross, J., Kujala, J., Hämäläinen, M., Timmermann, L., Schnitzler, A., & Salmelin, R. (2001). Dynamic imaging of coherent sources: Studying neural interactions in the human brain. *Proceedings of the National Academy of Sciences*, 98(2), 694–699. [doi:10.1073/pnas.98.2.694](https://doi.org/10.1073/pnas.98.2.694)
- Van Veen, B. D., van Drongelen, W., Yuchtman, M., & Suzuki, A. (1997). Localization of brain electrical activity via linearly constrained minimum variance spatial filtering. *IEEE Transactions on Biomedical Engineering*, 44(9), 867–880. [doi:10.1109/10.623056](https://doi.org/10.1109/10.623056)
