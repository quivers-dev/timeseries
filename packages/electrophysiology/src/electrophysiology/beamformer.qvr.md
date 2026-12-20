---
title: "Unit-gain beamformers"
description: "LCMV weights from a channel covariance and DICS weights from a cross-spectral matrix, for estimating activity at one source location."
---

A beamformer estimates the activity at one location by a weighted sum of the channels, with weights that pass activity from that location and suppress everything else. Unlike the estimates in [`inverse`](inverse.qvr.md), it needs no model of the other sources, since their effect is measured by the covariance of the recording.

## Minimum-variance weights

Let $l$ be the lead field of the location, for a fixed orientation, and $C$ the covariance of the channels. The linearly constrained minimum variance (LCMV) beamformer of [Van Veen et al. (1997)](https://doi.org/10.1109/10.623056) has the weights

$$w = \operatorname*{arg\,min}_{w^{\mathsf T} l = 1} w^{\mathsf T} C w = \frac{C^{-1} l}{l^{\mathsf T} C^{-1} l}.$$

The constraint gives activity at the location unit gain, so any reduction in the variance of the output comes from other sources and noise. The variance that remains, $w^{\mathsf T} C w = 1/(l^{\mathsf T} C^{-1} l)$, is the estimate of power at the location. The estimate is unreliable when sources at two locations are strongly correlated, since the weights can then use one to cancel the other.

`dics` applies the same construction in the frequency domain, as in the dynamic imaging of coherent sources of [Gross et al. (2001)](https://doi.org/10.1073/pnas.98.2.694). There $C$ is the Hermitian cross-spectral matrix of the channels at a frequency, and conjugate transposes replace the transposes.

```qvr
export define lcmv[Channel : Nat](
    lead : Real[Fin Channel], covariance : Real[Fin Channel, Fin Channel],
) : Real[Fin Channel] !{} =
    let weighted = solve(covariance, lead)
    return weighted / sum(lead * weighted)

export define dics[Channel : Nat](
    lead : Complex[Fin Channel], cross_spectrum : Complex[Fin Channel, Fin Channel],
) : Complex[Fin Channel] !{} =
    let weighted = solve(cross_spectrum, lead)
    return weighted / sum(conj(lead) * weighted)
```

## Example

For $l = (1, 1)$ and $C = \operatorname{diag}(1, 3)$, the weights are $(3/4, 1/4)$, in inverse proportion to the variances of the channels. The variance of the output is $3/4$, less than that of either channel.

```qvr
define beam_fixture() : Bool !{} =
    let covariance = [[1.0, 0.0], [0.0, 3.0]]
    let weights <- lcmv[2]([1.0, 1.0], covariance)
    let variance = sum(weights * matmul(covariance, weights))
    return abs(weights[0] - 0.75) < 1e-12 && abs(weights[1] - 0.25) < 1e-12 && abs(sum(weights) - 1.0) < 1e-12 && abs(variance - 0.75) < 1e-12

test "the unit-gain filter minimizes the diagonal noise variance" [numbers=float64] =
    expect beam_fixture()
```

## References

- Gross, J., Kujala, J., Hämäläinen, M., Timmermann, L., Schnitzler, A., & Salmelin, R. (2001). Dynamic imaging of coherent sources: Studying neural interactions in the human brain. *Proceedings of the National Academy of Sciences*, 98(2), 694–699. [doi:10.1073/pnas.98.2.694](https://doi.org/10.1073/pnas.98.2.694)
- Van Veen, B. D., van Drongelen, W., Yuchtman, M., & Suzuki, A. (1997). Localization of brain electrical activity via linearly constrained minimum variance spatial filtering. *IEEE Transactions on Biomedical Engineering*, 44(9), 867–880. [doi:10.1109/10.623056](https://doi.org/10.1109/10.623056)
