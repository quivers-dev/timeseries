# Unit-gain beamformers

For a fixed lead-field direction $l$ and channel covariance $C$, a
linearly constrained minimum variance beamformer chooses $w$ to minimize
$w^\top Cw$ subject to $w^\top l=1$. The solution is
$w=C^{-1}l/(l^\top C^{-1}l)$. Its variance is the reciprocal of the
normalizer. In the frequency domain, a Hermitian cross-spectral matrix
and conjugate inner products give the same constrained solution.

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

For $l=(1,1)$ and $C=\operatorname{diag}(1,3)$, unit gain weights the
first channel by $3/4$ and the second by $1/4$, giving output variance
$3/4$.

```qvr
define beam_fixture() : Bool !{} =
    let covariance = [[1.0, 0.0], [0.0, 3.0]]
    let weights <- lcmv[2]([1.0, 1.0], covariance)
    let variance = sum(weights * matmul(covariance, weights))
    return abs(weights[0] - 0.75) < 1e-12 && abs(weights[1] - 0.25) < 1e-12 && abs(sum(weights) - 1.0) < 1e-12 && abs(variance - 0.75) < 1e-12

test "the unit-gain filter minimizes the diagonal noise variance" [numbers=float64] =
    expect beam_fixture()
```
