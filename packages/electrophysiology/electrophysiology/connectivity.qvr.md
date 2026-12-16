# Phase consistency

Let $u_j=\exp(i\theta_j)$ be the phase-difference unit vectors across
epochs. The phase locking value is $|\mathbb E_j[u_j]|$. Pairwise phase
consistency averages the real inner product of each pair of distinct
vectors. The identity
$\sum_{j\ne k}u_j\overline{u_k}=|\sum_j u_j|^2-\sum_j|u_j|^2$
computes the latter without storing the pairwise matrix. The phase lag
index uses the signs of the imaginary cross-spectrum components. The
weighted phase lag index uses their magnitudes as weights.

```qvr
export define plv[Epoch : Nat](phase : Real[Fin Epoch]) : Real !{} =
    let average_cos = mean(cos(phase))
    let average_sin = mean(sin(phase))
    return sqrt(average_cos * average_cos + average_sin * average_sin)

export define ppc[Epoch : Nat](phase : Real[Fin Epoch]) : Real !{} =
    let cosine = sum(cos(phase))
    let sine = sum(sin(phase))
    let count = sum(0.0 * phase + 1.0)
    return (cosine * cosine + sine * sine - count) / (count * (count - 1.0))

export define pli[Epoch : Nat](imaginary : Real[Fin Epoch]) : Real !{} =
    return abs(mean(sign(imaginary)))

export define wpli[Epoch : Nat](imaginary : Real[Fin Epoch]) : Real !{} =
    return abs(sum(imaginary)) / sum(abs(imaginary))
```

Two phase differences, zero and $\pi/2$, have phase locking value
$\sqrt{2}/2$ and mean off-diagonal phase consistency zero. Imaginary
parts $(1,-1,2)$ give phase lag index $1/3$ and weighted phase lag
index $1/2$.

```qvr
define phase_fixture() : Bool !{} =
    let locked <- plv[2]([0.0, 1.5707963267948966])
    let consistent <- ppc[2]([0.0, 1.5707963267948966])
    let lag <- pli[3]([1.0, -1.0, 2.0])
    let weighted <- wpli[3]([1.0, -1.0, 2.0])
    return abs(locked - 0.7071067811865476) < 1e-12 && abs(consistent) < 1e-12 && abs(lag - 1.0 / 3.0) < 1e-12 && weighted == 0.5

test "phase and weighted lag measures have the closed-form values" [numbers=float64] =
    expect phase_fixture()
```
