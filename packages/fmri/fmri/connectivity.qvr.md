# Regional covariance and cross-spectra

A structural model $y=By+\epsilon$ with innovation covariance $\Psi$
has covariance $(I-B)^{-1}\Psi(I-B)^{-\mathsf{T}}$ when $I-B$ has full
rank. The entry $B_{ji}$ is the effect of region $i$ on region $j$.
The linear solve raises a singular-system error if the structural
equations have no unique solution.

For trial coefficients, a beta-series correlation compares the
centered vectors of coefficients across trials. Each column holds the
estimates for one region, with the same trial order across columns.
A constant, empty, or nonfinite column has no defined correlation.

```qvr
import neurodynamics.transfer as T
import std.data as D
import std.math as Math

export define sem_covariance[Region : Nat](
    edges : Real[Fin Region, Fin Region], innovations : Real[Fin Region, Fin Region],
) : Real[Fin Region, Fin Region] !{} =
    let identity = diag(for i : Fin Region. 1.0)
    let directed = solve(identity - edges, identity)
    return matmul(matmul(directed, innovations), transpose(directed))

export define beta_series[Trial : Nat, Region : Nat](
    estimates : Real[Fin Trial, Fin Region],
) : D.Option[Real[Fin Region, Fin Region]] !{} =
    let trials = for t : Fin Trial. t
    let regions = for r : Fin Region. r
    if length(trials) < 2 || length(regions) == 0 then
        return D.None
    else
        let centers = mean(estimates, axis=0)
        let shifted = for t : Fin Trial, r : Fin Region. estimates[t, r] - centers[r]
        let gram = matmul(transpose(shifted), shifted)
        let squared = diagonal(gram)
        let infinity <- Math.inf()
        let invalid = sum over r : Fin Region. select(squared[r] > 0.0 && squared[r] < infinity, 0.0, 1.0)
        if invalid == 0.0 then
            let length = sqrt(squared)
            return D.Some(for i : Fin Region, j : Fin Region. gram[i, j] / (length[i] * length[j]))
        else
            return D.None
```

## Cross-spectra after a regional vascular response

For linearized neural dynamics with transfer $H(\omega)$, let
$g_i(\omega)$ be the complex gain of the vascular and acquisition
response for region $i$. The recorded transfer is
$\operatorname{diag}(g_1,\ldots,g_m)H$. The spectrum uses independent
measurement noise $S_\epsilon$ at the recorded output, so it is

$$
\operatorname{diag}(g)\,H S_u H^\ast\operatorname{diag}(g)^\ast
  + S_\epsilon.
$$

The gains can come from different response models for different
regions. The input spectra and gains must use the stated angular
frequency and a common choice of time and amplitude units.

```qvr
export define regional_spectrum[State : Nat, Drive : Nat, Region : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Region, Fin State], omega : Real,
    vascular_gain : Complex[Fin Region],
    drive : Complex[Fin Drive, Fin Drive], noise : Complex[Fin Region, Fin Region],
) : Complex[Fin Region, Fin Region] !{} =
    let neural <- T.continuous[State, Drive, Region](a, b, c, omega)
    let measured = for i : Fin Region, j : Fin Drive. vascular_gain[i] * neural[i, j]
    T.output_spectrum[Region, Drive](measured, drive, noise)
```

## Tests

A link of strength one half from region 1 to region 2 with independent
unit innovations yields variances 1 and 1.25 and covariance one half.
Trial coefficients in opposing order have correlation minus one. In
the spectral case, a neural transfer of squared magnitude one half
and a vascular gain of two give signal power two. Measurement noise
raises that power to 2.25.

```qvr
define connectivity_example() : Bool !{} =
    let covariance <- sem_covariance[2]([[0.0, 0.0], [0.5, 0.0]], [[1.0, 0.0], [0.0, 1.0]])
    let trials <- beta_series[3, 2]([[1.0, 3.0], [2.0, 2.0], [3.0, 1.0]])
    let constant <- beta_series[3, 2]([[2.0, 3.0], [2.0, 2.0], [2.0, 1.0]])
    case (trials, constant)
        (D.Some(r), D.None) =>
            return abs(covariance[0, 0] - 1.0) < 1e-12 && abs(covariance[0, 1] - 0.5) < 1e-12 && abs(covariance[1, 1] - 1.25) < 1e-12 && abs(r[0, 1] + 1.0) < 1e-12
        _ =>
            return false

define spectral_example() : Bool !{} =
    let gain = complex([2.0], [0.0])
    let drive = complex([[1.0]], [[0.0]])
    let noise = complex([[0.25]], [[0.0]])
    let spectrum <- regional_spectrum[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0, gain, drive, noise)
    return abs(spectrum[0, 0] - complex(2.25, 0.0)) < 1e-12

test "a structural link and paired trial estimates give their regional covariance and correlation" [numbers=float64] =
    expect connectivity_example()

test "regional vascular gain changes signal power before independent measurement noise" [numbers=float64] =
    expect spectral_example()
```
