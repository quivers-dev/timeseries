---
title: "Regional covariance and cross-spectra"
description: "Covariance implied by a structural equation model, beta-series correlations across trials, and recorded cross-spectra that include regional vascular gains."
---

A model of the relations between regions predicts a covariance between them. Models differ in what they take a relation to be: an effect of one region on another, a correlation between their responses, or a coupling between their dynamics. This module gives the covariance or spectrum that each of the three predicts or measures, in that order.

## Structural equations

In a structural equation model, activity in each region is a linear function of activity in the others, $y = By + \epsilon$, where $B_{ji}$ is the effect of region $i$ on region $j$ and $\epsilon$ has covariance $\Psi$. Solving for $y$ gives the covariance

$$\operatorname{Cov}(y) = (I - B)^{-1}\, \Psi\, (I - B)^{-\mathsf T}.$$

Different choices of $B$ can give the same covariance, so the direction of an effect is identified only by the restrictions placed on $B$ and $\Psi$. The model requires $I - B$ to be invertible. `sem_covariance` takes $B$ and $\Psi$ and returns the covariance directly, without a `Result`, so a singular $I - B$ is an error in the linear solve. It does not check that $\Psi$ is a covariance.

## Beta-series correlation

If a [separate response](design.qvr.md#orthogonalization-single-trials-and-interactions) is estimated for each trial, the estimates for two regions can be correlated across the trials of a condition ([Rissman et al., 2004](https://doi.org/10.1016/j.neuroimage.2004.06.035)). `beta_series` takes a row for each trial and a column for each region and returns the matrix of Pearson correlations between columns. It returns `None` if there are fewer than two trials, if there are no regions, or if a column is constant or not finite.

```qvr
import convolution.transfer as T
import std.data as D
import std.math as Math
import std.weights as weights

export define sem_covariance[Region : Nat](
    edges : Real[Fin Region, Fin Region], innovations : Real[Fin Region, Fin Region],
) : Real[Fin Region, Fin Region] !{} =
    let identity = diag(for i : Fin Region. 1.0)
    let directed = solve(identity - edges, identity)
    return matmul(matmul(directed, innovations), transpose(directed))

export define beta_series[Trial : Nat, Region : Nat](
    estimates : Real[Fin Trial, Fin Region],
) : D.Option[Real[Fin Region, Fin Region]] !{} =
    let trials = for t : Fin Trial. int(t)
    let regions = for r : Fin Region. int(r)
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

## Cross-spectra of recorded signals

A dynamical model predicts how regions covary at each frequency, but the vascular response alters both the amplitude and the phase of each region's signal before it is recorded. Let linearized neural dynamics have the transfer function $H(\omega)$ from inputs to regions, as in [`convolution.transfer`](../../../convolution/src/convolution/transfer.qvr.md), let the inputs have spectrum $S_u$, and let $g_i(\omega)$ be the complex gain of the vascular response of region $i$. With measurement noise of spectrum $S_\epsilon$, the recorded spectrum is

$$
\operatorname{diag}(g)\, H\, S_u\, H^{*} \operatorname{diag}(g)^{*} + S_\epsilon.
$$

The phase of entry $(i, j)$ includes the difference between the phases of $g_i$ and $g_j$. If two regions differ in their vascular responses, then one can appear to precede the other without any difference in the timing of their neural activity.

`regional_spectrum` takes the state matrix, input matrix, and output matrix of the dynamics, the gains, and the two spectra, and it evaluates the transfer function at one angular frequency $\omega$, in units consistent with the rates in the dynamics. The caller supplies the gains and the two spectra already evaluated at $\omega$. The function returns `Unstable` from `convolution.transfer` when the neural dynamics are not stable.

```qvr
export define regional_spectrum[State : Nat, Drive : Nat, Region : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Region, Fin State], omega : Real,
    vascular_gain : Complex[Fin Region],
    drive : Complex[Fin Drive, Fin Drive], noise : Complex[Fin Region, Fin Region],
) : D.Result[T.Problem, Complex[Fin Region, Fin Region]] !{} =
    let transfer <- T.continuous[State, Drive, Region](a, b, c, omega)
    case transfer
        D.Ok(neural) =>
            let measured = for i : Fin Region, j : Fin Drive. vascular_gain[i] * neural[i, j]
            let spectrum <- T.output_spectrum[Region, Drive](measured, drive, noise)
            return D.Ok(spectrum)
        D.Err(problem) =>
            return D.Err(problem)
```

## Examples

An effect of $1/2$ from the first region to the second, with independent unit-variance innovations, gives variances $1$ and $1 + 1/4$ and covariance $1/2$. Trial estimates in opposite orders have correlation $-1$, the columns $(1, 2, 3)$ and $(0, 0, 3)$, of unequal norms, have correlation $\sqrt{3}/2$, and a constant column has no correlation, and so the result is `None`. The first test checks these values.

In the spectral example, $\dot{x} = -x + u$ has $|H(1)|^2 = 1/2$, and so a gain of 2 gives power $4 \times 1/2 = 2$, which the noise raises to $2.25$. The gain in the second test is real and there is one region, and so the test checks the amplitude of the gain alone. It also requires the unstable dynamics $\dot x = x + u$ to be refused with `Unstable`.

The third test gives two regions the same input through $\dot{x} = -x + u$ at $\omega = 1$, with gains of $2$ and $i$. The spectrum then has the diagonal $(2, 1/2)$ and the entry $-i$ between the regions, a phase of $-\pi/2$, and it is Hermitian. All three tests compare to within $10^{-12}$.

```qvr
define connectivity_example() : Bool !{} =
    let covariance <- sem_covariance[2]([[0.0, 0.0], [0.5, 0.0]], [[1.0, 0.0], [0.0, 1.0]])
    let trials <- beta_series[3, 2]([[1.0, 3.0], [2.0, 2.0], [3.0, 1.0]])
    let constant <- beta_series[3, 2]([[2.0, 3.0], [2.0, 2.0], [2.0, 1.0]])
    let unequal <- beta_series[3, 2]([[1.0, 0.0], [2.0, 0.0], [3.0, 3.0]])
    case (trials, constant, unequal)
        (D.Some(r), D.None, D.Some(u)) =>
            let half_root = 0.5 * sqrt(3.0)
            return abs(covariance[0, 0] - 1.0) < 1e-12 && abs(covariance[0, 1] - 0.5) < 1e-12 && abs(covariance[1, 1] - 1.25) < 1e-12 && abs(r[0, 1] + 1.0) < 1e-12 && abs(u[0, 1] - half_root) < 1e-12 && abs(u[1, 0] - half_root) < 1e-12
        _ =>
            return false

define spectral_example() : Bool !{} =
    let gain = complex([2.0], [0.0])
    let drive = complex([[1.0]], [[0.0]])
    let noise = complex([[0.25]], [[0.0]])
    let result <- regional_spectrum[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0, gain, drive, noise)
    let unstable <- regional_spectrum[1, 1, 1]([[1.0]], [[1.0]], [[1.0]], 1.0, gain, drive, noise)
    case (result, unstable)
        (D.Ok(spectrum), D.Err(T.Unstable)) =>
            return abs(spectrum[0, 0] - complex(2.25, 0.0)) < 1e-12
        _ =>
            return false

test "a structural link and paired trial estimates give their regional covariance and correlation" [numbers=float64] =
    expect connectivity_example()

test "regional vascular gain changes signal power before independent measurement noise" [numbers=float64] =
    expect spectral_example()

define phase_example() : Bool !{} =
    let gain = complex([2.0, 0.0], [0.0, 1.0])
    let drive = complex([[1.0]], [[0.0]])
    let noise = complex([[0.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 0.0]])
    let result <- regional_spectrum[1, 1, 2]([[-1.0]], [[1.0]], [[1.0], [1.0]], 1.0, gain, drive, noise)
    case result
        D.Ok(spectrum) =>
            let diagonal_ok = abs(spectrum[0, 0] - complex(2.0, 0.0)) < 1e-12 && abs(spectrum[1, 1] - complex(0.5, 0.0)) < 1e-12
            let lagged = abs(spectrum[0, 1] - complex(0.0, -1.0)) < 1e-12
            let hermitian = abs(spectrum[1, 0] - conj(spectrum[0, 1])) < 1e-12
            return diagonal_ok && lagged && hermitian
        D.Err(_) =>
            return false

test "a quarter-cycle difference in vascular gain appears as a phase of minus pi over two between two regions with identical neural input" [numbers=float64] =
    expect phase_example()
```

## Structural equations as a program

The program `structural_law` observes the regional activity $y$ of one scan under $\mathcal{N}\big(0, (I - B)^{-1}\Psi(I - B)^{-\mathsf T}\big)$, the law that `sem_covariance` describes, and `sem_log_density` returns its log weight. Neither checks its arguments, and so the preconditions of `sem_covariance` apply to both.

Because $y = (I - B)^{-1}\epsilon$, the density of $y$ is also the density of the innovations $\epsilon = (I - B)y$ under $\mathcal{N}(0, \Psi)$ times $|\det(I - B)|$. The property below checks, on 30 cases of three regions, that `sem_log_density` equals this structural density for generated $y$, $B$ and $\Psi$, with $B = 0.2\tanh(\cdot)$ of a generated matrix, so that $I - B$ is invertible, and $\Psi = AA^{\mathsf T} + I$. It also compares `sem_log_density` with the Gaussian log density written out from the determinant and a linear solve of the covariance. Both comparisons are to within $10^{-9}$ relative to the size of the density.

```qvr
object Scan : FinSet 1

program structural_law[Region : Nat](signal : Real[Fin Region], edges : Real[Fin Region, Fin Region], innovations : Real[Fin Region, Fin Region]) : Scan -> Real 1
    let covariance <- sem_covariance(edges, innovations)
    let origin = 0.0 * signal
    observe signal <- MultivariateNormal(loc=origin, covariance_matrix=covariance)
    return signal

export structural_law

define structural_run[Region : Nat](signal : Real[Fin Region], edges : Real[Fin Region, Fin Region], innovations : Real[Fin Region, Fin Region]) : Real[Fin Region] * LogWeight !{} =
    handle score with weights.weigh in
        structural_law[Region](signal, edges, innovations)

# The log density of one scan of regional activity under the structural
# equation model: the weight of `structural_law`.
export define sem_log_density[Region : Nat](signal : Real[Fin Region], edges : Real[Fin Region, Fin Region], innovations : Real[Fin Region, Fin Region]) : Real !{} =
    let run <- structural_run[Region](signal, edges, innovations)
    return weight_value(run[1])

define structural_density(signal : Real[Fin 3], raw : Real[Fin 3, Fin 3], a : Real[Fin 3, Fin 3]) : Bool !{} =
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    let edges = 0.2 * tanh(raw)
    let innovations = matmul(a, transpose(a)) + identity
    let covariance <- sem_covariance[3](edges, innovations)
    let reduced <- sem_log_density[3](signal, edges, innovations)
    let shocks = matmul(identity - edges, signal)
    let structural = weight_value(log_prob(MultivariateNormal(loc=[0.0, 0.0, 0.0], covariance_matrix=innovations), shocks)) + log(abs(det(identity - edges)))
    let solved = 0.0 - 1.5 * log(2.0 * 3.141592653589793) - 0.5 * (log(det(covariance)) + sum(signal * solve(covariance, signal)))
    return abs(reduced - structural) <= 1e-9 * (1.0 + abs(structural)) && abs(reduced - solved) <= 1e-9 * (1.0 + abs(solved))

property "the structural program has the density of its innovations" [numbers=float64, cases=30, seed=59, size=3] forall (signal : Real[Fin 3], raw : Real[Fin 3, Fin 3], a : Real[Fin 3, Fin 3]) =
    expect structural_density(signal, raw, a)
```

## References

- Rissman, J., Gazzaley, A., & D'Esposito, M. (2004). Measuring functional connectivity during distinct stages of a cognitive task. *NeuroImage*, 23(2), 752–763. [doi:10.1016/j.neuroimage.2004.06.035](https://doi.org/10.1016/j.neuroimage.2004.06.035)
