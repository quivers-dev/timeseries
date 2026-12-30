---
title: "Linear transfer and output spectra"
description: "Frequency responses of continuous and discrete linear state-space models, and the output cross-spectra they predict under random input and noise."
---

A linear model predicts a spectrum for its outputs. A linear system responds to an oscillating input with an oscillation at the same frequency, whose amplitude and phase depend on the frequency. The transfer function describes this dependence, and it gives the predicted spectrum without a simulation of the model.

## The transfer function

Let the state follow $\dot x = Ax + Bu$ and let $y = Cx$ be the output. For the input $u(t) = \hat{u}\, e^{i\omega t}$, substituting a state of the same form gives $y(t) = H(\omega)\, \hat u\, e^{i\omega t}$ with

$$H(\omega)=C(i\omega I-A)^{-1}B,$$

where $\omega$ is in radians per unit of time. For a system in discrete time, $x_{t+1} = Ax_t + Bu_t$, the same substitution gives

$$H(\omega)=C(e^{i\omega}I-A)^{-1}B,$$

with $\omega$ in radians per step. These describe the response once the effect of the initial state has died out, which requires $A$ to be stable: its eigenvalues must have negative real parts in continuous time and moduli below one in discrete time. The functions return `Unstable` for an $A$ that is not. A point $i\omega$ or $e^{i\omega}$ at which the matrix to be inverted is singular is an eigenvalue of $A$ on the imaginary axis or on the unit circle, and so such an $A$ is not stable and the call returns `Unstable` before any solve.

The test of stability computes no eigenvalue of $A$. By Lyapunov's theorem, $A$ is stable in continuous time exactly when the equation $A^{\mathsf T} P + P A = -I$ has a positive definite solution $P$, and in discrete time exactly when $A^{\mathsf T} P A - P = -I$ has one (the [Lyapunov equation](https://en.wikipedia.org/wiki/Lyapunov_equation) and its discrete form, the Stein equation; [Dahleh, Dahleh and Verghese, 2011, §14.2](https://ocw.mit.edu/courses/6-241j-dynamic-systems-and-control-spring-2011/69f0c2bb46799fce14117b510d57cbf0_MIT6_241JS11_chap14.pdf)).

Both equations are linear in the $n^2$ entries of $P$. When their matrix is singular, two eigenvalues of $A$ satisfy $\lambda_i + \lambda_j = 0$ or $\lambda_i \lambda_j = 1$, and $A$ is not stable. The module thus reports an $A$ as not stable when the determinant of that matrix is zero or not finite. Otherwise it solves for $P$ and requires the eigenvalues of its symmetric part to be positive.

## Spectra

If the input is random with cross-spectrum $S_u(\omega)$ and the measurement adds independent noise with cross-spectrum $S_e(\omega)$, then the output has cross-spectrum

$$S_y(\omega) = H(\omega)\, S_u(\omega)\, H(\omega)^{*} + S_e(\omega),$$

where $H^{*}$ is the conjugate transpose. The off-diagonal entries predict the coherence and phase difference between pairs of outputs. The two input spectra must use the same units and normalization, which `output_spectrum` cannot check.

The two transfer functions differ only in the point at which the resolvent $(zI - A)^{-1}$ is taken, $z = i\omega$ or $z = e^{i\omega}$, and in their test of stability. `TimeDomain` is the signature of that choice, with the members `point` and `stable` and the instances `Continuous` and `Discrete`. `transfer` takes the domain as a module argument, and `continuous` and `discrete` are `transfer` at the two instances.

The following block defines the type `Problem`, whose one constructor is `Unstable`, the signature with its two instances, and `transfer` with the three functions that a client calls. `continuous` and `discrete` return `Unstable` or the matrix $H(\omega)$ with one row for each output and one column for each input, and `output_spectrum` evaluates $S_y$ at one frequency from $H$, $S_u$ and $S_e$ at that frequency. The type checker establishes that the three matrices have compatible shapes.

```qvr
import std.data as D

export family Problem : Type deriving (Eq)
    constructor Unstable : Problem

# Whether the Lyapunov or Stein operator has a positive definite solution of
# operator vec(P) = -vec(I). Position p of the vectorized n by n matrix P is
# its entry at row floor(p / n) and column p % n.
define positive_solution[State : Nat](operator : Real[Fin nat_mul(State, State), Fin nat_mul(State, State)], n : Int) : Bool !{} =
    let determinant = det(operator)
    if determinant == 0.0 || determinant - determinant != 0.0 then
        return false
    else
        let target = for p : Fin nat_mul(State, State). select(int(floor(real(int(p)) / real(n))) == int(p) % n, -1.0, 0.0)
        let solution = solve(operator, target)
        let matrix = for i : Fin State, j : Fin State. solution[int(i) * n + int(j)]
        return min(eigvalsh(0.5 * (matrix + transpose(matrix)))) > 0.0

define resolvent[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], z : Complex,
) : Complex[Fin Output, Fin Drive] !{} =
    let identity = diag(for i : Fin State. 1.0)
    let system = z * complex(identity, 0.0 * identity) - complex(a, 0.0 * a)
    let response = solve(system, complex(b, 0.0 * b))
    return matmul(complex(c, 0.0 * c), response)

export signature TimeDomain
    define point(omega : Real) : Complex !{}
    define stable[State : Nat](a : Real[Fin State, Fin State]) : Bool !{}

export module Continuous : TimeDomain
    export define point(omega : Real) : Complex !{} =
        return complex(0.0, omega)

    export define stable[State : Nat](a : Real[Fin State, Fin State]) : Bool !{} =
        let n = length(a)
        let operator = for p : Fin nat_mul(State, State), q : Fin nat_mul(State, State). select(int(floor(real(int(q)) / real(n))) == int(floor(real(int(p)) / real(n))), a[int(q) % n, int(p) % n], 0.0) + select(int(q) % n == int(p) % n, a[int(floor(real(int(q)) / real(n))), int(floor(real(int(p)) / real(n)))], 0.0)
        positive_solution[State](operator, n)

export module Discrete : TimeDomain
    export define point(omega : Real) : Complex !{} =
        return complex(cos(omega), sin(omega))

    export define stable[State : Nat](a : Real[Fin State, Fin State]) : Bool !{} =
        let n = length(a)
        let operator = for p : Fin nat_mul(State, State), q : Fin nat_mul(State, State). a[int(floor(real(int(q)) / real(n))), int(floor(real(int(p)) / real(n)))] * a[int(q) % n, int(p) % n] - select(int(p) == int(q), 1.0, 0.0)
        positive_solution[State](operator, n)

export define transfer[State : Nat, Drive : Nat, Output : Nat](
    module T : TimeDomain, a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : D.Result[Problem, Complex[Fin Output, Fin Drive]] !{} =
    let stable <- T.stable[State](a)
    if stable then
        let z <- T.point(omega)
        let response <- resolvent[State, Drive, Output](a, b, c, z)
        return D.Ok(response)
    else
        return D.Err(Unstable)

export define continuous[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : D.Result[Problem, Complex[Fin Output, Fin Drive]] !{} =
    transfer[State, Drive, Output](Continuous, a, b, c, omega)

export define discrete[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : D.Result[Problem, Complex[Fin Output, Fin Drive]] !{} =
    transfer[State, Drive, Output](Discrete, a, b, c, omega)

export define output_spectrum[Output : Nat, Drive : Nat](
    transfer : Complex[Fin Output, Fin Drive],
    drive : Complex[Fin Drive, Fin Drive], noise : Complex[Fin Output, Fin Output],
) : Complex[Fin Output, Fin Output] !{} =
    return matmul(matmul(transfer, drive), adjoint(transfer)) + noise
```

## Examples

With $A = -1$ and $B = C = 1$ in continuous time, $H(\omega) = 1/(1 + i\omega)$, so $H(0) = 1$ and $|H(1)|^2 = 1/2$. Adding noise of power $1/4$ to an input of unit power gives an output of $3/4$ at $\omega = 1$. With $A = 1/2$ in discrete time, $H(0) = 2$ and $H(\pi) = -2/3$.

The first test requires these four values to within $10^{-12}$. Each of them is real, and the system has one input and one output.

The second test checks the phase of $H$ and the off-diagonal entries of $S_y$, again to within $10^{-12}$. The continuous system with $A = -1$ has $H(1) = (1 - i)/2$, and the discrete system with $A = 1/2$ has $H(\pi/2) = -0.4 - 0.8i$. A chain of two states with $A = \begin{pmatrix} -1 & 0 \\ 1 & -1 \end{pmatrix}$, $B = (1, 0)$ and $C = I$ has $H(1) = ((1 - i)/2,\ -i/2)$, and for $S_u = 1$ and $S_e = 0$ its output spectrum is $\begin{pmatrix} 1/2 & (1 + i)/4 \\ (1 - i)/4 & 1/4 \end{pmatrix}$, which is Hermitian.

The third test requires `Unstable` in seven cases. In continuous time these are $A = 0$ at $\omega = 0$, where the resolvent has a pole, $A = 1/2$ at $\omega = 1$ and at $\omega = 0$, and a rotation with eigenvalues $\pm i$ at $\omega = 1$. In discrete time they are $A = 1$ at $\omega = 0$, $A = -1$ at $\omega = \pi$, and the diagonal matrix with entries $3/2$ and $1/5$. The test also requires a result from two stable systems: $A = 1/2$ in discrete time, which continuous time refuses, and a damped rotation with eigenvalues $-0.1 \pm 2i$ in continuous time.

```qvr
define spectra_example() : Bool !{} =
    let zero_result <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 0.0)
    let nonzero_result <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0)
    let dc_result <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 0.0)
    let nyquist_result <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 3.141592653589793)
    case (zero_result, nonzero_result, dc_result, nyquist_result)
        (D.Ok(zero), D.Ok(nonzero), D.Ok(dc), D.Ok(nyquist)) =>
            let drive : Complex[Fin 1, Fin 1] = complex([[1.0]], [[0.0]])
            let noise : Complex[Fin 1, Fin 1] = complex([[0.25]], [[0.0]])
            let predicted <- output_spectrum[1, 1](nonzero, drive, noise)
            return abs(zero[0, 0] - complex(1.0, 0.0)) < 1e-12 && abs(predicted[0, 0] - complex(0.75, 0.0)) < 1e-12 && abs(dc[0, 0] - complex(2.0, 0.0)) < 1e-12 && abs(nyquist[0, 0] - complex(-2.0 / 3.0, 0.0)) < 1e-12
        _ =>
            return false

test "continuous and discrete resolvents give the forced response and output spectrum" [numbers=float64] =
    expect spectra_example()

define phase_example() : Bool !{} =
    let lowpass_result <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0)
    let quarter_result <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 1.5707963267948966)
    let chain_result <- continuous[2, 1, 2]([[-1.0, 0.0], [1.0, -1.0]], [[1.0], [0.0]], [[1.0, 0.0], [0.0, 1.0]], 1.0)
    case (lowpass_result, quarter_result, chain_result)
        (D.Ok(lowpass), D.Ok(quarter), D.Ok(chain)) =>
            let drive : Complex[Fin 1, Fin 1] = complex([[1.0]], [[0.0]])
            let noise : Complex[Fin 2, Fin 2] = complex([[0.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 0.0]])
            let predicted <- output_spectrum[2, 1](chain, drive, noise)
            let first = abs(lowpass[0, 0] - complex(0.5, -0.5)) < 1e-12 && abs(quarter[0, 0] - complex(-0.4, -0.8)) < 1e-12
            let second = abs(chain[0, 0] - complex(0.5, -0.5)) < 1e-12 && abs(chain[1, 0] - complex(0.0, -0.5)) < 1e-12
            let third = abs(predicted[0, 0] - complex(0.5, 0.0)) < 1e-12 && abs(predicted[1, 1] - complex(0.25, 0.0)) < 1e-12
            let fourth = abs(predicted[0, 1] - complex(0.25, 0.25)) < 1e-12 && abs(predicted[1, 0] - complex(0.25, -0.25)) < 1e-12
            return first && second && third && fourth
        _ =>
            return false

test "the transfer functions carry the phase of the response and the output cross-spectrum is Hermitian" [numbers=float64] =
    expect phase_example()

define unstable_refused() : Bool !{} =
    let pole <- continuous[1, 1, 1]([[0.0]], [[1.0]], [[1.0]], 0.0)
    let growing <- continuous[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 1.0)
    let rotating <- continuous[2, 1, 1]([[0.0, -1.0], [1.0, 0.0]], [[1.0], [0.0]], [[1.0, 0.0]], 1.0)
    let unit_root <- discrete[1, 1, 1]([[1.0]], [[1.0]], [[1.0]], 0.0)
    let alternating <- discrete[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 3.141592653589793)
    let exploding <- discrete[2, 1, 1]([[1.5, 0.0], [0.0, 0.2]], [[1.0], [1.0]], [[1.0, 1.0]], 0.5)
    let discrete_only <- continuous[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 0.0)
    let stable_discrete <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 0.0)
    let coupled <- continuous[2, 1, 1]([[-0.1, 2.0], [-2.0, -0.1]], [[1.0], [0.0]], [[1.0, 0.0]], 2.0)
    case (pole, growing, rotating, unit_root, alternating, exploding, discrete_only, stable_discrete, coupled)
        (D.Err(Unstable), D.Err(Unstable), D.Err(Unstable), D.Err(Unstable), D.Err(Unstable), D.Err(Unstable), D.Err(Unstable), D.Ok(_), D.Ok(_)) =>
            return true
        _ =>
            return false

test "a system whose resolvent has a pole at the point, or that is not stable, is refused" [numbers=float64] =
    expect unstable_refused()
```

## Laws

For a system with real matrices, both points satisfy $z(-\omega) = \overline{z(\omega)}$, and so the transfer function at $-\omega$ is the complex conjugate of the transfer function at $\omega$. The property below checks this symmetry for both domains through `transfer`, for a drawn stable system with two states, one input, and two outputs. The discrete system has a matrix whose entries are at most $0.3$ in size, and the continuous one has that matrix minus the identity.

The symmetry holds for any choice of the point that is conjugated with $\omega$, and so the property also checks a law that depends on the discrete point itself. The discrete transfer function at $e^{i\omega}$ is the sum $\sum_{k \geq 1} C A^{k-1} B\, e^{-i\omega k}$ over the impulse response of the system, which the property truncates after 80 terms. Both comparisons are to within $10^{-10}$ relative to the size of the transfer function, in 30 drawn cases at the frequencies $1/4$, $1$, and $5/2$.

```qvr
define conjugate_symmetric(module T : TimeDomain, a : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real) : Bool !{} =
    let ahead_result <- transfer[2, 1, 2](T, a, b, c, omega)
    let behind_result <- transfer[2, 1, 2](T, a, b, c, 0.0 - omega)
    case (ahead_result, behind_result)
        (D.Ok(ahead), D.Ok(behind)) =>
            let size = 1.0 + sum(sum(abs(ahead)))
            return sum(sum(abs(behind - conj(ahead)))) <= 1e-10 * size
        _ =>
            return false

define symmetric_in_both(raw : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real) : Bool !{} =
    let shrunk = 0.3 * tanh(raw)
    let damped = shrunk - [[1.0, 0.0], [0.0, 1.0]]
    let continuous_ok <- conjugate_symmetric(Continuous, damped, b, c, omega)
    let discrete_ok <- conjugate_symmetric(Discrete, shrunk, b, c, omega)
    let impulse_ok <- impulse_agrees(shrunk, b, c, omega)
    return continuous_ok && discrete_ok && impulse_ok

# The law that pins the discrete point: the transfer function at e^{i omega}
# is the z-transform sum_k C A^(k-1) B e^(-i omega k) of the impulse response
# of x[t+1] = A x[t] + B u[t], y = C x. With every entry of A at most 0.3 in
# size the terms past k = 80 are below 0.6^80.
define impulse_agrees(a : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real) : Bool !{} =
    let lags = for k : Fin 80. int(k)
    let start = ([[1.0, 0.0], [0.0, 1.0]], [[0.0], [0.0]], [[0.0], [0.0]])
    let summed <- fold(lags, start, state -> k -> add_lag(state, k))
    let expected = complex(summed[1], summed[2])
    let result <- transfer[2, 1, 2](Discrete, a, b, c, omega)
    case result
        D.Ok(found) =>
            let size = 1.0 + sum(sum(abs(found)))
            return sum(sum(abs(found - expected))) <= 1e-10 * size
        D.Err(_) =>
            return false
where
    define add_lag(state : (Real[Fin 2, Fin 2]) * (Real[Fin 2, Fin 1]) * (Real[Fin 2, Fin 1]), k : Int) : (Real[Fin 2, Fin 2]) * (Real[Fin 2, Fin 1]) * (Real[Fin 2, Fin 1]) !{} =
        let response = matmul(matmul(c, state[0]), b)
        let angle = omega * real(k + 1)
        return (matmul(a, state[0]), state[1] + response * cos(angle), state[2] - response * sin(angle))

property "a real system's transfer function is conjugate symmetric in both time domains, and the discrete one is the z-transform of the impulse response" [numbers=float64, cases=30, seed=61, size=3] forall (raw : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real in [1/4, 1, 5/2]) =
    expect symmetric_in_both(raw, b, c, omega)
```

## References

- Dahleh, M., Dahleh, M. A., & Verghese, G. (2011). Internal stability for LTI systems. Chapter 14 of *Lectures on Dynamic Systems and Control*. MIT OpenCourseWare, 6.241J Dynamic Systems and Control, Spring 2011. [ocw.mit.edu](https://ocw.mit.edu/courses/6-241j-dynamic-systems-and-control-spring-2011/69f0c2bb46799fce14117b510d57cbf0_MIT6_241JS11_chap14.pdf)
