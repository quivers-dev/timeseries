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

with $\omega$ in radians per step. These describe the response once the effect of the initial state has died out, which requires $A$ to be stable: its eigenvalues must have negative real parts in continuous time and moduli below one in discrete time. The functions do not check stability. If $i\omega$, or $e^{i\omega}$ in discrete time, is an eigenvalue of $A$, then the matrix to be inverted is singular and the linear solve raises an error.

## Spectra

If the input is random with cross-spectrum $S_u(\omega)$ and the measurement adds independent noise with cross-spectrum $S_e(\omega)$, then the output has cross-spectrum

$$S_y(\omega) = H(\omega)\, S_u(\omega)\, H(\omega)^{*} + S_e(\omega),$$

where $H^{*}$ is the conjugate transpose. The off-diagonal entries predict the coherence and phase difference between pairs of outputs. The two input spectra must use the same units and normalization, which `output_spectrum` cannot check.

The two transfer functions differ only in the point at which the resolvent $(zI - A)^{-1}$ is taken, $z = i\omega$ or $z = e^{i\omega}$. `TimeDomain` is the signature of that choice, with the instances `Continuous` and `Discrete`, and `transfer` takes the domain as a module argument; `continuous` and `discrete` are `transfer` at the two instances.

The following block defines `continuous` and `discrete`, which return the matrix $H(\omega)$ with one row for each output and one column for each input, and `output_spectrum`, which evaluates $S_y$ at one frequency from $H$, $S_u$ and $S_e$ at that frequency. The type checker establishes that the three matrices have compatible shapes.

```qvr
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

export module Continuous : TimeDomain
    export define point(omega : Real) : Complex !{} =
        return complex(0.0, omega)

export module Discrete : TimeDomain
    export define point(omega : Real) : Complex !{} =
        return complex(cos(omega), sin(omega))

export define transfer[State : Nat, Drive : Nat, Output : Nat](
    module T : TimeDomain, a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : Complex[Fin Output, Fin Drive] !{} =
    let z <- T.point(omega)
    resolvent[State, Drive, Output](a, b, c, z)

export define continuous[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : Complex[Fin Output, Fin Drive] !{} =
    transfer[State, Drive, Output](Continuous, a, b, c, omega)

export define discrete[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : Complex[Fin Output, Fin Drive] !{} =
    transfer[State, Drive, Output](Discrete, a, b, c, omega)

export define output_spectrum[Output : Nat, Drive : Nat](
    transfer : Complex[Fin Output, Fin Drive],
    drive : Complex[Fin Drive, Fin Drive], noise : Complex[Fin Output, Fin Output],
) : Complex[Fin Output, Fin Output] !{} =
    return matmul(matmul(transfer, drive), adjoint(transfer)) + noise
```

## Examples

With $A = -1$ and $B = C = 1$ in continuous time, $H(\omega) = 1/(1 + i\omega)$, so $H(0) = 1$ and $|H(1)|^2 = 1/2$. Adding noise of power $1/4$ to an input of unit power gives an output of $3/4$ at $\omega = 1$. With $A = 1/2$ in discrete time, $H(0) = 2$ and $H(\pi) = -2/3$.

The test requires these four values to within $10^{-12}$. Each of them is real, and the system has one input and one output. A second test fixes the phase of $H$ and the off-diagonal entries of $S_y$. The continuous system with $A = -1$ has $H(1) = (1 - i)/2$, and the discrete system with $A = 1/2$ has $H(\pi/2) = -0.4 - 0.8i$. A chain of two states with $A = \begin{pmatrix} -1 & 0 \\ 1 & -1 \end{pmatrix}$, $B = (1, 0)$ and $C = I$ has $H(1) = ((1 - i)/2,\ -i/2)$, and for $S_u = 1$ and $S_e = 0$ its output spectrum is $\begin{pmatrix} 1/2 & (1 + i)/4 \\ (1 - i)/4 & 1/4 \end{pmatrix}$, which is Hermitian.

```qvr
define spectra_example() : Bool !{} =
    let zero <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 0.0)
    let nonzero <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0)
    let drive : Complex[Fin 1, Fin 1] = complex([[1.0]], [[0.0]])
    let noise : Complex[Fin 1, Fin 1] = complex([[0.25]], [[0.0]])
    let predicted <- output_spectrum[1, 1](nonzero, drive, noise)
    let dc <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 0.0)
    let nyquist <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 3.141592653589793)
    return abs(zero[0, 0] - complex(1.0, 0.0)) < 1e-12 && abs(predicted[0, 0] - complex(0.75, 0.0)) < 1e-12 && abs(dc[0, 0] - complex(2.0, 0.0)) < 1e-12 && abs(nyquist[0, 0] - complex(-2.0 / 3.0, 0.0)) < 1e-12

test "continuous and discrete resolvents give the forced response and output spectrum" [numbers=float64] =
    expect spectra_example()

define phase_example() : Bool !{} =
    let lowpass <- continuous[1, 1, 1]([[-1.0]], [[1.0]], [[1.0]], 1.0)
    let quarter <- discrete[1, 1, 1]([[0.5]], [[1.0]], [[1.0]], 1.5707963267948966)
    let chain <- continuous[2, 1, 2]([[-1.0, 0.0], [1.0, -1.0]], [[1.0], [0.0]], [[1.0, 0.0], [0.0, 1.0]], 1.0)
    let drive : Complex[Fin 1, Fin 1] = complex([[1.0]], [[0.0]])
    let noise : Complex[Fin 2, Fin 2] = complex([[0.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [0.0, 0.0]])
    let predicted <- output_spectrum[2, 1](chain, drive, noise)
    let first = abs(lowpass[0, 0] - complex(0.5, -0.5)) < 1e-12 && abs(quarter[0, 0] - complex(-0.4, -0.8)) < 1e-12
    let second = abs(chain[0, 0] - complex(0.5, -0.5)) < 1e-12 && abs(chain[1, 0] - complex(0.0, -0.5)) < 1e-12
    let third = abs(predicted[0, 0] - complex(0.5, 0.0)) < 1e-12 && abs(predicted[1, 1] - complex(0.25, 0.0)) < 1e-12
    let fourth = abs(predicted[0, 1] - complex(0.25, 0.25)) < 1e-12 && abs(predicted[1, 0] - complex(0.25, -0.25)) < 1e-12
    return first && second && third && fourth

test "the transfer functions carry the phase of the response and the output cross-spectrum is Hermitian" [numbers=float64] =
    expect phase_example()
```

## Laws

For a system with real matrices, both points satisfy $z(-\omega) = \overline{z(\omega)}$, so the transfer function at $-\omega$ is the complex conjugate of the transfer function at $\omega$. The property below checks this symmetry for both domains through `transfer`, for a drawn stable system with two states, one input and two outputs.

```qvr
define conjugate_symmetric(module T : TimeDomain, a : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real) : Bool !{} =
    let ahead <- transfer[2, 1, 2](T, a, b, c, omega)
    let behind <- transfer[2, 1, 2](T, a, b, c, 0.0 - omega)
    let size = 1.0 + sum(sum(abs(ahead)))
    return sum(sum(abs(behind - conj(ahead)))) <= 1e-10 * size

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
    let lags = for k : Fin 80. k
    let start = ([[1.0, 0.0], [0.0, 1.0]], [[0.0], [0.0]], [[0.0], [0.0]])
    let summed <- fold(lags, start, state -> k -> add_lag(state, k))
    let expected = complex(summed[1], summed[2])
    let found <- transfer[2, 1, 2](Discrete, a, b, c, omega)
    let size = 1.0 + sum(sum(abs(found)))
    return sum(sum(abs(found - expected))) <= 1e-10 * size
where
    define add_lag(state : (Real[Fin 2, Fin 2]) * (Real[Fin 2, Fin 1]) * (Real[Fin 2, Fin 1]), k : Int) : (Real[Fin 2, Fin 2]) * (Real[Fin 2, Fin 1]) * (Real[Fin 2, Fin 1]) !{} =
        let response = matmul(matmul(c, state[0]), b)
        let angle = omega * real(k + 1)
        return (matmul(a, state[0]), state[1] + response * cos(angle), state[2] - response * sin(angle))

property "a real system's transfer function is conjugate symmetric in both time domains, and the discrete one is the z-transform of the impulse response" [numbers=float64, cases=30, seed=61, size=3] forall (raw : Real[Fin 2, Fin 2], b : Real[Fin 2, Fin 1], c : Real[Fin 2, Fin 2], omega : Real in [1/4, 1, 5/2]) =
    expect symmetric_in_both(raw, b, c, omega)
```
