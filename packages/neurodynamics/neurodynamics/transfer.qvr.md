# Linear transfer and output spectra

Let $A$ advance the state, $B$ map an input into state coordinates, and
$C$ read the state in output coordinates. In continuous time, an input
with time dependence $e^{i\omega t}$ gives the transfer

$$H(\omega)=C(i\omega I-A)^{-1}B.$$

Here $\omega$ is in radians per time unit. For a discrete state with
$x_{t+1}=Ax_t+Bu_t$, substituting $e^{i\omega t}$ gives
$H(\omega)=C(e^{i\omega}I-A)^{-1}B$, with $\omega$ in radians per step.
Both calculations solve for the forced state response. Frequencies
where the system matrix is singular raise the linear solve's error.

If a stationary drive has cross-spectrum $S_u(\omega)$ and the sensor
noise is independent with cross-spectrum $S_e(\omega)$, the output
cross-spectrum is $H S_u H^\ast + S_e$. This calculation allows a full
matrix for each spectrum. The caller chooses the units and spectral
normalization used by both.

```qvr
define resolvent[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], z : Complex,
) : Complex[Fin Output, Fin Drive] !{} =
    let identity = diag(for i : Fin State. 1.0)
    let system = z * complex(identity, 0.0 * identity) - complex(a, 0.0 * a)
    let response = solve(system, complex(b, 0.0 * b))
    return matmul(complex(c, 0.0 * c), response)

export define continuous[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : Complex[Fin Output, Fin Drive] !{} =
    resolvent[State, Drive, Output](a, b, c, complex(0.0, omega))

export define discrete[State : Nat, Drive : Nat, Output : Nat](
    a : Real[Fin State, Fin State], b : Real[Fin State, Fin Drive],
    c : Real[Fin Output, Fin State], omega : Real,
) : Complex[Fin Output, Fin Drive] !{} =
    resolvent[State, Drive, Output](a, b, c, complex(cos(omega), sin(omega)))

export define output_spectrum[Output : Nat, Drive : Nat](
    transfer : Complex[Fin Output, Fin Drive],
    drive : Complex[Fin Drive, Fin Drive], noise : Complex[Fin Output, Fin Output],
) : Complex[Fin Output, Fin Output] !{} =
    return matmul(matmul(transfer, drive), adjoint(transfer)) + noise
```

## Tests

With continuous dynamics $A=-1$ and $B=C=1$, the transfer at zero
frequency is one and its squared magnitude at $\omega=1$ is one half.
With discrete dynamics $A=1/2$ the transfer is two at zero frequency
and $-2/3$ at the Nyquist frequency.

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
```
