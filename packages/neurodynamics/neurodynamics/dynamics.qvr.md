# Continuous neural dynamics

A linear network with state $z$, input $u$, dynamics matrix $A$ and drive
matrix $C$ has derivative $Az+Cu$. A bilinear model lets each $u_j$
modulate the dynamics through an additional matrix $B_j$. A state-modulated
model adds a matrix $D_k$ multiplied by the state coordinate $z_k$:

$$\dot z = Az+Cu+\sum_j u_j B_j z+\sum_k z_k D_k z.$$

Setting the modulation arrays to zero gives the simpler networks, with
the same input and state axes. A fixed input has a linear equilibrium
$z_*=-A^{-1}Cu$ when $A$ is invertible. Stability requires the real parts
of the eigenvalues of $A$ to be negative.

```qvr
export define linear[State : Nat, Input : Nat](
    state : Real[Fin State], input : Real[Fin Input],
    dynamics : Real[Fin State, Fin State], drive : Real[Fin State, Fin Input],
) : Real[Fin State] !{} =
    return matmul(dynamics, state) + matmul(drive, input)

define modulated[State : Nat, Input : Nat](
    state : Real[Fin State], amplitude : Real[Fin Input],
    changes : Real[Fin Input, Fin State, Fin State],
) : Real[Fin State] !{} =
    let response = matmul(changes, state)
    return matmul(amplitude, response)

export define bilinear[State : Nat, Input : Nat](
    state : Real[Fin State], input : Real[Fin Input], dynamics : Real[Fin State, Fin State],
    drive : Real[Fin State, Fin Input], input_changes : Real[Fin Input, Fin State, Fin State],
) : Real[Fin State] !{} =
    let baseline <- linear[State, Input](state, input, dynamics, drive)
    let change <- modulated[State, Input](state, input, input_changes)
    return baseline + change

export define nonlinear[State : Nat, Input : Nat](
    state : Real[Fin State], input : Real[Fin Input], dynamics : Real[Fin State, Fin State],
    drive : Real[Fin State, Fin Input], input_changes : Real[Fin Input, Fin State, Fin State],
    state_changes : Real[Fin State, Fin State, Fin State],
) : Real[Fin State] !{} =
    let baseline <- bilinear[State, Input](state, input, dynamics, drive, input_changes)
    let change <- modulated[State, State](state, state, state_changes)
    return baseline + change

export define modulated_matrix[State : Nat, Input : Nat](
    state : Real[Fin State], input : Real[Fin Input], dynamics : Real[Fin State, Fin State],
    input_changes : Real[Fin Input, Fin State, Fin State], state_changes : Real[Fin State, Fin State, Fin State],
) : Real[Fin State, Fin State] !{} =
    let from_input = for i : Fin State, j : Fin State. sum(for k : Fin Input. input[k] * input_changes[k, i, j])
    let from_state = for i : Fin State, j : Fin State. sum(for k : Fin State. state[k] * state_changes[k, i, j])
    return dynamics + from_input + from_state

export define equilibrium[State : Nat, Input : Nat](
    dynamics : Real[Fin State, Fin State], drive : Real[Fin State, Fin Input],
    input : Real[Fin Input],
) : Real[Fin State] !{} =
    return solve(dynamics, 0.0 - matmul(drive, input))
```

For scalar dynamics $-2$ and constant drive 3, the equilibrium is 1.5.
The derivative at state 1 is 1. The bilinear and nonlinear laws at zero
modulation must recover that derivative.

```qvr
define nested_models() : Bool !{} =
    let a <- linear[1, 1]([1.0], [1.0], [[-2.0]], [[3.0]])
    let b <- bilinear[1, 1]([1.0], [1.0], [[-2.0]], [[3.0]], [[[0.0]]])
    let c <- nonlinear[1, 1]([1.0], [1.0], [[-2.0]], [[3.0]], [[[0.0]]], [[[0.0]]])
    let fixed <- equilibrium[1, 1]([[-2.0]], [[3.0]], [1.0])
    return a[0] == 1.0 && b[0] == a[0] && c[0] == a[0] && fixed[0] == 1.5

test "zero modulation recovers the linear network" [numbers=float64] =
    expect nested_models()
```
