# Dynamic causal models for fMRI

A regional dynamic causal model (DCM) couples a neural network to a
vascular model at each region. The neural state $z$ and input $u$ determine
a matrix of connection parameters

$$
L(z,u)=A + \sum_j u_j B_j + \sum_k z_k D_k .
$$

The matrix parameterization of the SPM12 one-state model uses $L$ for
connections between regions and $-\exp(L_{ii})/2$ for self-connections.
The derivative is $\dot z=\widetilde L(z,u)z+Cu/16$. Source indices run
along the columns, target indices along the rows. Input or state
modulation can act on self-inhibition through the same log scale.
[SPM12 state equations](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_fx_fmri.m)

```qvr
import fmri.vascular as V
import fmri.vascular.coupling as Coupling
import fmri.vascular.balloon as Balloon
import fmri.vascular.readout as Readout

export family Connections[Region : Nat, Input : Nat] : Type = {intrinsic : Real[Fin Region, Fin Region], input_gain : Real[Fin Input, Fin Region, Fin Region], drive : Real[Fin Region, Fin Input], state_gain : Real[Fin Region, Fin Region, Fin Region]}

export define effective_matrix[Region : Nat, Input : Nat](
    p : Connections[Region, Input], state : Real[Fin Region], input : Real[Fin Input],
) : Real[Fin Region, Fin Region] !{} =
    let from_input = for i : Fin Region, j : Fin Region. sum(for k : Fin Input. input[k] * p.input_gain[k, i, j])
    let from_state = for i : Fin Region, j : Fin Region. sum(for k : Fin Region. state[k] * p.state_gain[k, i, j])
    let raw = p.intrinsic + from_input + from_state
    return for i : Fin Region, j : Fin Region. select(i == j, -0.5 * exp(raw[i, j]), raw[i, j])

export define neural_rates[Region : Nat, Input : Nat](
    p : Connections[Region, Input], state : Real[Fin Region], input : Real[Fin Input],
) : Real[Fin Region] !{} =
    let matrix <- effective_matrix[Region, Input](p, state, input)
    return matmul(matrix, state) + matmul(p.drive, input) / 16.0

export module RegionalVascular = V.Compose(Coupling.FlowInducing, Balloon.Windkessel, Readout.RevisedReadout)

export define vascular_parameters(log_decay : Real, log_transit : Real, log_signal_ratio : Real) : RegionalVascular.Parameters !{} =
    let baseline : V.Baseline = {extraction = 0.4, resting_volume = 0.04}
    let coupling : Coupling.FlowInducing.Parameters = {efficacy = 1.0, signal_decay = 1.0 / (0.64 * exp(log_decay)), feedback = 1.0 / 0.32}
    let balloon : Balloon.Windkessel.Parameters = {transit = 2.0 * exp(log_transit), stiffness = 0.32}
    let readout <- Readout.spm_revised_1_5_tesla(exp(log_signal_ratio))
    return {baseline = baseline, coupling = coupling, balloon = balloon, readout = readout}
```

Use the neural state coordinate of each region as the drive to
`RegionalVascular.rates`. Its flow, volume, and deoxyhemoglobin coordinates
are positive, with resting value one. SPM12 integrates their logarithms.
`RegionalVascular.readout` returns the signal change as a fraction, which
is multiplied by 100 for SPM's percentage units.
[SPM12 BOLD readout](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_gx_fmri.m)

## SPM12 matrix priors

In the one-state matrix convention, the intrinsic mean is $1/128$ for
an included off-diagonal edge and zero elsewhere. The intrinsic variance
is the inverse precision for included off-diagonal edges and each
diagonal entry. Input gains, driving inputs, and state gains have mean
zero and unit variance where included. A zero variance fixes a parameter
at its mean. The log transit time (one per region), log signal decay,
and log signal ratio have mean zero and variance $1/256$ each.
`spm_matrix_priors` specifies this convention even at one region. To
compare it directly to the SPM12 routine, use a square mask of order at
least two, because SPM12 treats a scalar as a vector of mode parameters.
[SPM12 prior equations](https://github.com/spm/spm12/blob/3085dac00ac804adb190a7e82c6ef11866c8af02/spm_dcm_fmri_priors.m)

```qvr
export family ConnectionMask[Region : Nat, Input : Nat] : Type = {intrinsic : Bool[Fin Region, Fin Region], input_gain : Bool[Fin Input, Fin Region, Fin Region], drive : Bool[Fin Region, Fin Input], state_gain : Bool[Fin Region, Fin Region, Fin Region]}

export family Parameters[Region : Nat, Input : Nat] : Type = {connections : Connections[Region, Input], log_transit : Real[Fin Region], log_decay : Real, log_signal_ratio : Real}

export family PriorMoments[Region : Nat, Input : Nat] : Type = {mean : Parameters[Region, Input], variance : Parameters[Region, Input]}

export define spm_default_log_precision() : Real !{} =
    return log(64.0)

export define spm_matrix_priors[Region : Nat, Input : Nat](
    mask : ConnectionMask[Region, Input], log_precision : Real,
) : PriorMoments[Region, Input] !{} =
    let included = for i : Fin Region, j : Fin Region. real(i != j && mask.intrinsic[i, j])
    let allowed = for i : Fin Region, j : Fin Region. real(i == j || mask.intrinsic[i, j])
    let input_gain = for k : Fin Input, i : Fin Region, j : Fin Region. real(mask.input_gain[k, i, j])
    let drive = for i : Fin Region, j : Fin Input. real(mask.drive[i, j])
    let state_gain = for k : Fin Region, i : Fin Region, j : Fin Region. real(mask.state_gain[k, i, j])
    let zero_b = for k : Fin Input, i : Fin Region, j : Fin Region. 0.0
    let zero_c = for i : Fin Region, j : Fin Input. 0.0
    let zero_d = for k : Fin Region, i : Fin Region, j : Fin Region. 0.0
    let mean_edges : Connections[Region, Input] = {intrinsic = included / 128.0, input_gain = zero_b, drive = zero_c, state_gain = zero_d}
    let var_edges : Connections[Region, Input] = {intrinsic = allowed * exp(-log_precision), input_gain = input_gain, drive = drive, state_gain = state_gain}
    let transit_mean = for r : Fin Region. 0.0
    let transit_variance = for r : Fin Region. 1.0 / 256.0
    let mean : Parameters[Region, Input] = {connections = mean_edges, log_transit = transit_mean, log_decay = 0.0, log_signal_ratio = 0.0}
    let variance : Parameters[Region, Input] = {connections = var_edges, log_transit = transit_variance, log_decay = 1.0 / 256.0, log_signal_ratio = 1.0 / 256.0}
    return {mean = mean, variance = variance}
```

## Checks

In the two-region example, the input doubles the first self-inhibition
and the second state doubles the second self-inhibition. With
$z=(2,-1)$ and $u=2$, the regional derivatives are $-1.25$ and $-0.5$.

```qvr
define neural_example() : Bool !{} =
    let p : Connections[2, 1] = {intrinsic = [[0.0, 0.25], [-0.5, 0.0]], input_gain = [[[0.34657359027997264, 0.0], [0.0, 0.0]]], drive = [[8.0], [-4.0]], state_gain = [[[0.0, 0.0], [0.0, 0.34657359027997264]], [[0.0, 0.0], [0.0, 0.0]]]}
    let rate <- neural_rates[2, 1](p, [2.0, -1.0], [2.0])
    return abs(rate[0] + 1.25) < 1e-14 && abs(rate[1] + 0.5) < 1e-14

test "modulation changes self-inhibition before the regional neural derivative" [numbers=float64] =
    expect neural_example()

define prior_example() : Bool !{} =
    let mask : ConnectionMask[2, 1] = {intrinsic = [[false, true], [false, true]], input_gain = [[[true, false], [false, false]]], drive = [[true], [false]], state_gain = [[[false, false], [false, false]], [[false, false], [true, false]]]}
    let precision <- spm_default_log_precision()
    let p <- spm_matrix_priors[2, 1](mask, precision)
    let a_mean : Real[Fin 2, Fin 2] = [[0.0, 0.0078125], [0.0, 0.0]]
    let a_var : Real[Fin 2, Fin 2] = [[0.015625, 0.015625], [0.0, 0.015625]]
    let d_var : Real[Fin 2, Fin 2, Fin 2] = [[[0.0, 0.0], [0.0, 0.0]], [[0.0, 0.0], [1.0, 0.0]]]
    let difference = sum(sum(abs(p.mean.connections.intrinsic - a_mean))) + sum(sum(abs(p.variance.connections.intrinsic - a_var))) + sum(sum(sum(abs(p.variance.connections.state_gain - d_var))))
    return difference < 1e-14 && p.variance.connections.drive[0, 0] == 1.0 && p.variance.connections.drive[1, 0] == 0.0 && p.variance.connections.input_gain[0, 0, 0] == 1.0 && p.variance.log_decay == 0.00390625 && p.variance.log_transit[1] == 0.00390625 && p.variance.log_signal_ratio == 0.00390625

test "the SPM12 matrix priors match the included edges and mandatory self-connections" [numbers=float64] =
    expect prior_example()
```
