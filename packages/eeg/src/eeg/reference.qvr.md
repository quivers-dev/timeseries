---
title: "Electrode references"
description: "Average, common, and bipolar reference matrices for EEG channels, with an orthonormal Helmert basis for average-referenced data."
---

Only differences of electric potential can be recorded, so every channel is defined relative to a reference, and a change of reference is a linear map. If $v$ is a row of electrode potentials, the channels are $vR$ for a matrix $R$ with a row for each electrode and a column for each channel. Each column of $R$ sums to zero, so that a potential common to all electrodes has no effect on any channel.

## Reference maps

For $C$ electrodes, the module constructs three such maps. Write $\mathbf{1}$ for the column of ones and $e_r$ for the indicator column of electrode $r$.

- `average` returns the average reference, which subtracts the mean of all electrodes from each one: $R = I - \mathbf{1}\mathbf{1}^{\mathsf T}/C$.
- `common` returns a common reference, which subtracts one electrode $r$ from each one: $R = I - e_r \mathbf{1}^{\mathsf T}$. The channel for the reference electrode itself is zero.
- `bipolar` returns a bipolar montage, in which each channel has a positive and a negative electrode and the column for the channel is $e_{+} - e_{-}$.

Electrodes are identified by integer labels, and the order of the labels is the order of the columns in the data. `average` uses only the number of labels. `common` and `bipolar` compare labels for equality, and both return `InvalidParameters`, the error of [`electrophysiology.preprocess`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/preprocess.qvr.md), when the electrode labels repeat. `common` also refuses a reference label that names no electrode, and `bipolar` a positive or negative label that names none. A bipolar channel whose two labels coincide is a zero column.

## Directions retained by the average reference

The average reference is an orthogonal projection of rank $C - 1$, since the only direction that it removes is $\mathbf{1}$. A noise density for average-referenced data needs an orthonormal basis of the remaining directions, as [`electrophysiology.noise`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/noise.qvr.md) explains. `average_basis` gives the Helmert basis, whose column $k$, for $k = 1, \ldots, C - 1$, compares electrode $k + 1$ with the mean of the electrodes before it:

$$U_{jk} = \frac{1}{\sqrt{k(k+1)}} \times \begin{cases} 1 & j \leq k\\ -k & j = k + 1\\ 0 & j > k + 1.\end{cases}$$

Each column sums to zero and has unit length, and distinct columns are orthogonal, so that $U^{\mathsf T}U = I$ and $UU^{\mathsf T}$ is the average reference when all $C - 1$ columns are present.

The argument `contrasts` is an array whose length `Rank` gives the number of columns, and its values are not read. The formula describes a column of the basis only for $k \leq C - 1$. The types do not relate `Rank` to `Channel`, and a column with $k \geq C$ would have no negative entry and would not sum to zero, so `average_basis` returns `InvalidParameters` unless `Rank` is less than `Channel`.

```qvr
import std.data as D
import std.math as Math
import electrophysiology.preprocess as P

define distinct_labels[Channel : Nat](electrodes : Int[Fin Channel]) : Bool !{} =
    let matches = for i : Fin Channel, j : Fin Channel. select(electrodes[i] == electrodes[j], 1.0, 0.0)
    return sum(sum(matches)) == sum(0.0 * real(electrodes) + 1.0)

define found_once[Electrode : Nat, Channel : Nat](electrodes : Int[Fin Electrode], labels : Int[Fin Channel]) : Bool !{} =
    let matches = map(electrodes, label -> select(label == labels, 1.0, 0.0))
    return sum(abs(sum(matches, axis=0) - 1.0)) == 0.0

export define average[Channel : Nat](electrodes : Int[Fin Channel]) : Real[Fin Channel, Fin Channel] !{} =
    let ones = 0.0 * real(electrodes) + 1.0
    let terms = map(electrodes, label -> ones)
    return diag(ones) - terms / sum(ones)

export define common[Channel : Nat](
    electrodes : Int[Fin Channel], reference : Int,
) : D.Result[P.Problem, Real[Fin Channel, Fin Channel]] !{} =
    let distinct <- distinct_labels[Channel](electrodes)
    let present <- found_once[Channel, 1](electrodes, [reference])
    if distinct && present then
        let ones = 0.0 * real(electrodes) + 1.0
        let offsets = map(electrodes, label -> select(label == reference, 1.0, 0.0) * ones)
        return D.Ok(diag(ones) - offsets)
    else
        return D.Err(P.InvalidParameters)

export define bipolar[Electrode : Nat, Channel : Nat](
    electrodes : Int[Fin Electrode], positive : Int[Fin Channel], negative : Int[Fin Channel],
) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
    let distinct <- distinct_labels[Electrode](electrodes)
    let positive_present <- found_once[Electrode, Channel](electrodes, positive)
    let negative_present <- found_once[Electrode, Channel](electrodes, negative)
    if distinct && positive_present && negative_present then
        return D.Ok(map(electrodes, label -> (select(label == positive, 1.0, 0.0) - select(label == negative, 1.0, 0.0))))
    else
        return D.Err(P.InvalidParameters)

export define average_basis[Channel : Nat, Rank : Nat](
    electrodes : Int[Fin Channel], contrasts : Int[Fin Rank],
) : D.Result[P.Problem, Real[Fin Channel, Fin Rank]] !{} =
    if length(contrasts) < length(electrodes) then
        let rows = cumsum(0.0 * real(electrodes) + 1.0) - 1.0
        let k = cumsum(0.0 * real(contrasts) + 1.0)
        let norm = sqrt(k * (k + 1.0))
        return D.Ok(map(rows, row -> select(row < k, 1.0 / norm, select(row == k, 0.0 - k / norm, 0.0))))
    else
        return D.Err(P.InvalidParameters)
```

## Example

For potentials $(1, 2, 4)$, whose mean is $7/3$, the average reference gives $(-4/3, -1/3, 5/3)$, and referencing to the first electrode gives $(0, 1, 3)$. The bipolar channel of the second electrode minus the first is $1$.

The test checks the first and third of the average-referenced values, the third of the common-referenced values, and the bipolar value. It also checks that the first column of the Helmert basis for three electrodes sums to zero. The second test checks, for four electrodes and to within $10^{-12}$, that the columns are orthonormal, $U^{\mathsf T} U = I$, and that $U U^{\mathsf T}$ is the average reference. The third checks six calls that the three functions refuse.

```qvr
define unwrap[Row : Nat, Column : Nat](result : D.Result[P.Problem, Real[Fin Row, Fin Column]]) : Real[Fin Row, Fin Column] !{} =
    case result
        D.Ok(matrix) =>
            return matrix
        D.Err(_) =>
            let undefined <- Math.nan()
            return for i : Fin Row, j : Fin Column. undefined

define refused[Row : Nat, Column : Nat](result : D.Result[P.Problem, Real[Fin Row, Fin Column]]) : Bool !{} =
    case result
        D.Err(P.InvalidParameters) =>
            return true
        _ =>
            return false

define reference_example() : Bool !{} =
    let values = [[1.0, 2.0, 4.0]]
    let reference <- average[3]([0, 1, 2])
    let fixed_result <- common[3]([0, 1, 2], 0)
    let difference_result <- bipolar[3, 1]([0, 1, 2], [1], [0])
    let basis_result <- average_basis[3, 2]([0, 1, 2], [0, 1])
    let fixed <- unwrap[3, 3](fixed_result)
    let difference <- unwrap[3, 1](difference_result)
    let basis <- unwrap[3, 2](basis_result)
    let averaged = matmul(values, reference)
    let relative = matmul(values, fixed)
    let contrasts = matmul(values, difference)
    let first_total = basis[0, 0] + basis[1, 0] + basis[2, 0]
    return abs(averaged[0, 0] + 4.0 / 3.0) < 1e-12 && abs(averaged[0, 2] - 5.0 / 3.0) < 1e-12 && relative[0, 2] == 3.0 && contrasts[0, 0] == 1.0 && abs(first_total) < 1e-12

test "reference maps preserve their specified differences" [numbers=float64] =
    expect reference_example()

define helmert_example() : Bool !{} =
    let labels = [0, 1, 2, 3]
    let basis_result <- average_basis[4, 3](labels, [0, 1, 2])
    let basis <- unwrap[4, 3](basis_result)
    let reference <- average[4](labels)
    let gram = matmul(transpose(basis), basis)
    let identity = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    return sum(sum(abs(gram - identity))) < 1e-12 && sum(sum(abs(matmul(basis, transpose(basis)) - reference))) < 1e-12

test "the Helmert columns are orthonormal and span the average reference" [numbers=float64] =
    expect helmert_example()

define refused_labels() : Bool !{} =
    let absent <- common[3]([0, 1, 2], 7)
    let repeated <- common[3]([0, 0, 1], 0)
    let unknown_negative <- bipolar[3, 1]([0, 1, 2], [1], [7])
    let unknown_positive <- bipolar[3, 2]([0, 1, 2], [1, 9], [0, 0])
    let repeated_pair <- bipolar[3, 1]([0, 1, 1], [1], [0])
    let excess <- average_basis[3, 3]([0, 1, 2], [0, 1, 2])
    let r1 <- refused[3, 3](absent)
    let r2 <- refused[3, 3](repeated)
    let r3 <- refused[3, 1](unknown_negative)
    let r4 <- refused[3, 2](unknown_positive)
    let r5 <- refused[3, 1](repeated_pair)
    let r6 <- refused[3, 3](excess)
    return r1 && r2 && r3 && r4 && r5 && r6

test "a label that names no electrode, a repeated label, or too many contrasts is refused" [numbers=float64] =
    expect refused_labels()
```

Since the columns of each map sum to zero, adding a constant $c$ to every electrode leaves the channels unchanged: $(v + c\mathbf{1})R = vR$. The property below checks this in floating point for the three maps on generated potentials and shifts, with the reference electrode and the bipolar pair each drawn from the three labels. The bipolar pair may thus coincide, in which case the channel is zero for both inputs.

The absolute difference between the shifted and the unshifted channels must be at most $10^{-12}$ times $1 + \sum_j \lvert v_j \rvert + \lvert c \rvert$. Rounding error in these products is several orders of magnitude below that bound at double precision, whereas a column whose sum differed from zero by $\delta$ would change the channel by $\delta c$. The 60 generated cases support the claim for three electrodes and for the generator's range of potentials.

```qvr
define constant_removed(potentials : Real[Fin 3], shift : Real, reference : Int, positive : Int, negative : Int) : Bool !{} =
    let labels = [0, 1, 2]
    let shifted = potentials + shift
    let averaged <- average[3](labels)
    let fixed_result <- common[3](labels, reference)
    let pair_result <- bipolar[3, 1](labels, [positive], [negative])
    let fixed <- unwrap[3, 3](fixed_result)
    let pair <- unwrap[3, 1](pair_result)
    let mean_gap = sum(abs(matmul([shifted], averaged) - matmul([potentials], averaged)))
    let common_gap = sum(abs(matmul([shifted], fixed) - matmul([potentials], fixed)))
    let pair_gap = sum(abs(matmul([shifted], pair) - matmul([potentials], pair)))
    let scale = 1.0 + sum(abs(potentials)) + abs(shift)
    return sum(mean_gap) <= 1e-12 * scale && sum(common_gap) <= 1e-12 * scale && sum(pair_gap) <= 1e-12 * scale

property "a potential common to all electrodes leaves every reference unchanged" [numbers=float64, cases=60, seed=11] forall (potentials : Real[Fin 3], shift : Real, reference : Int in [0, 1, 2], positive : Int in [0, 1, 2], negative : Int in [0, 1, 2]) =
    expect constant_removed(potentials, shift, reference, positive, negative)
```

## The family of references

The three maps are instances of one family: each takes the electrode labels and the scheme's own parameters to a matrix from electrodes to channels whose columns sum to zero. The signature `Reference` states the family, with parameters indexed by the number of channels, since a bipolar montage names one pair per channel. The average and common references keep one channel per electrode, so their modules read the channel labels from their parameters and return `InvalidParameters` when those labels are not the electrodes. `rereference` and the property after it are written once against the signature.

```qvr
export signature Reference
    family Params[Channel : Nat] : Type
    define matrix[Electrode : Nat, Channel : Nat](p : Params[Channel], electrodes : Int[Fin Electrode]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{}

define square[Electrode : Nat, Channel : Nat](electrodes : Int[Fin Electrode], channels : Int[Fin Channel], matrix : Real[Fin Channel, Fin Channel]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
    let present <- found_once[Electrode, Channel](electrodes, channels)
    if present && length(electrodes) == length(channels) then
        let placement = map(electrodes, label -> select(label == channels, 1.0, 0.0))
        return D.Ok(matmul(placement, matrix))
    else
        return D.Err(P.InvalidParameters)

export module Average : Reference
    export family Params[Channel : Nat] : Type = {channels : Int[Fin Channel]}
    export define matrix[Electrode : Nat, Channel : Nat](p : Params[Channel], electrodes : Int[Fin Electrode]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
        let reference <- average[Channel](p.channels)
        square[Electrode, Channel](electrodes, p.channels, reference)

export module Common : Reference
    export family Params[Channel : Nat] : Type = {channels : Int[Fin Channel], reference : Int}
    export define matrix[Electrode : Nat, Channel : Nat](p : Params[Channel], electrodes : Int[Fin Electrode]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
        let built <- common[Channel](p.channels, p.reference)
        case built
            D.Ok(reference) =>
                square[Electrode, Channel](electrodes, p.channels, reference)
            D.Err(problem) =>
                return D.Err(problem)

export module Bipolar : Reference
    export family Params[Channel : Nat] : Type = {positive : Int[Fin Channel], negative : Int[Fin Channel]}
    export define matrix[Electrode : Nat, Channel : Nat](p : Params[Channel], electrodes : Int[Fin Electrode]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
        bipolar[Electrode, Channel](electrodes, p.positive, p.negative)

export define rereference[Time : Nat, Electrode : Nat, Channel : Nat](module R : Reference, p : R.Params[Channel], electrodes : Int[Fin Electrode], potentials : Real[Fin Time, Fin Electrode]) : D.Result[P.Problem, Real[Fin Time, Fin Channel]] !{} =
    let built <- R.matrix[Electrode, Channel](p, electrodes)
    case built
        D.Ok(matrix) =>
            return D.Ok(matmul(potentials, matrix))
        D.Err(problem) =>
            return D.Err(problem)

define invariant[Channel : Nat](module R : Reference, p : R.Params[Channel], potentials : Real[Fin 3], shift : Real) : Bool !{} =
    let labels = [2, 0, 1]
    let before <- rereference[1, 3, Channel](R, p, labels, [potentials])
    let after <- rereference[1, 3, Channel](R, p, labels, [potentials + shift])
    let scale = 1.0 + sum(abs(potentials)) + abs(shift)
    case (before, after)
        (D.Ok(a), D.Ok(b)) =>
            return sum(sum(abs(a - b))) <= 1e-12 * scale
        _ =>
            return false

define every_reference(potentials : Real[Fin 3], shift : Real, reference : Int) : Bool !{} =
    let averaged <- invariant[3](Average, {channels = [0, 1, 2]}, potentials, shift)
    let fixed <- invariant[3](Common, {channels = [0, 1, 2], reference = reference}, potentials, shift)
    let pairs <- invariant[2](Bipolar, {positive = [1, 2], negative = [0, 0]}, potentials, shift)
    let placed <- rereference[1, 3, 3](Average, {channels = [0, 1, 2]}, [2, 0, 1], [potentials])
    let direct <- average[3]([0, 1, 2])
    let ordered = [[potentials[1], potentials[2], potentials[0]]]
    case placed
        D.Ok(channels) =>
            return averaged && fixed && pairs && sum(sum(abs(channels - matmul(ordered, direct)))) <= 1e-12 * (1.0 + sum(abs(potentials)))
        D.Err(_) =>
            return false

property "every reference of the family removes a potential common to all electrodes" [numbers=float64, cases=40, seed=13] forall (potentials : Real[Fin 3], shift : Real, reference : Int in [0, 1, 2]) =
    expect every_reference(potentials, shift, reference)
```

