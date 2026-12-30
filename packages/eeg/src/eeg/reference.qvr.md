---
title: "Electrode references"
description: "Average, common, and bipolar reference matrices for EEG channels, with an orthonormal Helmert basis for average-referenced data."
---

Only differences of electric potential can be recorded, and so every channel is defined relative to a reference, and a change of reference is a linear map. If $v$ is a row of electrode potentials, the channels are $vR$ for a matrix $R$ with a row for each electrode and a column for each channel. Each column of $R$ sums to zero, so that a potential common to all electrodes has no effect on any channel.

## Reference maps

For $C$ electrodes, the module constructs three such maps. Write $\mathbf{1}$ for the column of ones and $e_r$ for the indicator column of electrode $r$.

- `average` returns the average reference, which subtracts the mean of all electrodes from each one: $R = I - \mathbf{1}\mathbf{1}^{\mathsf T}/C$.
- `common` returns a common reference, which subtracts one electrode $r$ from each one: $R = I - e_r \mathbf{1}^{\mathsf T}$. The channel for the reference electrode itself is zero.
- `bipolar` returns a bipolar montage, in which each channel has a positive and a negative electrode and the column for the channel is $e_{+} - e_{-}$.

Electrodes are identified by integer labels, and the order of the labels is the order of the columns in the data. `average` uses only the number of labels and has no failure case.

`common` and `bipolar` compare labels for equality, and both return `InvalidParameters`, a constructor of the `Problem` type of [`electrophysiology.preprocess`](../../../electrophysiology/src/electrophysiology/preprocess.qvr.md), when the electrode labels repeat. `common` also refuses a reference label that is the label of no electrode, and `bipolar` a positive or negative label that is the label of none. A bipolar channel whose two labels coincide is a zero column.

## Directions retained by the average reference

The average reference is an orthogonal projection of rank $C - 1$, since the only direction that it removes is $\mathbf{1}$. A noise density for average-referenced data needs an orthonormal basis of the remaining directions, as [`electrophysiology.noise`](../../../electrophysiology/src/electrophysiology/noise.qvr.md) explains. `average_basis` gives the Helmert basis, whose column $k$, for $k = 1, \ldots, C - 1$, compares electrode $k + 1$ with the mean of the electrodes before it:

$$U_{jk} = \frac{1}{\sqrt{k(k+1)}} \times \begin{cases} 1 & j \leq k\\ -k & j = k + 1\\ 0 & j > k + 1.\end{cases}$$

Each column sums to zero and has unit length, and distinct columns are orthogonal, so that $U^{\mathsf T}U = I$ and $UU^{\mathsf T}$ is the average reference when all $C - 1$ columns are present.

The argument `contrasts` is an array whose length `Rank` gives the number of columns, and its values are not read. The formula describes a column of the basis only for $k \leq C - 1$. The types do not relate `Rank` to `Channel`, and a column with $k \geq C$ would have no negative entry and would not sum to zero. `average_basis` thus returns `InvalidParameters` unless `Rank` is less than `Channel`.

The block below defines the four functions and the two private checks on labels, `distinct_labels` and `found_once`. `common` and `bipolar` use both checks, as does the private helper `square` in the section on the family of references.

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

For potentials $(1, 2, 4)$, whose mean is $7/3$, the average reference gives $(-4/3, -1/3, 5/3)$, referencing to the first electrode gives $(0, 1, 3)$, and referencing to the third gives $(-3, -2, 0)$. The bipolar channel of the second electrode minus the first is $1$.

The first test checks the first and third of the average-referenced values, the third of the values referenced to the first electrode, all three referenced to the third, and the bipolar value. It also checks that the first column of the Helmert basis for three electrodes sums to zero. The average-referenced values and the column sum are compared to within $10^{-12}$, and the other values exactly.

The second test checks, for four electrodes and to within $10^{-12}$, that the columns are orthonormal, $U^{\mathsf T} U = I$, and that $U U^{\mathsf T}$ is the average reference. In both tests the private helper `unwrap` replaces a refused result with a matrix of undefined entries, so that a refusal fails the comparison.

The third test checks six refused calls. `common` refuses a reference label that no electrode has and a repeated electrode label, `bipolar` refuses an unknown negative label, an unknown positive label, and a repeated electrode label, and `average_basis` refuses three columns for three electrodes.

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
    let last_result <- common[3]([0, 1, 2], 2)
    let difference_result <- bipolar[3, 1]([0, 1, 2], [1], [0])
    let basis_result <- average_basis[3, 2]([0, 1, 2], [0, 1])
    let fixed <- unwrap[3, 3](fixed_result)
    let last <- unwrap[3, 3](last_result)
    let difference <- unwrap[3, 1](difference_result)
    let basis <- unwrap[3, 2](basis_result)
    let averaged = matmul(values, reference)
    let relative = matmul(values, fixed)
    let to_last = matmul(values, last)
    let contrasts = matmul(values, difference)
    let first_total = basis[0, 0] + basis[1, 0] + basis[2, 0]
    return abs(averaged[0, 0] + 4.0 / 3.0) < 1e-12 && abs(averaged[0, 2] - 5.0 / 3.0) < 1e-12 && relative[0, 2] == 3.0 && to_last[0, 0] == -3.0 && to_last[0, 1] == -2.0 && to_last[0, 2] == 0.0 && contrasts[0, 0] == 1.0 && abs(first_total) < 1e-12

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

## The family of references

The three maps are instances of one family. Each takes the electrode labels and the parameters of its own scheme to a matrix from electrodes to channels whose columns sum to zero. The signature `Reference` has one operation, `matrix`, and a type of parameters `Params` that is indexed by the number of channels, since a bipolar montage gives one pair of labels per channel. The signature fixes these types only, and so the zero column sums are an obligation on each instance, which the property below checks.

`Average`, `Common`, and `Bipolar` are the instances. The average and common references keep one channel per electrode, and so their modules take the channel labels from their parameters, build the square map over those labels, and place its rows in the order of the electrode labels through the private helper `square`. They return `InvalidParameters` unless the channel labels are distinct, each is the label of exactly one electrode, and the two lists have the same length, and `Common` also returns any problem that `common` reports for the channel labels and the reference label. `Bipolar` calls `bipolar` with the pairs in its parameters.

`rereference` takes an instance, its parameters, the electrode labels, and a matrix of potentials with a row for each time, and it returns the potentials multiplied by the reference matrix, or the problem that `matrix` reports. Both `rereference` and the check `invariant` that the property runs are written once against the signature.

Since the columns of each map sum to zero, adding a constant $c$ to every electrode leaves the channels unchanged: $(v + c\mathbf{1})R = vR$. The property below checks this in floating point for the three instances on generated potentials and shifts, with the reference electrode and the first bipolar pair each drawn from the three labels. The bipolar pair may thus coincide, in which case the channel is zero for both inputs.

The absolute difference between the shifted and the unshifted channels must be at most $10^{-12}$ times $1 + \sum_j \lvert v_j \rvert + \lvert c \rvert$. Rounding error in these products is several orders of magnitude below that bound at double precision, whereas a column whose sum differed from zero by $\delta$ would change the channel by $\delta c$. The 60 generated cases support the claim for three electrodes and for the generator's range of potentials.

The property also checks two values directly, with the electrodes listed in another order than the channels. `Average` must give the channels that `average` gives for the potentials taken in channel order, and `Common` at the drawn electrode must subtract the potential of that electrode from every channel. Both comparisons allow $10^{-12}$ times $1 + \sum_j \lvert v_j \rvert$.

The test after the property gives `Average` the channel labels $(0, 0, 1)$ for the electrodes $(0, 1, 2)$ and requires `InvalidParameters`. Each of those channel labels is the label of exactly one electrode and the two lists have the same length, and so the refusal depends on the check that the channel labels are distinct.

```qvr
export signature Reference
    family Params[Channel : Nat] : Type
    define matrix[Electrode : Nat, Channel : Nat](p : Params[Channel], electrodes : Int[Fin Electrode]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{}

define square[Electrode : Nat, Channel : Nat](electrodes : Int[Fin Electrode], channels : Int[Fin Channel], matrix : Real[Fin Channel, Fin Channel]) : D.Result[P.Problem, Real[Fin Electrode, Fin Channel]] !{} =
    let distinct <- distinct_labels[Channel](channels)
    let present <- found_once[Electrode, Channel](electrodes, channels)
    if distinct && present && length(electrodes) == length(channels) then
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

define every_reference(potentials : Real[Fin 3], shift : Real, reference : Int, positive : Int, negative : Int) : Bool !{} =
    let averaged <- invariant[3](Average, {channels = [0, 1, 2]}, potentials, shift)
    let fixed <- invariant[3](Common, {channels = [0, 1, 2], reference = reference}, potentials, shift)
    let pairs <- invariant[2](Bipolar, {positive = [positive, 2], negative = [negative, 0]}, potentials, shift)
    let placed <- rereference[1, 3, 3](Average, {channels = [0, 1, 2]}, [2, 0, 1], [potentials])
    let direct <- average[3]([0, 1, 2])
    let ordered = [[potentials[1], potentials[2], potentials[0]]]
    let anchored <- rereference[1, 3, 3](Common, {channels = [0, 1, 2], reference = reference}, [2, 0, 1], [potentials])
    let level = ordered[0, reference]
    let expected = [[ordered[0, 0] - level, ordered[0, 1] - level, ordered[0, 2] - level]]
    case (placed, anchored)
        (D.Ok(channels), D.Ok(relative)) =>
            return averaged && fixed && pairs && sum(sum(abs(channels - matmul(ordered, direct)))) <= 1e-12 * (1.0 + sum(abs(potentials))) && sum(sum(abs(relative - expected))) <= 1e-12 * (1.0 + sum(abs(potentials)))
        _ =>
            return false

property "every reference of the family removes a potential common to all electrodes" [numbers=float64, cases=60, seed=13] forall (potentials : Real[Fin 3], shift : Real, reference : Int in [0, 1, 2], positive : Int in [0, 1, 2], negative : Int in [0, 1, 2]) =
    expect every_reference(potentials, shift, reference, positive, negative)

define repeated_channels() : Bool !{} =
    let repeated <- Average.matrix[3, 3]({channels = [0, 0, 1]}, [0, 1, 2])
    case repeated
        D.Err(P.InvalidParameters) =>
            return true
        _ =>
            return false

test "the average reference refuses a repeated channel label" [numbers=float64] =
    expect repeated_channels()
```

