---
title: "Electrode references"
description: "Average, common, and bipolar reference matrices for EEG channels, with an orthonormal Helmert basis for average-referenced data."
---

Only differences of electric potential can be measured, so every EEG channel is defined relative to a reference. A change of reference is a linear map. If $v$ is a row of electrode potentials, the channels are $vR$, and each column of $R$ sums to zero, so that a potential common to all electrodes has no effect.

## Reference maps

For $C$ electrodes, the module constructs three such maps.

- The average reference subtracts the mean of all electrodes, $R = I - \mathbf{1}\mathbf{1}^{\mathsf T}/C$.
- A common reference subtracts one electrode $r$ from each, $R = I - e_r \mathbf{1}^{\mathsf T}$. The channel for the reference itself is zero.
- A bipolar montage gives each channel a positive and a negative electrode, so that the column for a channel is $e_{+} - e_{-}$.

Electrodes are identified by integer labels, whose order is the order of the columns in the data.

## Directions retained by the average reference

The average reference is an orthogonal projection of rank $C - 1$, since it removes the direction $\mathbf{1}$. A noise density for average-referenced data needs an orthonormal basis of the remaining directions, as [`electrophysiology.noise`](https://github.com/quivers-dev/timeseries/blob/main/packages/electrophysiology/src/electrophysiology/noise.qvr.md) explains. `average_basis` gives the Helmert basis, whose column $k$, for $k = 1, \ldots, C - 1$, compares electrode $k + 1$ with the mean of the electrodes before it:

$$U_{jk} = \frac{1}{\sqrt{k(k+1)}} \times \begin{cases} 1 & j \leq k\\ -k & j = k + 1\\ 0 & j > k + 1.\end{cases}$$

Each column sums to zero and has unit length, and distinct columns are orthogonal. The argument `contrasts` is an array whose length gives the number of columns.

```qvr
export define average[Channel : Nat](electrodes : Int[Fin Channel]) : Real[Fin Channel, Fin Channel] !{} =
    let ones = 0.0 * real(electrodes) + 1.0
    let terms = map(electrodes, label -> ones)
    return diag(ones) - terms / sum(ones)

export define common[Channel : Nat](
    electrodes : Int[Fin Channel], reference : Int,
) : Real[Fin Channel, Fin Channel] !{} =
    let ones = 0.0 * real(electrodes) + 1.0
    let offsets = map(electrodes, label -> select(label == reference, 1.0, 0.0) * ones)
    return diag(ones) - offsets

export define bipolar[Electrode : Nat, Channel : Nat](
    electrodes : Int[Fin Electrode], positive : Int[Fin Channel], negative : Int[Fin Channel],
) : Real[Fin Electrode, Fin Channel] !{} =
    return map(electrodes, label -> (select(label == positive, 1.0, 0.0) - select(label == negative, 1.0, 0.0)))

export define average_basis[Channel : Nat, Rank : Nat](
    electrodes : Int[Fin Channel], contrasts : Int[Fin Rank],
) : Real[Fin Channel, Fin Rank] !{} =
    let rows = cumsum(0.0 * real(electrodes) + 1.0) - 1.0
    let k = cumsum(0.0 * real(contrasts) + 1.0)
    let norm = sqrt(k * (k + 1.0))
    return map(rows, row -> select(row < k, 1.0 / norm, select(row == k, 0.0 - k / norm, 0.0)))

```

## Example

For potentials $(1, 2, 4)$, the average reference gives $(-4/3, -1/3, 5/3)$, and referencing to the first electrode gives $(0, 1, 3)$. The bipolar channel of the second electrode minus the first is $1$. The test also checks that the first column of the Helmert basis sums to zero.

```qvr
define reference_example() : Bool !{} =
    let values = [[1.0, 2.0, 4.0]]
    let reference <- average[3]([0, 1, 2])
    let fixed <- common[3]([0, 1, 2], 0)
    let difference <- bipolar[3, 1]([0, 1, 2], [1], [0])
    let basis <- average_basis[3, 2]([0, 1, 2], [0, 1])
    let averaged = matmul(values, reference)
    let relative = matmul(values, fixed)
    let contrasts = matmul(values, difference)
    let first_total = basis[0, 0] + basis[1, 0] + basis[2, 0]
    return abs(averaged[0, 0] + 4.0 / 3.0) < 1e-12 && abs(averaged[0, 2] - 5.0 / 3.0) < 1e-12 && relative[0, 2] == 3.0 && contrasts[0, 0] == 1.0 && abs(first_total) < 1e-12

test "reference maps preserve their specified differences" [numbers=float64] =
    expect reference_example()
```

Each map's columns sum to zero, so adding a constant $c$ to every electrode leaves the channels unchanged, $(v + c\mathbf{1})R = vR$. The property checks this in floating point for the three maps on drawn potentials, at every choice of reference electrode and bipolar pair among three electrodes.

```qvr
define constant_removed(potentials : Real[Fin 3], shift : Real, reference : Int, positive : Int, negative : Int) : Bool !{} =
    let labels = [0, 1, 2]
    let shifted = potentials + shift
    let averaged <- average[3](labels)
    let fixed <- common[3](labels, reference)
    let pair <- bipolar[3, 1](labels, [positive], [negative])
    let mean_gap = sum(abs(matmul([shifted], averaged) - matmul([potentials], averaged)))
    let common_gap = sum(abs(matmul([shifted], fixed) - matmul([potentials], fixed)))
    let pair_gap = sum(abs(matmul([shifted], pair) - matmul([potentials], pair)))
    let scale = 1.0 + sum(abs(potentials)) + abs(shift)
    return sum(mean_gap) <= 1e-12 * scale && sum(common_gap) <= 1e-12 * scale && sum(pair_gap) <= 1e-12 * scale

property "a potential common to all electrodes leaves every reference unchanged" [numbers=float64, cases=60, seed=11] forall (potentials : Real[Fin 3], shift : Real, reference : Int in [0, 1, 2], positive : Int in [0, 1, 2], negative : Int in [0, 1, 2]) =
    expect constant_removed(potentials, shift, reference, positive, negative)
```
