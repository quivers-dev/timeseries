# Electrode references

A reference is a linear map $R$ applied to the right of a row of electrode
values. The common average reference is $I-\mathbf{1}\mathbf{1}^\top/C$.
A common electrode reference subtracts one electrode from each output.
A bipolar channel subtracts its negative electrode from its positive electrode.
The ordered integer electrode labels identify the input columns. The contrast
array gives the output axis of the range basis.

The average reference removes the direction $\mathbf 1$. For $C=K+1$
electrodes, the $k$th Helmert contrast, indexed from 1, has its first $k$
entries equal to $1/\sqrt{k(k+1)}$, entry $k+1$ equal to
$-k/\sqrt{k(k+1)}$, and the remaining entries equal to zero. These columns
form an orthonormal basis for the retained noise.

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

Subtracting the mean of $(1,2,4)$ gives $(-4/3,-1/3,5/3)$. Relative to its
first electrode, the same input gives $(0,1,3)$. The first two electrodes
of a three-electrode reference basis have equal and opposite first entries.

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
