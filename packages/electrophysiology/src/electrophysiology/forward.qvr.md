---
title: "Forward operators"
description: "Predicts a recording from source currents through a lead field and a sensor-to-channel map, and composes successive sensor maps."
---

The forward problem is to predict a recording from the currents that cause it. Maxwell's equations are linear in the currents, and at the frequencies of brain activity the field follows them without delay. The prediction at each time is thus a matrix product.

Let $J \in \mathbb{R}^{T \times S}$ give the current at each of $S$ sources over time, and let the lead field $F \in \mathbb{R}^{S \times N}$ give the response of each of $N$ raw sensors to a unit current at each source. The instrument or the analyst then combines the sensors into $C$ channels by a map $R \in \mathbb{R}^{N \times C}$. The predicted recording is

$$\widehat{Y} = J F R.$$

Time indexes rows throughout, so maps on sensors act on the right and compose from left to right: applying $R_1$ and then $R_2$ is applying $R_1 R_2$, which `compose` computes.

A `Field` stores $F$ and $R$ separately, since the number of channels can differ from the number of sensors. A bipolar montage has fewer channels than electrodes, and a gradiometer combines several coils into one channel. `project` computes $JFR$, and `raw_project` computes $JF$.

```qvr
export family Field[Source : Nat, Raw : Nat, Channel : Nat] : Type
    constructor Field : Real[Fin Source, Fin Raw] * Real[Fin Raw, Fin Channel] -> Field[Source, Raw, Channel]

export define compose[Raw : Nat, Intermediate : Nat, Channel : Nat](
    first : Real[Fin Raw, Fin Intermediate],
    second : Real[Fin Intermediate, Fin Channel],
) : Real[Fin Raw, Fin Channel] !{} =
    return matmul(first, second)

export define project[Time : Nat, Source : Nat, Raw : Nat, Channel : Nat](
    currents : Real[Fin Time, Fin Source], operator : Field[Source, Raw, Channel],
) : Real[Fin Time, Fin Channel] !{} =
    case operator
        Field(field, sensors) =>
            return matmul(matmul(currents, field), sensors)

export define raw_project[Time : Nat, Source : Nat, Channel : Nat](
    currents : Real[Fin Time, Fin Source], field : Real[Fin Source, Fin Channel],
) : Real[Fin Time, Fin Channel] !{} =
    return matmul(currents, field)
```

## Examples

With the identity as the lead field, currents $(3, 5)$ give raw values $(3, 5)$, and the average reference over the two channels gives $(-1, 1)$. The second test composes a map from two sensors to three values with a map from three values to one, and compares the result with the value computed by hand, $-6$.

```qvr
define reference_example() : Bool !{} =
    let currents = [[3.0, 5.0]]
    let field = [[1.0, 0.0], [0.0, 1.0]]
    let reference = [[0.5, -0.5], [-0.5, 0.5]]
    let voltage <- project[1, 2, 2, 2](currents, Field(field, reference))
    let flux <- raw_project[1, 2, 2](currents, field)
    return voltage[0, 0] == -1.0 && voltage[0, 1] == 1.0 && flux[0, 0] == 3.0 && flux[0, 1] == 5.0

define composition_example() : Bool !{} =
    let first = [[1.0, 2.0, 0.0], [0.0, 0.0, 3.0]]
    let second = [[1.0], [1.0], [-1.0]]
    let combined <- compose[2, 3, 1](first, second)
    let output <- project[1, 2, 2, 1]([[3.0, 5.0]], Field([[1.0, 0.0], [0.0, 1.0]], combined))
    return output[0, 0] == -6.0

test "a reference acts on the raw channel values" [numbers=float64] =
    expect reference_example()

test "successive sensor maps compose on their intermediate axis" [numbers=float64] =
    expect composition_example()
```

Projecting through a composed map equals projecting through the first map and then applying the second, $J F (R_1 R_2) = (J F R_1) R_2$. The property checks this exactly on drawn rational arrays.

```qvr
define composed_projection(
    currents : Real[Fin 1, Fin 2], field : Real[Fin 2, Fin 2],
    first : Real[Fin 2, Fin 3], second : Real[Fin 3, Fin 1],
) : Bool !{} =
    let combined <- compose[2, 3, 1](first, second)
    let direct <- project[1, 2, 2, 1](currents, Field(field, combined))
    let staged <- project[1, 2, 2, 3](currents, Field(field, first))
    return sum(sum(abs(direct - matmul(staged, second)))) == 0.0

property "projection through composed sensor maps is projection in stages" [cases=50, seed=5] forall (currents : Real[Fin 1, Fin 2], field : Real[Fin 2, Fin 2], first : Real[Fin 2, Fin 3], second : Real[Fin 3, Fin 1]) =
    expect composed_projection(currents, field, first, second)
```
