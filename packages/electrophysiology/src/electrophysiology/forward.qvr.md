---
title: "Forward operators"
description: "Predicts a recording from source currents through a lead field and a sensor-to-channel map, and composes successive sensor maps."
---

The forward problem is to predict a recording from the currents that cause it. Maxwell's equations are linear in the currents, and at the frequencies of brain activity the field follows the currents without delay, which is the quasi-static approximation. The prediction at each time is thus a matrix product.

Let $J \in \mathbb{R}^{T \times S}$ give the current at each of $S$ sources over $T$ times, and let the lead field $F \in \mathbb{R}^{S \times N}$ give the response of each of $N$ raw sensors to a unit current at each source. The instrument or the analyst then combines the sensors into $C$ channels by a map $R \in \mathbb{R}^{N \times C}$. The predicted recording is

$$\widehat{Y} = J F R.$$

Time indexes rows throughout, so maps on sensors act on the right and compose from left to right. That is, applying $R_1$ and then $R_2$ is applying $R_1 R_2$.

A `Field` stores $F$ and $R$ separately, since the number of channels can differ from the number of sensors. For instance, a bipolar montage has fewer channels than electrodes, and a gradiometer combines several coils into one channel.

The three functions are pure matrix products and have no failure case. `compose` returns $R_1 R_2$, `project` returns $JFR$ for a `Field`, and `raw_project` returns $JF$ for a bare lead field. The type checker establishes that the dimensions agree: the columns of $J$ match the rows of $F$, the columns of $F$ match the rows of $R$, and the intermediate axis of two composed maps is shared. It does not check that the entries are finite or that the arrays are expressed in compatible units, which remain the caller's responsibility.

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

export define raw_project[Time : Nat, Source : Nat, Raw : Nat](
    currents : Real[Fin Time, Fin Source], field : Real[Fin Source, Fin Raw],
) : Real[Fin Time, Fin Raw] !{} =
    return matmul(currents, field)
```

## Examples

The first test takes the identity as the lead field, so currents $(3, 5)$ give raw values $(3, 5)$, and the average reference over the two channels gives $(-1, 1)$. The second composes a map from two sensors to three values with a map from three values to one, and compares the projection through the composed map with the value computed by hand, $-6$. Both comparisons are exact, since every intermediate value is a small integer or a half.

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

Projecting through a composed map equals projecting through the first map and then applying the second, $J F (R_1 R_2) = (J F R_1) R_2$, by the associativity of the matrix product. The property below checks this identity with exact arithmetic on 50 drawn arrays of the stated shapes. It thus supports the identity for those shapes and that generator, and the general statement rests on associativity.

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

## Sensor arrays and the shared lead field

EEG and MEG compute a lead field the same way: for each source, the array reads the field of a dipole with the source's position and moment at every sensor. They differ only in what a sensor reads, a potential at an electrode or a weighted flux through the points of a coil. `SensorArray` is the signature of an array: a type of conductor parameters, a type of sensor geometry indexed by the number of sensors and of points per sensor, and `respond`, which gives one reading per sensor for one dipole. `ArrayField` takes any array and stacks its responses into $F$, with a row for each source. Every array owes the law that its response is linear in the moment, and `superposition_gap` measures the departure from it, $\lvert r(a m_1 + b m_2) - a\, r(m_1) - b\, r(m_2) \rvert$ summed over sensors, so that each instance can check the law at its own geometry.

```qvr
export signature SensorArray
    family Params : Type
    family Sensors[Count : Nat, Point : Nat] : Type
    define respond[Count : Nat, Point : Nat](params : Params, origin : Real[Fin 3], moment : Real[Fin 3], sensors : Sensors[Count, Point]) : Real[Fin Count] !{}

export module ArrayField(Array : SensorArray)
    export define values[Source : Nat, Count : Nat, Point : Nat](
        params : Array.Params, origins : Real[Fin Source, Fin 3], moments : Real[Fin Source, Fin 3],
        sensors : Array.Sensors[Count, Point],
    ) : Real[Fin Source, Fin Count] !{} =
        let indices = for s : Fin Source. int(s)
        let field <- traverse(indices, s -> source_row(s))
        return field
    where
        define source_row(s : Int) : Real[Fin Count] !{} =
            Array.respond[Count, Point](params, origins[s], moments[s], sensors)

export define superposition_gap[Count : Nat, Point : Nat](
    module Array : SensorArray, params : Array.Params, origin : Real[Fin 3],
    first : Real[Fin 3], second : Real[Fin 3], a : Real, b : Real, sensors : Array.Sensors[Count, Point],
) : Real !{} =
    let combined = a * first + b * second
    let one <- Array.respond[Count, Point](params, origin, first, sensors)
    let two <- Array.respond[Count, Point](params, origin, second, sensors)
    let both <- Array.respond[Count, Point](params, origin, combined, sensors)
    return sum(abs(both - a * one - b * two))
```
