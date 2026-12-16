# Forward operators

Let $J$ have one row per time point and one column per source, and let $F$ have
one row per source and one column per raw sensor. A sensor map $R$ mixes the raw
sensor values into the output channels. The prediction is $\widehat Y = JFR$.
Two successive maps $R_1$ and $R_2$ compose by matrix multiplication in that order.

The field stores the raw sensor axis separately from the output channel axis.
This lets the same calculation express a square average reference, a bipolar
montage with fewer output channels, or a magnetic sensor map.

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

With an identity lead field, the current pair $(3,5)$ gives raw sensor values
$(3,5)$. Applying the two-channel average reference gives $(-1,1)$. A pair of
successive maps with different intermediate and output dimensions composes to
the same result as applying each map to the raw signal.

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
