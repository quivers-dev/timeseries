# Coil response

Each coil is a finite integration rule. At a point, the pickup records the
component of the field along the coil normal. Weights integrate over the
coil or combine readings from different coils. A two-point difference
divided by the separation approximates a directional derivative. Unit
orientation vectors give field readings in tesla before the weights are
applied.

```qvr
export family Coil[Point : Nat] : Type = {points : Real[Fin Point, Fin 3], normals : Real[Fin Point, Fin 3], weights : Real[Fin Point]}

export define respond[Point : Nat](coil : Coil[Point], field : Real[Fin Point, Fin 3]) : Real !{} =
    let projected = for p : Fin Point. sum(coil.normals[p] * field[p])
    return sum(coil.weights * projected)

export define point(center : Real[Fin 3], normal : Real[Fin 3], gain : Real) : Coil[1] !{} =
    return {points = [center], normals = [normal], weights = [gain]}

export define difference(
    center : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3], separation : Real,
) : Coil[2] !{} =
    let offset = (0.5 * separation) * direction
    let weights = [1.0 / separation, -1.0 / separation]
    return {points = [center + offset, center - offset], normals = [normal, normal], weights = weights}
```

The one-point rule gives a magnetometer at unit gain or an optical pickup at
its calibrated gain. For the difference rule, use a unit separation
direction and a positive separation in meters. The direction is the normal
for an axial gradiometer and lies in the coil plane for a planar gradiometer.
A quadrature chosen independently of these rules can describe an extended
coil.

In the field $B(x,y,z)=(2z,0,2x)$, a $z$-normal magnetometer at $x=0.3$ m
registers 0.6 T. A planar gradiometer with the same normal and a baseline
along $x$ registers 2 T per meter. With the baseline along $z$, the axial
device registers zero.

```qvr
define linear_field[Point : Nat](coil : Coil[Point]) : Real !{} =
    let values = for p : Fin Point. [2.0 * coil.points[p, 2], 0.0, 2.0 * coil.points[p, 0]]
    respond[Point](coil, values)

define coil_responses() : Bool !{} =
    let center = [0.3, 0.0, 0.0]
    let normal = [0.0, 0.0, 1.0]
    let sensor <- point(center, normal, 1.0)
    let planar <- difference(center, normal, [1.0, 0.0, 0.0], 0.1)
    let axial <- difference(center, normal, normal, 0.1)
    let magnetometer <- linear_field[1](sensor)
    let perpendicular <- linear_field[2](planar)
    let parallel <- linear_field[2](axial)
    let homogeneous <- respond[2](planar, [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0]])
    let optical <- point(center, [1.0, 0.0, 0.0], 0.9)
    let calibrated <- respond[1](optical, [[1.0, 2.0, 3.0]])
    let expected = abs(magnetometer - 0.6) < 1e-12 && abs(perpendicular - 2.0) < 1e-12
    return expected && parallel == 0.0 && homogeneous == 0.0 && calibrated == 0.9

test "pickup axes, gain, and baseline distinguish sensor responses" [numbers=float64] =
    expect coil_responses()
```
