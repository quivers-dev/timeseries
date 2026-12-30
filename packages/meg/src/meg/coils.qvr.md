---
title: "Coil response"
description: "Weighted point sums that describe magnetometers, axial and planar gradiometers, and optically pumped sensors, with their field responses."
---

A pickup coil responds to the flux through its area, a gradiometer to the difference between the fluxes through two coils, and an optically pumped magnetometer to the component of the field along its sensitive axis. None of these is the field vector at a point, and this module represents all of them as a weighted sum of normal components over points.

## Coils as weighted points

A `Coil` consists of points $x_k$, normals $n_k$, and weights $w_k$. Its response to a field $B$ is

$$\sum_k w_k\; n_k \cdot B(x_k).$$

`respond` computes this sum from the values of the field at the coil's points, which the caller supplies in the order of the points. The normals are used as given, and so they must be unit vectors for the response to be a component of the field. `respond` and `point` check nothing and have no failure case. With weights that sum to one over the area of a coil, the response approximates the mean of the normal component, in the units of the field.

The module constructs two simple integration rules.

- `point` has one point with a given gain, for a small magnetometer or an optically pumped one.
- `difference` has two points separated by a baseline $\delta$ along a unit vector $u$ around a center $x$, with weights $\pm 1/\delta$. Its response, $n \cdot [B(x + \tfrac{\delta}{2}u) - B(x - \tfrac{\delta}{2}u)]/\delta$, is a central difference that approximates the derivative of $n \cdot B$ along $u$, in units of field per unit of length.

```qvr
import std.data as D
import std.math as Math
import electrophysiology.preprocess as P

export family Coil[Point : Nat] : Type = {points : Real[Fin Point, Fin 3], normals : Real[Fin Point, Fin 3], weights : Real[Fin Point]}

export define respond[Point : Nat](coil : Coil[Point], field : Real[Fin Point, Fin 3]) : Real !{} =
    let projected = for p : Fin Point. sum(coil.normals[p] * field[p])
    return sum(coil.weights * projected)

export define point(center : Real[Fin 3], normal : Real[Fin 3], gain : Real) : Coil[1] !{} =
    return {points = [center], normals = [normal], weights = [gain]}

export define difference(
    center : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3], separation : Real,
) : D.Result[P.Problem, Coil[2]] !{} =
    let bounded <- Math.finite(separation)
    if separation != 0.0 && bounded then
        let offset = (0.5 * separation) * direction
        let weights = [1.0 / separation, -1.0 / separation]
        let coil : Coil[2] = {points = [center + offset, center - offset], normals = [normal, normal], weights = weights}
        return D.Ok(coil)
    else
        return D.Err(P.InvalidParameters)
```

For an axial gradiometer, $u$ is the normal $n$, and for a planar gradiometer, $u$ lies in the plane of the coil. Both respond weakly to distant sources, whose fields are nearly uniform over the sensor.

`difference` returns `InvalidParameters`, a constructor of the `Problem` type of [`electrophysiology.preprocess`](../../../electrophysiology/src/electrophysiology/preprocess.qvr.md), for a separation that is zero or not finite, since the weights divide by it. A negative separation is accepted and gives the same coil with its two points exchanged. The function does not check that the normal and the direction are unit vectors, and the direction must be one for $\delta$ to be the distance between the points. A coil with spatial extent is described by supplying its own points and weights to the `Coil` record.

## Example

In the field $B(x, y, z) = (2z, 0, 2x)$, a magnetometer at $x = 0.3$ with normal $z$ records $0.6$. A planar gradiometer along $x$ with a baseline of $0.1$ records the derivative $2$, which the central difference reproduces without truncation error because the field is linear. An axial gradiometer records zero, since $B_z$ does not depend on $z$.

The first test checks the first two values to within $10^{-12}$ and requires the axial response to be exactly zero. It also checks that the planar gradiometer has a response of exactly zero to a uniform field, and that a point coil with normal $x$ and gain $0.9$ scales the $x$ component of a field by that gain. The private helper `unwrap` replaces a refused coil with one of undefined entries, so that a refusal fails these comparisons.

The second test checks that `difference` refuses a separation of zero, an infinite one, and one that is not a number, and that it accepts a separation of $-0.1$.

```qvr
define linear_field[Point : Nat](coil : Coil[Point]) : Real !{} =
    let values = for p : Fin Point. [2.0 * coil.points[p, 2], 0.0, 2.0 * coil.points[p, 0]]
    respond[Point](coil, values)

define unwrap(result : D.Result[P.Problem, Coil[2]]) : Coil[2] !{} =
    case result
        D.Ok(coil) =>
            return coil
        D.Err(_) =>
            let undefined <- Math.nan()
            let missing : Coil[2] = {points = [[undefined, undefined, undefined], [undefined, undefined, undefined]], normals = [[undefined, undefined, undefined], [undefined, undefined, undefined]], weights = [undefined, undefined]}
            return missing

define coil_responses() : Bool !{} =
    let center = [0.3, 0.0, 0.0]
    let normal = [0.0, 0.0, 1.0]
    let sensor <- point(center, normal, 1.0)
    let planar_result <- difference(center, normal, [1.0, 0.0, 0.0], 0.1)
    let axial_result <- difference(center, normal, normal, 0.1)
    let planar <- unwrap(planar_result)
    let axial <- unwrap(axial_result)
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

define refused_baseline(separation : Real) : Bool !{} =
    let result <- difference([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], separation)
    case result
        D.Err(P.InvalidParameters) =>
            return true
        _ =>
            return false

define infinite_baseline() : Bool !{} =
    let unbounded <- Math.inf()
    let undefined <- Math.nan()
    let too_long <- refused_baseline(unbounded)
    let unknown <- refused_baseline(undefined)
    return too_long && unknown

test "a difference coil refuses a zero or nonfinite baseline" [numbers=float64] =
    expect refused_baseline(0.0)
    expect infinite_baseline()
    expect not refused_baseline(-0.1)
```

The response is linear in the field, and a difference coil does not respond to a field that takes the same value at its two points. The two properties below check these claims with equalities in exact arithmetic, each on 50 generated cases. The first draws the normals, weights, two fields, and a scalar for a coil with two points. The second draws a field, a normal, and a direction for a difference coil with a separation of $1/4$.

```qvr
define linear_response(normals : Real[Fin 2, Fin 3], weights : Real[Fin 2], a : Real[Fin 2, Fin 3], b : Real[Fin 2, Fin 3], scale : Real) : Bool !{} =
    let coil : Coil[2] = {points = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], normals = normals, weights = weights}
    let combined <- respond[2](coil, a + scale * b)
    let first <- respond[2](coil, a)
    let second <- respond[2](coil, b)
    return combined == first + scale * second

property "a coil's response is linear in the field" [cases=50, seed=7] forall (normals : Real[Fin 2, Fin 3], weights : Real[Fin 2], a : Real[Fin 2, Fin 3], b : Real[Fin 2, Fin 3], scale : Real) =
    expect linear_response(normals, weights, a, b, scale)

define uniform_cancels(field : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3]) : Bool !{} =
    let gradiometer_result <- difference([0.0, 0.0, 0.0], normal, direction, 0.25)
    let gradiometer <- unwrap(gradiometer_result)
    let response <- respond[2](gradiometer, [field, field])
    return response == 0.0

property "a difference coil cancels a uniform field" [cases=50, seed=9] forall (field : Real[Fin 3], normal : Real[Fin 3], direction : Real[Fin 3]) =
    expect uniform_cancels(field, normal, direction)
```
