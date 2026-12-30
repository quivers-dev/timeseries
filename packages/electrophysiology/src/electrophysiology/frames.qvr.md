---
title: "Rigid coordinate frames"
description: "Rigid transformations typed by their device, head, or MRI frames, with application, inversion, and composition checked by frame."
---

The positions needed for a forward model are measured in different systems. Sensors are located relative to the recording device, electrodes and landmarks relative to the head, and sources relative to an anatomical image. Combining positions from two systems without converting them produces a lead field that is wrong but looks plausible. This module gives each transformation a type that records the systems it relates.

The index `Frame` has the three values `Device`, `Head` and `MRI`. A `Rigid(a, b)` consists of a rotation matrix $R$ and an offset $t$, and takes a point in frame $a$ to frame $b$ by

$$x \mapsto R x + t.$$

The inverse of $(R, t)$ is $(R^{\mathsf T}, -R^{\mathsf T} t)$, and applying $(R_1, t_1)$ and then $(R_2, t_2)$ is applying $(R_2 R_1, R_2 t_1 + t_2)$. Unlike the sensor maps in [`forward`](forward.qvr.md), these transformations act on column vectors from the left, and so a composition is written with the later rotation first.

`apply` returns $Rx + t$. `invert` takes a `Rigid(a, b)` to a `Rigid(b, a)`, and `compose` takes a `Rigid(a, b)` and a `Rigid(b, c)` to a `Rigid(a, c)`. The type checker thus rejects a composition in which the target of the first transformation differs from the source of the second, and a device position cannot reach the anatomical frame without the transformations between them.

The types constrain the transformations only. A point is an array of three numbers without a frame, and so `apply` cannot detect a point that is given in the wrong frame. The functions also assume that $R$ is orthogonal, which neither the type nor any function checks. `invert` uses the transpose as the inverse, and for any other matrix its result is not the inverse map.

The orientation of a coil or a dipole is a direction, which should be multiplied by $R$ without adding $t$. Since `apply` always adds the offset, rotate a direction with a transformation whose offset is zero.

```qvr
export index Frame = Device | Head | MRI

export family Rigid(source : Frame, target : Frame) : Type
    constructor Rigid[a : Frame, b : Frame] : Real[Fin 3, Fin 3], Real[Fin 3] -> Rigid(a, b)

export define apply[source : Frame, target : Frame](
    transform : Rigid(source, target), point : Real[Fin 3],
) : Real[Fin 3] !{} =
    case transform
        Rigid(rotation, offset) =>
            return matmul(rotation, point) + offset

export define invert[source : Frame, target : Frame](
    transform : Rigid(source, target),
) : Rigid(target, source) !{} =
    case transform
        Rigid(rotation, offset) =>
            let reverse = transpose(rotation)
            return Rigid(reverse, 0.0 - matmul(reverse, offset))

export define compose[source : Frame, middle : Frame, target : Frame](
    first : Rigid(source, middle), second : Rigid(middle, target),
) : Rigid(source, target) !{} =
    case (first, second)
        (Rigid(r1, t1), Rigid(r2, t2)) =>
            return Rigid(matmul(r2, r1), matmul(r2, t1) + t2)
```

## Example

The test rotates by a quarter turn about the third axis and translates by $(2, 1, 0)$. Composing this transformation with its inverse gives a map from the device frame to itself, and the test checks that this map returns the point $(3, -2, 4)$ to its position. The comparison is exact, since the entries of the rotation are $0$ and $\pm 1$.

This test would detect a wrong sign or a missing transpose in `invert`. It would not detect a wrong order of rotations in `compose`, since a rotation commutes with its inverse, and the property of the next section composes rotations about two different axes for that reason. The test illustrates the inverse law for one transformation, and the law for all rotations follows from the algebra above.

```qvr
define inverse_fixture() : Bool !{} =
    let transform : Rigid(Device, Head) = Rigid([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]], [2.0, 1.0, 0.0])
    let reverse <- invert[Device, Head](transform)
    let combined <- compose[Device, Head, Device](transform, reverse)
    let result <- apply[Device, Device](combined, [3.0, -2.0, 4.0])
    return result[0] == 3.0 && result[1] == -2.0 && result[2] == 4.0

test "composition with the inverse recovers the source coordinate" [numbers=float64] =
    expect inverse_fixture()
```

## Laws

Rigid transformations between frames form a [groupoid](https://ncatlab.org/nlab/show/groupoid) that acts on points. Applying a composite is applying its parts in turn, and the inverse undoes a transformation.

The property checks both laws at the point $(3, -2, 4)$, to within $10^{-12}$ in the summed absolute difference. The first transformation rotates about the third axis by one of four listed angles and the second about the first axis by one of three, with offsets that depend on one of three listed shifts, which gives 36 assignments.

```qvr
define about_z(angle : Real) : Real[Fin 3, Fin 3] !{} =
    return [[cos(angle), 0.0 - sin(angle), 0.0], [sin(angle), cos(angle), 0.0], [0.0, 0.0, 1.0]]

define about_x(angle : Real) : Real[Fin 3, Fin 3] !{} =
    return [[1.0, 0.0, 0.0], [0.0, cos(angle), 0.0 - sin(angle)], [0.0, sin(angle), cos(angle)]]

define action_laws(first_angle : Real, second_angle : Real, shift : Real) : Bool !{} =
    let r1 <- about_z(first_angle)
    let r2 <- about_x(second_angle)
    let first : Rigid(Device, Head) = Rigid(r1, [shift, 1.0, -2.0])
    let second : Rigid(Head, MRI) = Rigid(r2, [0.5, 0.0 - shift, 3.0])
    let point = [3.0, -2.0, 4.0]
    let composite <- compose[Device, Head, MRI](first, second)
    let direct <- apply[Device, MRI](composite, point)
    let middle <- apply[Device, Head](first, point)
    let staged <- apply[Head, MRI](second, middle)
    let reverse <- invert[Device, Head](first)
    let back <- apply[Head, Device](reverse, middle)
    return sum(abs(direct - staged)) <= 1e-12 && sum(abs(back - point)) <= 1e-12

property "a composite acts as its parts in turn, and the inverse undoes a transformation" [numbers=float64] forall (first_angle : Real in [0, 1/2, 2, -3], second_angle : Real in [0, 1, -5/4], shift : Real in [-7, 0, 5/2]) =
    expect action_laws(first_angle, second_angle, shift)
```
