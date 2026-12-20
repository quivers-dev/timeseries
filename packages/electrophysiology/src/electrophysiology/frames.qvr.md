---
title: "Rigid coordinate frames"
description: "Rigid transformations typed by their device, head, or MRI frames, with application, inversion, and composition checked by frame."
---

The positions needed for a forward model are measured in different coordinate systems. Sensors are located relative to the recording device, electrodes and landmarks relative to the head, and sources relative to an anatomical image. Combining positions from two systems without converting them produces a lead field that is wrong but looks plausible. This module gives each transformation a type that names the systems it relates.

A `Rigid(a, b)` consists of a rotation $R$ and an offset $t$ and takes a point in frame $a$ to frame $b$ by

$$x \mapsto R x + t.$$

The inverse of $(R, t)$ is $(R^{\mathsf T}, -R^{\mathsf T} t)$, and applying $(R_1, t_1)$ and then $(R_2, t_2)$ is applying $(R_2 R_1, R_2 t_1 + t_2)$. `compose` is defined only when the target of the first transformation is the source of the second, so a device position cannot be treated as an anatomical one without the transformation between them. The functions assume that $R$ is orthogonal, which the type does not check.

A point itself is an array of three numbers without a frame. The orientation of a coil or a dipole is a direction, and it should be multiplied by $R$ without adding $t$.

```qvr
export index Frame = Device | Head | MRI

export family Rigid(source : Frame, target : Frame) : Type
    constructor Rigid[a : Frame, b : Frame] : Real[Fin 3, Fin 3] * Real[Fin 3] -> Rigid(a, b)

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

The test rotates by a quarter turn about the third axis and translates. Composing the transformation with its inverse gives a map from the device frame to itself, and that map returns a point to its position.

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
