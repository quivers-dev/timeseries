# Rigid coordinate frames

A location can be recorded in device, head, or anatomical coordinates.
The type of a `Rigid` map names both frames, which determines which two
maps can compose. Computationally the map acts on a column coordinate
as $x\mapsto Rx+t$. For an orthogonal $R$, its inverse has rotation
$R^\top$ and offset $-R^\top t$.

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
