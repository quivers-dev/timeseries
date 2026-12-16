# Shared preprocessing of sensor models

A linear preprocessing step must act on the observations, lead field, and
noise together. A map $P$ that converts $C$ sensor coordinates to $K$
reported coordinates sends a recording $Y$, a lead field $G$, and a
sensor covariance $\Sigma$ to $YP$, $GP$, and $P^\top\Sigma P$.
The same calculation serves a reference, a linear artifact projection, or
a whitening map.

A preprocessing history lists the stages in reverse application order.
Each stage identifies the map by its name and its provenance digest.
`pair` checks those identities when observations and geometry arrive
separately. `apply` transports all three arrays and attaches the same
stage to each history.

```qvr
import std.data as D

export record Stage {name : String, digest : String}

export family Problem : Type deriving (Eq)
    constructor MismatchedHistory : Problem
    constructor MissingStageIdentity : Problem

export family Recording[Time : Nat, Channel : Nat] : Type = {data : Real[Fin Time, Fin Channel], history : D.List[Stage]}

export family Geometry[Source : Nat, Channel : Nat] : Type = {field : Real[Fin Source, Fin Channel], covariance : Real[Fin Channel, Fin Channel], history : D.List[Stage]}

export family Measurement[Time : Nat, Source : Nat, Channel : Nat] : Type = Recording[Time, Channel] * Geometry[Source, Channel]

define agree(left : D.List[Stage], right : D.List[Stage]) : Bool !{} =
    case (left, right)
        (D.Nil, D.Nil) =>
            return true
        (D.Cons(a, more_left), D.Cons(b, more_right)) =>
            if a.name == b.name && a.digest == b.digest then
                agree(more_left, more_right)
            else
                return false
        _ =>
            return false

export define pair[Time : Nat, Source : Nat, Channel : Nat](
    recording : Recording[Time, Channel], geometry : Geometry[Source, Channel],
) : D.Result[Problem, Measurement[Time, Source, Channel]] !{} =
    let matched <- agree(recording.history, geometry.history)
    if matched then
        return D.Ok((recording, geometry))
    else
        return D.Err(MismatchedHistory)

export define apply[Time : Nat, Source : Nat, Raw : Nat, Channel : Nat](
    recording : Recording[Time, Raw], geometry : Geometry[Source, Raw],
    stage : Stage, operator : Real[Fin Raw, Fin Channel],
) : D.Result[Problem, Measurement[Time, Source, Channel]] !{} =
    if stage.name == "" || stage.digest == "" then
        return D.Err(MissingStageIdentity)
    else
        let admitted <- pair[Time, Source, Raw](recording, geometry)
        case admitted
            D.Err(problem) =>
                return D.Err(problem)
            D.Ok((received, modeled)) =>
                let history = D.Cons(stage, received.history)
                let samples : Recording[Time, Channel] = {data = matmul(received.data, operator), history = history}
                let system : Geometry[Source, Channel] = {field = matmul(modeled.field, operator), covariance = matmul(matmul(transpose(operator), modeled.covariance), operator), history = history}
                return D.Ok((samples, system))
```

The difference of two channels with values $(3,5)$ gives $-2$.
The same difference changes a lead-field row $(1,2)$ to $-1$ and a
covariance with diagonal $(2,5)$ and off-diagonals $1$ to variance $5$.
A matching stage name with a different digest does not establish a
shared preprocessing map.

```qvr
define together() : Bool !{} =
    let recording : Recording[1, 2] = {data = [[3.0, 5.0]], history = D.Nil}
    let geometry : Geometry[1, 2] = {field = [[1.0, 2.0]], covariance = [[2.0, 1.0], [1.0, 5.0]], history = D.Nil}
    let stage : Stage = {name = "bipolar", digest = "first"}
    let projected <- apply[1, 1, 2, 1](recording, geometry, stage, [[1.0], [-1.0]])
    case projected
        D.Ok((observed, modeled)) =>
            let other : Geometry[1, 1] = {field = modeled.field, covariance = modeled.covariance, history = D.Cons({name = "bipolar", digest = "second"}, D.Nil)}
            let mismatch <- pair[1, 1, 1](observed, other)
            case mismatch
                D.Err(MismatchedHistory) =>
                    return observed.data[0, 0] == -2.0 && modeled.field[0, 0] == -1.0 && modeled.covariance[0, 0] == 5.0
                _ =>
                    return false
        _ =>
            return false

test "one linear stage moves all sensor arrays and mixed histories are refused" [numbers=float64] =
    expect together()
```
