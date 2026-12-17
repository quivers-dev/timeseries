---
title: "Shared preprocessing of sensor models"
description: "Applies one linear step to a recording, its lead field, and its noise covariance, refusing pairs whose processing histories differ."
---

A recording is rarely modeled as it was acquired. It is referenced, projected, or whitened first, and the model of the recording has to change in the same way. Comparing an average-referenced recording with predictions for unreferenced electrodes, for instance, introduces an error that no choice of source currents removes.

## Transforming a measurement model

Let a linear step map $C$ channels to $K$ channels by $P \in \mathbb{R}^{C \times K}$. If $Y = JG + E$, where the rows of $E$ have covariance $\Sigma$, then $YP = J(GP) + EP$, and the rows of $EP$ have covariance $P^{\mathsf T} \Sigma P$. The step thus acts on all three arrays,

$$(Y,\ G,\ \Sigma) \mapsto (YP,\ GP,\ P^{\mathsf T} \Sigma P).$$

`apply` computes this for any $P$, including a reference, a projection that removes an artifact, and a whitening map.

## Recording what was done

The recording and the geometry often come from different files, so a program cannot assume that the same steps were applied to both. Each thus carries a history of its steps, with the latest first. A `Stage` identifies a step by a name and by a digest of the map that was used. Two steps called "average" that were computed from different sets of electrodes have different digests.

`pair` returns the recording and geometry together if their histories agree and `MismatchedHistory` otherwise, and `apply` makes the same check before it transforms them. `MissingStageIdentity` reports a step without a name or a digest.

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

## Example

The difference of two channels takes the recording $(3, 5)$ to $-2$ and the lead field $(1, 2)$ to $-1$. With noise variances 2 and 5 and covariance 1, the variance of the difference is $2 + 5 - 2 = 5$. The test also checks that a step with the same name and another digest is refused.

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
