---
title: "Shared preprocessing of sensor models"
description: "Applies one linear step to a recording, its lead field, and its noise covariance, refusing pairs whose processing histories differ."
---

A recording is rarely modeled as it was acquired. It is referenced, projected, or whitened first, and the model of the recording has to change in the same way. Comparing an average-referenced recording with predictions for unreferenced electrodes, for instance, introduces an error that no choice of source currents removes.

## Transforming a measurement model

Let a linear step map $C$ channels to $K$ channels by $P \in \mathbb{R}^{C \times K}$. If $Y = JG + E$, where $G$ is the lead field in channel coordinates and the rows of $E$ have covariance $\Sigma$, then $YP = J(GP) + EP$, and the rows of $EP$ have covariance $P^{\mathsf T} \Sigma P$. The step thus acts on all three arrays,

$$(Y,\ G,\ \Sigma) \mapsto (YP,\ GP,\ P^{\mathsf T} \Sigma P).$$

`apply` computes this for any $P$, including a reference, a projection that removes an artifact, and a whitening map.

## Recording what was done

The recording and the geometry often come from different files, so a program cannot assume that the same steps were applied to both. Each thus has a history of its steps, with the latest first. A `Stage` identifies a step by a name and by a digest of the map that was used, so that two steps called "average" that were computed from different sets of electrodes have different digests. The caller supplies both strings, and the module does not compute the digest from the operator or check it against the operator.

A `Recording` holds the data $Y$ and a history, and a `Geometry` holds the lead field $G$, the covariance $\Sigma$ and a history. A `Measurement` is a pair of the two whose histories have been found to agree. Two histories agree when they have the same length and the same name and digest at each position. `pair` decides this with the structural equality that [`std.data`](https://quivers.dev/reference/stdlib/data/) derives for lists, given the comparison of two stages.

The family `Problem` has three constructors. This module returns `MismatchedHistory` and `MissingStageIdentity`, and `InvalidParameters` is the error that the other modules of the package, and the `eeg` and `meg` packages, return for an argument that they refuse.

`pair` returns the recording and the geometry together if their histories agree, and the error `MismatchedHistory` otherwise. `apply` first returns `MissingStageIdentity` if the name or the digest of the new stage is the empty string. It then makes the same check as `pair`, and on success it returns the three transformed arrays, with the new stage added at the front of both histories.

The type checker establishes that the operator maps the channel axis of the recording and of the geometry to one new axis. It does not establish that the operator is the map that the stage identifies.

```qvr
import std.data as D

export record Stage {name : String, digest : String}

export family Problem : Type deriving (Eq)
    constructor MismatchedHistory : Problem
    constructor MissingStageIdentity : Problem
    constructor InvalidParameters : Problem

export family Recording[Time : Nat, Channel : Nat] : Type = {data : Real[Fin Time, Fin Channel], history : D.List[Stage]}

export family Geometry[Source : Nat, Channel : Nat] : Type = {field : Real[Fin Source, Fin Channel], covariance : Real[Fin Channel, Fin Channel], history : D.List[Stage]}

export family Measurement[Time : Nat, Source : Nat, Channel : Nat] : Type = Recording[Time, Channel] * Geometry[Source, Channel]

define same_stage(a : Stage, b : Stage) : Bool !{} =
    return a.name == b.name && a.digest == b.digest

export define pair[Time : Nat, Source : Nat, Channel : Nat](
    recording : Recording[Time, Channel], geometry : Geometry[Source, Channel],
) : D.Result[Problem, Measurement[Time, Source, Channel]] !{} =
    let matched <- D.List.eq[Stage](same_stage, recording.history, geometry.history)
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

The difference of two channels takes the recording $(3, 5)$ to $-2$ and the lead field $(1, 2)$ to $-1$. With noise variances 2 and 5 and covariance 1, the variance of the difference is $2 + 5 - 2 \cdot 1 = 5$. The first test checks these three values exactly, and it also checks that `pair` refuses a geometry whose single stage has the same name and another digest.

The second test checks that `apply` refuses a stage with an empty name, an empty digest or both with `MissingStageIdentity`. A stage with no name, applied to a recording and a geometry whose histories differ, gives the same error, and so the identity of the stage is checked before the histories are compared.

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

define unnamed(name : String, digest : String) : Bool !{} =
    let stage : Stage = {name = name, digest = digest}
    let recording : Recording[1, 2] = {data = [[3.0, 5.0]], history = D.Nil}
    let geometry : Geometry[1, 2] = {field = [[1.0, 2.0]], covariance = [[2.0, 1.0], [1.0, 5.0]], history = D.Nil}
    let refused <- apply[1, 1, 2, 1](recording, geometry, stage, [[1.0], [-1.0]])
    case refused
        D.Err(MissingStageIdentity) =>
            return true
        _ =>
            return false

define unnamed_before_mismatch() : Bool !{} =
    let recording : Recording[1, 1] = {data = [[1.0]], history = D.Nil}
    let geometry : Geometry[1, 1] = {field = [[1.0]], covariance = [[1.0]], history = D.Cons({name = "average", digest = "electrodes"}, D.Nil)}
    let refused <- apply[1, 1, 1, 1](recording, geometry, {name = "", digest = "p"}, [[1.0]])
    case refused
        D.Err(MissingStageIdentity) =>
            return true
        _ =>
            return false

test "a stage without a name or a digest is refused before the histories are compared" [numbers=float64] =
    expect unnamed("", "first")
    expect unnamed("bipolar", "")
    expect unnamed("", "")
    expect unnamed_before_mismatch()
```

A history that extends another by one stage does not agree with it, though the stages they share are identical. The first test below checks that case and its converse, in which the two histories are equal.

Two stages applied in turn act as one stage whose operator is their product, since $(YP)Q = Y(PQ)$ and $Q^{\mathsf T} P^{\mathsf T} \Sigma P Q = (PQ)^{\mathsf T} \Sigma (PQ)$. The property checks this identity in floating point on 50 drawn assignments of the arrays. For the data and the lead field it allows a difference of $10^{-12}$ times a bound on the magnitude of the result, and for the covariance $10^{-12}$ times the square of that bound. These tolerances admit rounding, and they would not admit a missing or misplaced factor on arrays of ordinary size.

```qvr
define prefix_refused() : Bool !{} =
    let stage : Stage = {name = "average", digest = "electrodes"}
    let recording : Recording[1, 1] = {data = [[1.0]], history = D.Cons(stage, D.Cons(stage, D.Nil))}
    let geometry : Geometry[1, 1] = {field = [[1.0]], covariance = [[1.0]], history = D.Cons(stage, D.Nil)}
    let longer <- pair[1, 1, 1](recording, geometry)
    let matching : Geometry[1, 1] = {field = [[1.0]], covariance = [[1.0]], history = recording.history}
    let same <- pair[1, 1, 1](recording, matching)
    case (longer, same)
        (D.Err(MismatchedHistory), D.Ok(_)) =>
            return true
        _ =>
            return false

test "histories of different lengths do not agree" =
    expect prefix_refused()

define difference[Row : Nat, Column : Nat](a : Real[Fin Row, Fin Column], b : Real[Fin Row, Fin Column]) : Real !{} =
    return sum(sum(abs(a - b)))

define stages_compose(
    data : Real[Fin 1, Fin 2], field : Real[Fin 1, Fin 2], covariance : Real[Fin 2, Fin 2],
    first : Real[Fin 2, Fin 2], second : Real[Fin 2, Fin 1],
) : Bool !{} =
    let recording : Recording[1, 2] = {data = data, history = D.Nil}
    let geometry : Geometry[1, 2] = {field = field, covariance = covariance, history = D.Nil}
    let one : Stage = {name = "first", digest = "p"}
    let two : Stage = {name = "second", digest = "q"}
    let both : Stage = {name = "product", digest = "pq"}
    let once <- apply[1, 1, 2, 2](recording, geometry, one, first)
    let direct <- apply[1, 1, 2, 1](recording, geometry, both, matmul(first, second))
    case (once, direct)
        (D.Ok((r1, g1)), D.Ok((r, g))) =>
            let twice <- apply[1, 1, 2, 1](r1, g1, two, second)
            case twice
                D.Ok((r2, g2)) =>
                    let data_gap <- difference[1, 1](r2.data, r.data)
                    let field_gap <- difference[1, 1](g2.field, g.field)
                    let covariance_gap <- difference[1, 1](g2.covariance, g.covariance)
                    let scale = 1.0 + sum(sum(abs(data))) + sum(sum(abs(field))) + sum(sum(abs(covariance)))
                    let size = scale * (1.0 + sum(sum(abs(first)))) * (1.0 + sum(sum(abs(second))))
                    return data_gap <= 1e-12 * size && field_gap <= 1e-12 * size && covariance_gap <= 1e-12 * size * size
                D.Err(_) =>
                    return false
        _ =>
            return false

property "two stages applied in turn act as their product" [numbers=float64, cases=50, seed=3] forall (data : Real[Fin 1, Fin 2], field : Real[Fin 1, Fin 2], covariance : Real[Fin 2, Fin 2], first : Real[Fin 2, Fin 2], second : Real[Fin 2, Fin 1]) =
    expect stages_compose(data, field, covariance, first, second)
```
