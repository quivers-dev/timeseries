# Independent latency races

Independent continuous clocks with finish times $T_0,\ldots,T_{k-1}$
give the joint density of a winning clock $i$ and its finish time $t$.
The density is $f_i(t)\prod_{j\ne i}S_j(t)$, where $S_j$ is the
survival probability of clock $j$. If the recording gives only a
deadline $d$ at which no clock has finished, its probability is
$\prod_j S_j(d)$. These formulas assume the clocks are continuous,
so ties have probability zero. The sampling laws can differ across
clocks. For instance, a race can pair an accumulator governed by a
first-passage law with an independent lapse clock.

`Finish` uses the zero-based position of the winning clock.
`Deadline` records that every clock was still running at the stated
time. An empty race has no alternatives, and a nonpositive time or
an index outside the race is an invalid observation.

```qvr
import chronometry as C
import observation as O
import std.data as D
import std.math as M

export family Record : Type
    constructor Finish : Int * Real -> Record
    constructor Deadline : Real -> Record

export define score(
    laws : D.List[Sampleable[Real]], observation : Record,
) : D.Result[O.Problem, Real] !{} =
    case laws
        D.Nil =>
            return D.Err(O.NoAlternatives)
        D.Cons(_, _) =>
            case observation
                Deadline(time) =>
                    let valid <- C.positive(time)
                    if valid then
                        let upper <- M.inf()
                        score_clocks(laws, time, upper, D.None, 0.0)
                    else
                        return D.Err(O.InvalidObservation)
                Finish(index, time) =>
                    let valid <- C.positive(time)
                    if valid && index >= 0 then
                        let upper <- M.inf()
                        score_clocks(laws, time, upper, D.Some(index), 0.0)
                    else
                        return D.Err(O.InvalidObservation)

define score_clocks(
    laws : D.List[Sampleable[Real]], time : Real, upper : Real,
    winner : D.Option[Int], total : Real,
) : D.Result[O.Problem, Real] !{} =
    case (laws, winner)
        (D.Nil, D.None) =>
            return D.Ok(total)
        (D.Nil, D.Some(_)) =>
            return D.Err(O.InvalidObservation)
        (D.Cons(law, rest), D.None) =>
            let survival = log_mass(Restrict(base=law, low=time, high=upper))
            score_clocks(rest, time, upper, D.None, total + weight_value(survival))
        (D.Cons(law, rest), D.Some(index)) =>
            if index == 0 then
                let density = log_prob(law, time)
                score_clocks(rest, time, upper, D.None, total + weight_value(density))
            else
                let survival = log_mass(Restrict(base=law, low=time, high=upper))
                score_clocks(rest, time, upper, D.Some(index - 1), total + weight_value(survival))
```

Two clocks with exponential rates $2$ and $3$ have joint log densities
$\log 2-5t$ and $\log 3-5t$ for the two winners. A deadline at the same
time contributes $-5t$.

```qvr
define exponential_scores() : Bool !{} =
    let laws : D.List[Sampleable[Real]] = D.Cons(Exponential(rate=2.0), D.Cons(Exponential(rate=3.0), D.Nil))
    let first <- score(laws, Finish(0, 0.7))
    let second <- score(laws, Finish(1, 0.7))
    let censor <- score(laws, Deadline(0.7))
    let absent <- score(laws, Finish(2, 0.7))
    case (first, second, censor, absent)
        (D.Ok(a), D.Ok(b), D.Ok(c), D.Err(O.InvalidObservation)) =>
            return abs(a - (log(2.0) - 3.5)) < 1e-12 && abs(b - (log(3.0) - 3.5)) < 1e-12 && abs(c + 3.5) < 1e-12
        _ =>
            return false

test "the joint finish and deadline scores retain every clock's contribution" [numbers=float64] =
    expect exponential_scores()
```
