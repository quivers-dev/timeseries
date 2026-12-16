# Clock domains and runs

A *clock domain* is the nominal type of a time base. A *run* identifies one use of that base. For instance, one acquisition device can use the same domain across sessions while each session and run has a different origin. A clock stores the domain tag, run, and name. A metric clock also stores its strictly positive unit in seconds. An ordinal clock gives only an order, and a `Tick[V]` is an integer position in its domain `V`.

To define a domain, declare a family with one nullary constructor. The metric clock constructor checks its unit. Clock maps, finite grids, and synchronization fits are defined in the sibling modules.

```qvr
import std.data as D
import std.math as Math

export index Scale = Metric | Ordinal

export record Run {session : String, run : String}

export family Clock[C : Type](k : Scale) : Type
    constructor MetricClock : C * Run * String * Real -> Clock[C](Metric)
    constructor OrdinalClock : C * Run * String -> Clock[C](Ordinal)

export family Tick[V : Type] : Type deriving (Eq)
    constructor Tick : Int -> Tick[V]

export family Problem : Type deriving (Eq)
    constructor InvalidTime : Problem
    constructor WrongRun : Problem
    constructor InvalidClockMap : Problem
    constructor UnitMismatch : Problem
    constructor NonIncreasingKnots : Problem
    constructor TooFewPairs : Problem
    constructor OffGrid : Problem
    constructor NotSubclock : Problem
    constructor UnknownTick : Problem

export define finite(x : Real) : Bool !{} =
    let inf <- Math.inf()
    return -inf < x && x < inf

export define metric[C : Type](tag : C, run : Run, name : String, seconds : Real) : D.Result[Problem, Clock[C](Metric)] !{} =
    let valid <- finite(seconds)
    if valid && seconds > 0.0 then
        return D.Ok(MetricClock(tag, run, name, seconds))
    else
        return D.Err(InvalidTime)

export define run_of[C : Type, k : Scale](clock : Clock[C](k)) : Run !{} =
    case clock
        MetricClock(_, run, _, _) =>
            return run
        OrdinalClock(_, run, _) =>
            return run

export define name_of[C : Type, k : Scale](clock : Clock[C](k)) : String !{} =
    case clock
        MetricClock(_, _, name, _) =>
            return name
        OrdinalClock(_, _, name) =>
            return name

export define seconds_per_unit[C : Type](clock : Clock[C](Metric)) : Real !{} =
    case clock
        MetricClock(_, _, _, seconds) =>
            return seconds

export define tick_index[V : Type](tick : Tick[V]) : Int !{} =
    case tick
        Tick(index) =>
            return index

export define same_run[C : Type, E : Type, k : Scale, l : Scale](a : Clock[C](k), b : Clock[E](l)) : Bool !{} =
    let first <- run_of[C, k](a)
    let second <- run_of[E, l](b)
    return first.session == second.session && first.run == second.run

export define same_metric[C : Type](a : Clock[C](Metric), b : Clock[C](Metric)) : Bool !{} =
    let run <- same_run[C, C, Metric, Metric](a, b)
    let first <- seconds_per_unit[C](a)
    let second <- seconds_per_unit[C](b)
    return run && first == second

family Acquisition : Type
    constructor Acquisition : Acquisition

family Presentation : Type
    constructor Presentation : Presentation

define clock_checks() : Bool !{} =
    let run : Run = {session = "session", run = "run-1"}
    let other : Run = {session = "session", run = "run-2"}
    let good <- metric[Acquisition](Acquisition, run, "receiver", 1.0)
    let invalid <- metric[Acquisition](Acquisition, run, "receiver", -1.0)
    case (good, invalid)
        (D.Ok(clock), D.Err(InvalidTime)) =>
            let elsewhere = MetricClock(Acquisition, other, "receiver", 1.0)
            let presentation = OrdinalClock(Presentation, run, "presentation")
            let matches <- same_run[Acquisition, Presentation, Metric, Ordinal](clock, presentation)
            let crosses <- same_metric[Acquisition](clock, elsewhere)
            let name <- name_of[Acquisition, Metric](clock)
            return matches && not crosses && name == "receiver"
        _ =>
            return false

test "clock units and run identity are checked" [numbers=float64] =
    expect clock_checks()
```
