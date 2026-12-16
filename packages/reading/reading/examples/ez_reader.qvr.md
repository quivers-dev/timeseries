# Serial lexical processing in E-Z Reader

E-Z Reader distinguishes the familiarity check (L1) from lexical access
(L2). Completing L1 starts a labile saccade program (M1) toward the next
word. Completing L2 starts postlexical integration (I) and the attention
shift (A) toward the next word. These processes can overlap. A new target
can replace the labile program. Once that program enters M2, its target
survives later changes in lexical or integration state. A sufficiently
fast L1 on the next word can thus cancel the command to fixate it.
[Reichle, Warren, and McConnell (2009, pp. 3–9)](https://doi.org/10.3758/PBR.16.1.1)

Run the five event fixtures from the workspace root with `qvr test --root packages/reading packages/reading/reading/examples/ez_reader.qvr.md`.

## Model and inputs

Give the simulator the words of one line in reading order, including their
centers and letter coordinates in character spaces. Frequencies enter as
natural logs of occurrences per million. All times are in milliseconds.
With available predictability $p$, the unmodulated L1 mean is
$\alpha_1-\alpha_2\log f-\alpha_3p$. A word guessed with probability $p$
has zero L1 duration. Otherwise the mean is multiplied by $\varepsilon$
raised to the mean absolute distance of the word's letters from the gaze.
The L2 mean uses the unmodulated expression times $\Delta$, including when
L1 was guessed. Each stage reads predictability at its own onset. An
unfinished integration sets it to zero. A positive stage mean $m$ uses a
gamma draw with shape $1/0.22^2$ and rate $1/(m\cdot0.22^2)$.

`default_params` uses the version 10 lexical and motor settings reported
on p. 9. Each word has its own integration mean, rapid-failure probability,
and probability of targeting the source of failure. To use the baseline
integration condition, set these to 25 ms, zero, and one, respectively.

```qvr
import std.data as D
import std.math as M

instance random : Random

record Word {center : Real, letters : D.List[Real], log_frequency : Real, predictability : Real, integration_mean : Real, rapid_failure : Real, return_to_source : Real}

record Params {alpha1 : Real, alpha2 : Real, alpha3 : Real, acuity : Real, delta : Real, visual_delay : Real, attention_mean : Real, labile_mean : Real, committed_mean : Real, flight_time : Real, regression_delay : Real, preferred_length : Real, bias_intercept : Real, bias_divisor : Real, error_intercept : Real, error_slope : Real, refixation_slope : Real}

define default_params() : Params !{} =
    return {alpha1 = 98.0, alpha2 = 2.0, alpha3 = 27.0, acuity = 1.15, delta = 0.25, visual_delay = 50.0, attention_mean = 50.0, labile_mean = 125.0, committed_mean = 25.0, flight_time = 25.0, regression_delay = 30.0, preferred_length = 7.0, bias_intercept = 7.3, bias_divisor = 3.0, error_intercept = 0.5, error_slope = 0.15, refixation_slope = 0.05}

record Fixation {word : Int, location : Real, onset : Real, duration : Real}

family Status : Type
    constructor Completed : Status
    constructor EventLimit : Status
    constructor InvalidInput : Status

record Scanpath {fixations : D.List[Fixation], end_time : Real, status : Status}

define gamma_shape() : Real !{} =
    return 1.0 / (0.22 * 0.22)

define lexical_mean(p : Params, frequency : Real, predicted : Real) : Real !{} =
    return p.alpha1 - p.alpha2 * frequency - p.alpha3 * predicted

define disparity(letters : D.List[Real], gaze : Real) : Real !{} =
    case letters
        D.Nil =>
            return 0.0
        D.Cons(x, rest) =>
            let tail <- disparity(rest, gaze)
            return abs(x - gaze) + tail

define familiarity_mean(p : Params, word : Word, gaze : Real, predicted : Real) : Real !{} =
    let count <- D.length[Real](word.letters)
    let distance <- disparity(word.letters, gaze)
    let mean <- lexical_mean(p, word.log_frequency, predicted)
    return mean * pow(p.acuity, distance / real(count))

define access_mean(p : Params, word : Word, predicted : Real) : Real !{} =
    let mean <- lexical_mean(p, word.log_frequency, predicted)
    return p.delta * mean

define landing(p : Params, launch : Real, center : Real, dwell : Real, noise : Real) : Real !{} =
    let signed_length = center - launch
    let size = abs(signed_length)
    let direction = select(signed_length < 0.0, -1.0, 1.0)
    let bias = (p.preferred_length - size) * (p.bias_intercept - log(dwell)) / p.bias_divisor
    let error = noise * (p.error_intercept + p.error_slope * size)
    return center + direction * bias + error
```

## Competing events

When word $n$ fails to integrate, attention and the labile saccade program
turn back toward $n$ or $n-1$. The failure can occur at the end of I, or
when L2 of $n+1$ finishes before I of $n$. A committed target still
launches. Regression commands to earlier words add the regression delay
to M1. The corrective refixation decision occurs at landing, with
probability proportional to the new gaze's distance from the center of
its word. Its command competes with lexical commands for M1. Equations
(4)–(6) give the systematic and random motor errors. The implementation
uses their length dependence in both directions and applies systematic
error along the intended movement. [Reichle, Warren, and McConnell (2009, pp. 4–9)](https://doi.org/10.3758/PBR.16.1.1)

The simulator uses the gaze at L1 onset to set the acuity multiplier. It
starts with the visual delay and keeps that multiplier through any eye
movement during the stage. Each landing is assigned to its nearest word
center. A completed M1 waits while another command is committed or in
flight. Ties process a committed launch or landing before a new M1,
then integration before a lexical completion. A rapid failure can occur
once on the first traversal of a word. During repair, an attempted
integration can still stall. Completion occurs at integration of the last
word, and the event limit gives an explicit incomplete trace if reached.
Fixation durations exclude flight time. The motor bias uses a 1 ms lower bound on the launch-site dwell time.

```qvr
record Timer {word : Int, deadline : Real}
record Flight {active : Bool, destination : Real, deadline : Real}

family Phase : Type
    constructor Attention : Phase
    constructor Familiarity : Phase
    constructor Access : Phase

record State {time : Real, gaze : Real, viewed : Int, onset : Real, phase : Phase, lexical : Timer, integration : Timer, labile : Timer, committed : Timer, flight : Flight, repairing_through : Int, finished : Bool, recorded : D.List[Fixation]}

record Noise {lexical : Real, integration : Real, motor : Real, choice : Real, failure : Real, landing : Real}

define draw_noise() : Noise !{random} =
    let shape <- gamma_shape()
    let lexical <- perform random.sample[Real](site("ez.lexical"), Gamma(concentration=shape, rate=shape))
    let integration <- perform random.sample[Real](site("ez.integration"), Gamma(concentration=shape, rate=shape))
    let motor <- perform random.sample[Real](site("ez.motor"), Gamma(concentration=shape, rate=shape))
    let choice <- perform random.sample[Real](site("ez.choice"), Uniform(low=0.0, high=1.0))
    let failure <- perform random.sample[Real](site("ez.failure"), Uniform(low=0.0, high=1.0))
    let landing <- perform random.sample[Real](site("ez.landing"), Normal(loc=0.0, scale=1.0))
    return {lexical = lexical, integration = integration, motor = motor, choice = choice, failure = failure, landing = landing}

define timer(word : Int, deadline : Real) : Timer !{} =
    return {word = word, deadline = deadline}

define idle() : Timer !{} =
    let infinity <- M.inf()
    return {word = -1, deadline = infinity}

define initial(p : Params, gaze : Real, viewed : Int) : State !{} =
    let off <- idle()
    let lexical <- timer(0, p.visual_delay)
    let flight : Flight = {active = false, destination = gaze, deadline = off.deadline}
    return {time = 0.0, gaze = gaze, viewed = viewed, onset = 0.0, phase = Attention, lexical = lexical, integration = off, labile = off, committed = off, flight = flight, repairing_through = -1, finished = false, recorded = D.Nil}

define record_fixation(s : State) : D.List[Fixation] !{} =
    let fix : Fixation = {word = s.viewed, location = s.gaze, onset = s.onset, duration = s.time - s.onset}
    return D.Cons(fix, s.recorded)

define closest(words : D.List[Word], gaze : Real, ordinal : Int, best : Int, distance : Real) : Int !{} =
    case words
        D.Nil =>
            return best
        D.Cons(word, rest) =>
            let gap = abs(word.center - gaze)
            let upcoming = ordinal + 1
            let nearest = min(gap, distance)
            let winner = select(gap < distance, ordinal, best)
            closest(rest, gaze, upcoming, winner, nearest)

define start_motor(p : Params, s : State, target : Int, multiplier : Real) : Timer !{} =
    let extra = select(target < s.viewed, p.regression_delay, 0.0)
    return {word = target, deadline = s.time + p.labile_mean * multiplier + extra}

define recover(
    p : Params, s : State, failed : Word, ordinal : Int, draws : Noise,
) : State !{} =
    let target = select(draws.choice < failed.return_to_source || ordinal == 0, ordinal, ordinal - 1)
    let off <- idle()
    let lexical <- timer(target, s.time + p.attention_mean * draws.lexical)
    let labile <- start_motor(p, s, target, draws.motor)
    return ((((((s \ phase) \ lexical) \ labile) \ integration) \ repairing_through) ++ {phase = Attention, lexical = lexical, labile = labile, integration = off, repairing_through = max(ordinal, s.repairing_through)})

define lexical_event(
    p : Params, words : D.List[Word], count : Int, s : State, draws : Noise,
) : State !{} =
    let entry <- D.nth[Word](words, s.lexical.word)
    case entry
        D.None =>
            return s
        D.Some(word) =>
            let ordinal = s.lexical.word
            let upcoming = ordinal + 1
            let predicted = select(s.integration.word < 0, word.predictability, 0.0)
            case s.phase
                Attention =>
                    let mean <- familiarity_mean(p, word, s.gaze, predicted)
                    let duration = select(draws.choice < predicted, 0.0, mean * draws.lexical)
                    let lexical <- timer(ordinal, s.time + duration)
                    return (((s \ phase) \ lexical) ++ {phase = Familiarity, lexical = lexical})
                Familiarity =>
                    let mean <- access_mean(p, word, predicted)
                    let lexical <- timer(ordinal, s.time + mean * draws.lexical)
                    if upcoming < count then
                        let labile <- start_motor(p, s, upcoming, draws.motor)
                        return ((((s \ phase) \ lexical) \ labile) ++ {phase = Access, lexical = lexical, labile = labile})
                    else
                        return (((s \ phase) \ lexical) ++ {phase = Access, lexical = lexical})
                Access =>
                    let previous <- D.nth[Word](words, s.integration.word)
                    case previous
                        D.Some(failed) =>
                            recover(p, s, failed, s.integration.word, draws)
                        D.None =>
                            let integration <- timer(ordinal, s.time + word.integration_mean * draws.integration)
                            if upcoming < count then
                                let lexical <- timer(upcoming, s.time + p.attention_mean * draws.lexical)
                                return ((((s \ phase) \ lexical) \ integration) ++ {phase = Attention, lexical = lexical, integration = integration})
                            else
                                let off <- idle()
                                return (((s \ lexical) \ integration) ++ {lexical = off, integration = integration})

define integration_event(
    p : Params, words : D.List[Word], count : Int, s : State, draws : Noise,
) : State !{} =
    let ordinal = s.integration.word
    let entry <- D.nth[Word](words, ordinal)
    case entry
        D.None =>
            return s
        D.Some(word) =>
            if ordinal > s.repairing_through && draws.failure < word.rapid_failure then
                let result <- recover(p, s, word, ordinal, draws)
                return result
            else
                let off <- idle()
                return (((s \ integration) \ finished) ++ {integration = off, finished = ordinal + 1 == count})

define launch_event(p : Params, words : D.List[Word], s : State, draws : Noise) : State !{} =
    let target <- D.nth[Word](words, s.committed.word)
    case target
        D.None =>
            return s
        D.Some(word) =>
            let off <- idle()
            let landing_point <- landing(p, s.gaze, word.center, max(1.0, s.time - s.onset), draws.landing)
            let recorded <- record_fixation(s)
            return ((((s \ committed) \ recorded) \ flight) ++ {committed = off, recorded = recorded, flight = {active = true, destination = landing_point, deadline = s.time + p.flight_time}})

define landing_event(p : Params, words : D.List[Word], s : State, draws : Noise) : State !{} =
    let off <- idle()
    let gaze = s.flight.destination
    let viewed <- closest(words, gaze, 0, 0, off.deadline)
    let now = (((((s \ gaze) \ viewed) \ onset) \ flight) ++ {gaze = gaze, viewed = viewed, onset = s.time, flight = {active = false, destination = gaze, deadline = off.deadline}})
    let actual <- D.nth[Word](words, viewed)
    case actual
        D.None =>
            return now
        D.Some(word) =>
            let chance = min(1.0, abs(word.center - gaze) * p.refixation_slope)
            if draws.choice < chance then
                let labile <- start_motor(p, now, viewed, draws.motor)
                return ((now \ labile) ++ {labile = labile})
            else
                return now

define next_event(p : Params, words : D.List[Word], count : Int, s : State, draws : Noise) : State !{} =
    let integration = s.integration.deadline
    let lexical = s.lexical.deadline
    let launch = s.committed.deadline
    let landing_time = s.flight.deadline
    let labile = max(s.labile.deadline, s.time)
    let motor_free = s.committed.word < 0 && not s.flight.active
    let next_motor = min(launch, landing_time)
    let next_language = min(integration, lexical)
    if next_motor <= next_language then
        if launch <= landing_time then
            let result <- launch_event(p, words, ((s \ time) ++ {time = launch}), draws)
            return result
        else
            let result <- landing_event(p, words, ((s \ time) ++ {time = landing_time}), draws)
            return result
    else
        if motor_free && labile <= next_language then
            let off <- idle()
            let committed <- timer(s.labile.word, labile + p.committed_mean * draws.motor)
            return ((((s \ time) \ labile) \ committed) ++ {time = labile, labile = off, committed = committed})
        else
            if integration <= lexical then
                let result <- integration_event(p, words, count, ((s \ time) ++ {time = integration}), draws)
                return result
            else
                lexical_event(p, words, count, ((s \ time) ++ {time = lexical}), draws)
```

## Running a scanpath

The simulator takes a nonempty list of words, an initial gaze, and an event
budget. It emits fixations in time order and distinguishes exhausted
budgets from invalid input. The event-limit trace contains the fixations
whose departure was observed before the budget ran out. The simulator
uses the Quivers random effect and can be called within a sampling program.

```qvr
define finite_letters(letters : D.List[Real]) : Bool !{} =
    case letters
        D.Nil =>
            return true
        D.Cons(letter, rest) =>
            let valid <- M.finite(letter)
            if valid then
                let result <- finite_letters(rest)
                return result
            else
                return false

define valid_words(p : Params, words : D.List[Word]) : Bool !{} =
    case words
        D.Nil =>
            return true
        D.Cons(word, rest) =>
            let finite <- M.finite(word.center + word.log_frequency + word.integration_mean)
            let letters <- D.length[Real](word.letters)
            let valid_letters <- finite_letters(word.letters)
            let mean <- lexical_mean(p, word.log_frequency, word.predictability)
            let valid = finite && letters > 0 && valid_letters && mean > 0.0 && word.integration_mean > 0.0 && word.predictability >= 0.0 && word.predictability <= 1.0 && word.rapid_failure >= 0.0 && word.rapid_failure <= 1.0 && word.return_to_source >= 0.0 && word.return_to_source <= 1.0
            if valid then
                let result <- valid_words(p, rest)
                return result
            else
                return false

define valid_params(p : Params) : Bool !{} =
    let finite <- M.finite(p.alpha1 + p.alpha2 + p.alpha3 + p.acuity + p.delta + p.visual_delay + p.attention_mean + p.labile_mean + p.committed_mean + p.flight_time + p.regression_delay + p.preferred_length + p.bias_intercept + p.bias_divisor + p.error_intercept + p.error_slope + p.refixation_slope)
    return finite && p.alpha1 > 0.0 && p.alpha2 >= 0.0 && p.alpha3 >= 0.0 && p.acuity >= 1.0 && p.delta > 0.0 && p.visual_delay >= 0.0 && p.attention_mean > 0.0 && p.labile_mean > 0.0 && p.committed_mean > 0.0 && p.flight_time > 0.0 && p.regression_delay >= 0.0 && p.preferred_length >= 0.0 && p.bias_divisor > 0.0 && p.error_intercept >= 0.0 && p.error_slope >= 0.0 && p.refixation_slope >= 0.0

define finish(s : State) : Scanpath !{} =
    if s.finished then
        let rear <- completed_fixations(s)
        let fixations <- D.reverse[Fixation](rear)
        return {fixations = fixations, end_time = s.time, status = Completed}
    else
        let fixations <- D.reverse[Fixation](s.recorded)
        return {fixations = fixations, end_time = s.time, status = EventLimit}
where
    define completed_fixations(state : State) : D.List[Fixation] !{} =
        if state.flight.active then
            return state.recorded
        else
            record_fixation(state)

define advance(p : Params, words : D.List[Word], count : Int, s : State, events : Int) : Scanpath !{random} =
    if s.finished || events == 0 then
        let result <- finish(s)
        return result
    else
        let packet <- draw_noise()
        let next <- next_event(p, words, count, s, packet)
        let remaining = events - 1
        advance(p, words, count, next, remaining)

define simulate(p : Params, words : D.List[Word], initial_gaze : Real, events : Int) : Scanpath !{random} =
    let count <- D.length[Word](words)
    let params_ok <- valid_params(p)
    let words_ok <- valid_words(p, words)
    let gaze_ok <- M.finite(initial_gaze)
    if events < 0 || count == 0 || not params_ok || not words_ok || not gaze_ok then
        return {fixations = D.Nil, end_time = 0.0, status = InvalidInput}
    else
        let off <- idle()
        let viewed <- closest(words, initial_gaze, 0, 0, off.deadline)
        let s <- initial(p, initial_gaze, viewed)
        advance(p, words, count, s, events)
```

## Reading and recording the scanpath

Given a mapping from word ordinals to analysis regions, project each
fixation to its region and duration and keep the list in order.
[`reading.fixations`](../fixations.qvr.md) uses this projection for fixation
measures and regressions. Annotation by consecutive region visits describes
the observed path. The path gives landing positions but does not identify
which command or cancellation produced them.

To keep the gaze and timing data, put each positive dwell in a
`timecourse.Timed.Held` interval from onset to onset plus duration, with the
whole fixation as its payload. Its metric clock has 0.001 seconds per unit.
Use a point event to retain a fixation whose recorded duration is zero, and
keep `end_time` and `status` with the stream. A run stopped at its event limit
may omit a dwell that was still in progress. When a recorded dwell ends at
the run cutoff, a model of time to the next launch can treat its duration as
a lower bound. The fixation list also leaves out the logits and latency law
that [`reading.sequences`](../sequences.qvr.md) takes to score a choice and
its duration.

## Closed-form event fixtures

A word at gaze with one letter and zero log frequency and predictability
has a 98 ms L1 mean and a 24.5 ms L2 mean. For an advance with the gamma
multipliers held at one, the first launch occurs at 298 ms. The next
fixation begins at 323 ms. The early-failure fixture replaces the labile
command. The late-failure fixture keeps the committed command in place
and starts a separate regression.

```qvr
define fixture_word(center : Real, predicted : Real, failure : Real) : Word !{} =
    return {center = center, letters = D.Cons(center, D.Nil), log_frequency = 0.0, predictability = predicted, integration_mean = 25.0, rapid_failure = failure, return_to_source = 1.0}

define unit_draws() : Noise !{} =
    return {lexical = 1.0, integration = 1.0, motor = 1.0, choice = 0.5, failure = 0.5, landing = 0.0}

define lexical_fixture() : Bool !{} =
    let p <- default_params()
    let w <- fixture_word(0.0, 0.0, 0.0)
    let centered <- familiarity_mean(p, w, 0.0, 0.0)
    let eccentric <- familiarity_mean(p, w, 2.0, 0.0)
    let access <- access_mean(p, w, 0.0)
    let shape <- gamma_shape()
    let hit <- landing(p, 0.0, 7.0, 298.0, 0.0)
    return centered == 98.0 && abs(eccentric - 129.605) < 1e-10 && access == 24.5 && abs(shape * 0.22 * 0.22 - 1.0) < 1e-12 && hit == 7.0

define fixed_noise(p : Params, words : D.List[Word], count : Int, s : State, draws : Noise, budget : Int) : Scanpath !{} =
    if budget == 0 || s.finished then
        let result <- finish(s)
        return result
    else
        let next <- next_event(p, words, count, s, draws)
        let remaining = budget - 1
        fixed_noise(p, words, count, next, draws, remaining)

define default_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let path <- fixed_noise(p, words, 2, s, draws, 40)
    case (path.status, path.fixations)
        (Completed, D.Cons(a, D.Cons(b, D.Nil))) =>
            return a.word == 0 && a.onset == 0.0 && a.duration == 298.0 && b.word == 1 && b.onset == 323.0 && b.location == 7.0 && b.duration > 0.0
        _ =>
            return false

define failure_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 1.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let lexical <- timer(1, 222.5)
    let integration <- timer(0, 197.5)
    let labile <- timer(1, 273.0)
    let early <- next_event(p, words, 2, (((((s \ time) \ lexical) \ integration) \ labile) ++ {time = 172.5, lexical = lexical, integration = integration, labile = labile}), draws)
    let off <- idle()
    let committed <- timer(1, 298.0)
    let late_integration <- timer(0, 290.0)
    let late_lexical <- timer(1, 300.0)
    let late <- next_event(p, words, 2, ((((((s \ time) \ lexical) \ integration) \ labile) \ committed) ++ {time = 273.0, lexical = late_lexical, integration = late_integration, labile = off, committed = committed}), draws)
    return early.time == 197.5 && early.labile.word == 0 && early.labile.deadline == 322.5 && early.lexical.word == 0 && early.committed.word == -1 && late.time == 290.0 && late.labile.word == 0 && late.committed.word == 1 && late.committed.deadline == 298.0 && late.lexical.word == 0

define skip_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 1.0, 0.0)
    let third <- fixture_word(14.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Cons(third, D.Nil)))
    let draws <- unit_draws()
    let s <- initial(p, 0.0, 0)
    let lexical <- timer(1, 222.5)
    let labile <- timer(1, 273.0)
    let arriving = (((s \ time) \ lexical) \ labile) ++ {time = 197.5, lexical = lexical, labile = labile}
    let guessed <- next_event(p, words, 3, arriving, draws)
    let skipped <- next_event(p, words, 3, guessed, draws)
    let integration <- timer(0, 240.0)
    let blocked = (arriving \ integration) ++ {integration = integration}
    let unguessed <- next_event(p, words, 3, blocked, draws)
    return guessed.lexical.deadline == 222.5 && skipped.labile.word == 2 && skipped.time == 222.5 && unguessed.lexical.deadline > 240.0

define stalled_fixture() : Bool !{} =
    let p <- default_params()
    let first <- fixture_word(0.0, 0.0, 0.0)
    let second <- fixture_word(7.0, 0.0, 0.0)
    let words = D.Cons(first, D.Cons(second, D.Nil))
    let draws <- unit_draws()
    let s <- initial(p, 7.0, 1)
    let lexical <- timer(1, 230.0)
    let integration <- timer(0, 240.0)
    let waiting = (((s \ phase) \ lexical) \ integration) ++ {phase = Access, lexical = lexical, integration = integration}
    let regressed <- next_event(p, words, 2, waiting, draws)
    return regressed.time == 230.0 && regressed.lexical.word == 0 && regressed.integration.word == -1 && regressed.labile.deadline == 385.0

test "lexical stages use different acuity terms and gamma scaling" [numbers=float64] =
    expect lexical_fixture()

test "independent lexical and motor clocks produce the expected two fixations" [numbers=float64] =
    expect default_fixture()

test "integration failure cancels a labile command and preserves a committed command" [numbers=float64] =
    expect failure_fixture()

test "integration gates the prediction that permits a labile skip" [numbers=float64] =
    expect skip_fixture()

test "a successor identified before integration initiates a regression" [numbers=float64] =
    expect stalled_fixture()
```
