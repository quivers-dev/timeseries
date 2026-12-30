"""Check that the type checker keeps the times of two clocks apart.

`clocks.timelines` seals the result of `MetricTimes`, so a time of one clock is
not a time of another and a time cannot be built from a bare reading. A module
that breaks either rule does not check, so no test inside a module can state
the rule. Each case here adds one definition to the same pair of clocks,
checks the module, and requires the code of the refusal; the first case adds a
definition that keeps both rules and requires no error.
"""

from pathlib import Path

from quivers.cli import check_file

SOURCE = Path(__file__).resolve().parents[1] / "src"

CLOCKS = """import clocks as C
import clocks.timelines as L
import std.data as D

family Presentation : Type
    constructor Presentation : Presentation

family Receiver : Type
    constructor Receiver : Receiver

define session() : C.Run !{} =
    let run : C.Run = {session = "session", run = "run-1"}
    return run

module Shown : L.MetricRun
    export family Domain : Type = Presentation
    export define clock() : C.Clock[Presentation](C.Metric) !{} =
        let run <- session()
        return C.MetricClock(Presentation, run, "presentation", 1.0)

module Received : L.MetricRun
    export family Domain : Type = Receiver
    export define clock() : C.Clock[Receiver](C.Metric) !{} =
        let run <- session()
        return C.MetricClock(Receiver, run, "receiver", 0.001)

module Seconds = L.MetricTimes(Shown)
module Milliseconds = L.MetricTimes(Received)

"""

SAME_CLOCK = """define ordered(s : Milliseconds.Time, t : Milliseconds.Time) : Bool !{} =
    Milliseconds.before(s, t)

define made() : D.Result[C.Problem, Seconds.Time] !{} =
    Seconds.at(1.0)
"""

TWO_CLOCKS = """define ordered(s : Seconds.Time, t : Milliseconds.Time) : Bool !{} =
    Milliseconds.before(s, t)
"""

BARE_READING = """define made() : Seconds.Time !{} =
    return Seconds.At(1.0)
"""


def refusals(directory: Path, definition: str) -> list[tuple[str, str]]:
    """Check the two clocks with one more definition and return its errors.

    Parameters
    ----------
    directory : Path
        A directory for the module.
    definition : str
        The definition to add to `CLOCKS`.

    Returns
    -------
    list[tuple[str, str]]
        The code and the message of each error, empty if the module checks.
    """
    module = directory / "client.qvr"
    module.write_text(CLOCKS + definition)
    diagnostics = check_file(module, roots=(SOURCE, directory))
    return [(found.code, found.message) for found in diagnostics if found.severity == "error"]


def test_times_of_one_clock_are_accepted(tmp_path: Path) -> None:
    """A module that orders the times of one clock and makes them with `at` checks."""
    assert refusals(tmp_path, SAME_CLOCK) == []


def test_a_time_of_another_clock_is_refused(tmp_path: Path) -> None:
    """A time of `Seconds` is not a time of `Milliseconds`."""
    found = refusals(tmp_path, TWO_CLOCKS)
    assert [code for code, _ in found] == ["qiec-call"], found
    assert "expected Milliseconds.Time, got Seconds.Time" in found[0][1]


def test_the_constructor_of_a_sealed_time_is_refused(tmp_path: Path) -> None:
    """`At` is not visible outside `MetricTimes`."""
    found = refusals(tmp_path, BARE_READING)
    assert [code for code, _ in found] == ["name-unknown"], found
    assert "Seconds exports no 'At'" in found[0][1]
