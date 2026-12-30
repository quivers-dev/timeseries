"""Check the axis order of the path that `simulate` returns.

`simulate` of `fmri.vascular.interfaces` declares its path as
``Real[Fin m, M.Component]``. The tests of that module read a path by time and
sum over the components by name, and so they would pass under either order of
the stored axes. This check reads the raw value of the path by position. Its
model has two components that solve

    n' = u - n,    v' = n - v,    n(0) = v(0) = 0,

and so n(t) = u (1 - exp(-t)) and v(t) = u (1 - exp(-t) - t exp(-t)). With two
times the raw value is square, and only its entries tell the two orders apart.
"""

from math import exp
from pathlib import Path

import pytest
import torch
from quivers.dsl import loads
from quivers.packages.manifest import find_workspace_root, read_manifest, read_workspace_manifest
from quivers.qiec import invoke_entry
from quivers.qiec.numbers import NumberDomain

_DRIVE = 0.5

_ENTRIES = """
import fmri.vascular.interfaces as V
import std.data as D
import std.math as Math

module Chain : V.VascularModel
    export object Component : {neural, venous}
    export family Parameters : Type = Unit
    export define valid(p : Parameters) : Bool !{} =
        return true
    export define rest(p : Parameters) : Real[Component] !{} =
        return [0.0, 0.0]
    export define field(p : Parameters, x : Real[Component], drive : Real) : Real[Component] !{} =
        let first : Real[Component] = [1.0, 0.0]
        let second : Real[Component] = [0.0, 1.0]
        let n = sum(first * x)
        let v = sum(second * x)
        return [drive - n, n - v]
    export define rates(p : Parameters, x : Real[Component], drive : Real) : D.Result[V.VascularProblem, Real[Component]] !{} =
        let rate <- field(p, x, drive)
        return D.Ok(rate)
    export define readout(p : Parameters, x : Real[Component]) : D.Result[V.VascularProblem, Real] !{} =
        let second : Real[Component] = [0.0, 1.0]
        return D.Ok(sum(second * x))
    export define linearization(p : Parameters) : V.Linearization[Component] !{} =
        let dynamics : Real[Component, Component] = [[-1.0, 0.0], [1.0, -1.0]]
        let drive : Real[Component] = [1.0, 0.0]
        let readout : Real[Component] = [0.0, 1.0]
        return {dynamics = dynamics, drive = drive, readout = readout}
    export define linearize(p : Parameters) : D.Result[V.VascularProblem, V.Linearization[Component]] !{} =
        let m <- linearization(p)
        return D.Ok(m)

define half(t : Real) : Real !{} =
    return 0.5

export define simulated[m : Nat](times : Real[Fin m]) : Real[Fin m, Chain.Component] !{} =
    let solved <- V.simulate[m](Chain, unit, half, times)
    let undefined <- Math.nan()
    case solved
        D.Ok(path) =>
            return path
        D.Err(_) =>
            return for i : Fin m, k : Chain.Component. undefined
"""


def _member_roots(start: Path) -> tuple[Path, ...]:
    """Return the module root of every member of the workspace above a path.

    Parameters
    ----------
    start : Path
        A file or directory inside the workspace.

    Returns
    -------
    tuple[Path, ...]
        The ``source`` directory of each member's ``qvr.toml``.

    Raises
    ------
    FileNotFoundError
        If no directory at or above ``start`` holds ``qvr-workspace.toml``.
    """
    root = find_workspace_root(start)
    if root is None:
        raise FileNotFoundError(f"no qvr-workspace.toml at or above {start}")
    members = (root / member for member in read_workspace_manifest(root).members)
    return tuple(directory / read_manifest(directory).source for directory in members)


@pytest.mark.parametrize("times", [[0.0, 1.0], [0.0, 1.0, 2.0]])
def test_the_raw_path_has_times_before_components(times: list[float]) -> None:
    """Row i of the raw value is the state at the i-th time, in component order."""
    module = loads(_ENTRIES, roots=_member_roots(Path(__file__).resolve())).qiec
    run = invoke_entry(
        module,
        "simulated",
        (torch.tensor(times, dtype=torch.float64),),
        static_arguments=(f"m={len(times)}",),
        numbers=NumberDomain(real="float64"),
    )
    path = torch.as_tensor(run.value, dtype=torch.float64)
    expected = torch.tensor(
        [[_DRIVE * (1.0 - exp(-t)), _DRIVE * (1.0 - exp(-t) - t * exp(-t))] for t in times],
        dtype=torch.float64,
    )
    assert path.shape == (len(times), 2)
    # Time 1 and the first component, against time 0 and the second component.
    assert abs(float(path[1, 0]) - _DRIVE * (1.0 - exp(-1.0))) <= 1e-8
    assert float(path[0, 1]) == 0.0
    torch.testing.assert_close(path, expected, atol=1e-8, rtol=0.0)
