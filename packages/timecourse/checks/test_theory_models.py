"""Check the theory models of `timecourse.intervals` with the Quivers loader.

`qvr test` runs the tests and properties of a module but does not build its
theory layer, so it accepts a model that breaks an equation of its theory.
`quivers.dsl.load` compiles the module and checks every equation of every
model at every assignment of its finite carriers, and it raises a
`CompileError` that names the model and the assignment when one fails. This
check loads the module with the source root of every member of the
workspace, as `qvr test --root` does, since the sibling `clocks` it imports is
read from the workspace and not from a published version, and it requires
both models to be present in the checked theory layer.
"""

from pathlib import Path

from quivers.dsl import load
from quivers.packages.manifest import find_workspace_root, read_manifest, read_workspace_manifest


def _member_roots(start: Path) -> tuple[Path, ...]:
    """Return the module root of every member of the workspace above a path.

    Parameters
    ----------
    start : Path
        A file or directory inside the workspace.

    Returns
    -------
    tuple[Path, ...]
        The ``source`` directory of each member's ``qvr.toml``, in the order
        ``qvr-workspace.toml`` lists the members.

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


_ROOTS = _member_roots(Path(__file__).resolve())
_INTERVALS = Path(__file__).resolve().parents[1] / read_manifest(Path(__file__).resolve().parents[1]).source / "timecourse" / "intervals.qvr.md"


def test_interval_models_satisfy_their_theories() -> None:
    """Loading the module checks `AllenConverse` and `AllenClassification` against their equations."""
    program = load(_INTERVALS, roots=_ROOTS)
    models = set(program.theory_layer.models)
    assert {"AllenConverse", "AllenClassification"} <= models
