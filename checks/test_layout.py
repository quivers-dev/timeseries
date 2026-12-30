"""Check the Quivers versions that the READMEs name against the manifests.

Run with ``python -m pytest -q checks/test_layout.py`` at the workspace root.
The checks read the workspace and member manifests and the README files and
import no member.
"""

import re
import tomllib
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

FENCE = re.compile(r"^```(?:sh|bash|console)\n(.*?)^```", re.MULTILINE | re.DOTALL)
INSTALL = re.compile(r"pip install '?quivers(?:\[[^\]]*\])?([<>=!~][^'\s]*)'?")
FLOOR = re.compile(r"^>=\s*(\d+)\.(\d+)(?:\.(\d+))?$")
MENTION = re.compile(r"Quivers (?:>=\s*)?(\d+\.\d+(?:\.\d+)?)")


def members() -> list[str]:
    """List the member directories that the workspace manifest names.

    Returns
    -------
    list[str]
        The member paths relative to the workspace root, in manifest order.
    """
    manifest = tomllib.loads((ROOT / "qvr-workspace.toml").read_text())
    return list(manifest["workspace"]["members"])


def floor(specifier: str) -> tuple[int, int, int]:
    """Read the version floor of a ``>=X.Y[.Z]`` specifier.

    Parameters
    ----------
    specifier : str
        A version specifier such as ``>=0.97``.

    Returns
    -------
    tuple[int, int, int]
        The floor as a version triple, with a missing patch read as zero.

    Raises
    ------
    ValueError
        If the specifier is not a single lower bound.
    """
    match = FLOOR.match(specifier.strip())
    if match is None:
        raise ValueError(f"not a single lower bound: {specifier!r}")
    major, minor, patch = match.groups()
    return int(major), int(minor), int(patch or 0)


def manifest_floor(member: str) -> tuple[int, int, int]:
    """Read the Quivers floor that a member manifest declares.

    Parameters
    ----------
    member : str
        The member path relative to the workspace root.

    Returns
    -------
    tuple[int, int, int]
        The floor of the manifest's ``quivers`` field.
    """
    manifest = tomllib.loads((ROOT / member / "qvr.toml").read_text())
    return floor(manifest["package"]["quivers"])


def fence_specifiers(text: str) -> list[str]:
    """List the Quivers specifiers of the install commands in shell fences.

    Parameters
    ----------
    text : str
        The Markdown text to read.

    Returns
    -------
    list[str]
        The specifier of each ``pip install quivers`` command, in text order.
    """
    found: list[str] = []
    for body in FENCE.findall(text):
        found.extend(INSTALL.findall(body))
    return found


def mentioned_floors(text: str) -> list[str]:
    """List the Quivers versions that a README names.

    A version is named in a sentence (``Quivers >=0.97``, ``Quivers 0.97 or
    later``, ``Quivers 0.97.0``) or by an install command anywhere in the text,
    in or out of a fence.

    Parameters
    ----------
    text : str
        The Markdown text to read.

    Returns
    -------
    list[str]
        Each named version as a ``>=X.Y[.Z]`` specifier, in text order.
    """
    return [f">={version}" for version in MENTION.findall(text)] + INSTALL.findall(text)


def stale_floors(text: str, expected: tuple[int, int, int]) -> list[str]:
    """List the named versions of a README whose floor is not the expected one.

    A named version agrees with the expected floor when its major and minor
    parts match it; ``Quivers 0.97.0`` names the floor ``>=0.97``.

    Parameters
    ----------
    text : str
        The Markdown text to read.
    expected : tuple[int, int, int]
        The floor the README must name.

    Returns
    -------
    list[str]
        Each named version that disagrees with the floor, in text order.
    """
    return [specifier for specifier in mentioned_floors(text) if floor(specifier)[:2] != expected[:2]]


def test_stale_floors_reject_a_wrong_version() -> None:
    """A README that names an older floor anywhere is caught, and one that names only the floor is not."""
    current = "Use Quivers >=0.97 with its `layers` extra.\n\n```sh\npython -m pip install 'quivers[layers]>=0.97'\n```\n"
    assert stale_floors(current, (0, 97, 0)) == []
    assert stale_floors("Use Quivers 0.96 or later.\n", (0, 97, 0)) == [">=0.96"]
    assert stale_floors("Use Python 3.14 and Quivers 0.96.0 with its extra.\n", (0, 97, 0)) == [">=0.96.0"]
    assert stale_floors("```sh\npython -m pip install 'quivers[layers]>=0.96'\n```\n", (0, 97, 0)) == [">=0.96"]
    assert fence_specifiers(current) == [">=0.97"]


@pytest.mark.parametrize("member", members())
def test_member_install_fence_matches_manifest(member: str) -> None:
    """Every install fence of a member README installs the manifest's floor.

    Parameters
    ----------
    member : str
        The member path relative to the workspace root.
    """
    expected = manifest_floor(member)
    for specifier in fence_specifiers((ROOT / member / "README.md").read_text()):
        assert floor(specifier) == expected, (member, specifier, expected)


def test_workspace_install_fence_admits_every_member() -> None:
    """The workspace README installs the highest floor of its members."""
    specifiers = fence_specifiers((ROOT / "README.md").read_text())
    assert specifiers, "README.md has no install fence"
    expected = max(manifest_floor(member) for member in members())
    for specifier in specifiers:
        assert floor(specifier) == expected, (specifier, expected)


@pytest.mark.parametrize("member", members())
def test_member_readme_names_the_manifest_floor(member: str) -> None:
    """Every Quivers version that a member README names is the manifest's floor.

    Parameters
    ----------
    member : str
        The member path relative to the workspace root.
    """
    assert stale_floors((ROOT / member / "README.md").read_text(), manifest_floor(member)) == []


def test_workspace_readme_names_the_highest_floor() -> None:
    """Every Quivers version that the workspace README names is the highest member floor."""
    expected = max(manifest_floor(member) for member in members())
    assert stale_floors((ROOT / "README.md").read_text(), expected) == []
