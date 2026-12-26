"""Check proposed derivations against the published and staged QVR interfaces."""


import json
import os
import sys
import tempfile
from pathlib import Path

from quivers.packages import ci
from quivers.packages.ci_provenance import (
    ClaimResolution,
    _json_object,
    _release_name,
    read_declarations,
)
from quivers.packages.git import GitCache
from quivers.packages.interface import InterfaceSymbol
from quivers.packages.provenance import Export, change_level, label


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def resolve(interfaces, endpoint, names):
    path = endpoint["path"]
    symbols = interfaces[names[endpoint["release"]].uri()]
    matches = [
        item
        for item in symbols
        if item.path == path and endpoint.get("kind", item.kind) == item.kind
    ]
    if len(matches) != 1:
        raise ValueError(f"{path}: found {len(matches)} exports")
    return matches[0]


def review(paths, temp, out):
    root = Path.cwd()
    config = ci.read_config(root)
    release = config.release
    members = ci.ordered_members(ci.member_manifests(root, config), release.publisher)
    directories = ci.stage_sources(root, config, temp / "stage")
    resolution = ClaimResolution(release, GitCache(temp / "git"))
    interfaces = resolution.interfaces
    names = []
    for path in paths:
        data = json.loads(
            path.read_text(encoding="utf-8"), object_pairs_hook=_json_object
        )
        if data["kind"] != "package":
            names.append(path.name)
            write(temp / path.name, data)
            continue
        sources = [_release_name(s, data["name"]) for s in data["sources"]]
        targets = [
            _release_name(s, data["name"], release.publisher) for s in data["targets"]
        ]
        for source in sources:
            resolution._source(source)
        for target in targets:
            if target.uri() not in interfaces:
                interfaces[target.uri()] = resolution._local(
                    target, directories[target.name]
                )
        write(
            out / "interfaces.json",
            {
                uri: [
                    {
                        field: getattr(symbol, field)
                        for field in InterfaceSymbol.__annotations__
                    }
                    for symbol in symbols
                ]
                for uri, symbols in interfaces.items()
            },
        )
        for pair in data["pairs"]:
            if pair["relation"] == "adapted" and "change" not in pair:
                left = resolve(interfaces, pair["source"], sources)
                right = resolve(interfaces, pair["target"], targets)
                relation = label(Export.of(left), Export.of(right))
                if relation is None:
                    raise ValueError(f"{left.path} and {right.path} differ in kind")
                pair["relation"] = relation
                if relation == "adapted":
                    pair["change"] = change_level(left, right)
        names.append(path.name)
        write(temp / path.name, data)
    declarations = read_declarations(temp, names, release, members)
    if not declarations or len(declarations) != len(names):
        raise ValueError("every input claim must target this workspace release")
    checked = resolution.prepare(
        declarations,
        members,
        ci._repository_url(release.repository),
        os.environ["GITHUB_SHA"],
        directories,
    )
    if len(checked) != len(names):
        raise ValueError("missing claims")
    (out / "checked").mkdir()
    for name in names:
        (out / "checked" / name).write_bytes((temp / name).read_bytes())
    print("Checked", [claim.name for claim in checked])


if __name__ == "__main__":
    output = Path(os.environ["RUNNER_TEMP"]) / "qvr-review"
    output.mkdir()
    with tempfile.TemporaryDirectory(prefix="qvr-provenance-") as staging:
        review([Path(p) for p in sys.argv[1:]], Path(staging), output)
