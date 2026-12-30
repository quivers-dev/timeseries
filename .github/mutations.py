"""Run one shard of the two outstanding Time Series mutation tables."""

from pathlib import Path
import re
import subprocess
import sys


def main(shard: int, count: int) -> None:
    """Compare each edited module with its unmodified test run."""
    roots = [
        arg
        for folder in ("packages", "examples")
        for src in sorted(Path(folder).glob("*/src"))
        for arg in ("--root", str(src))
    ]
    rows = Path(__file__).with_suffix(".tsv").read_text().splitlines()
    verified = set()
    failures = []
    for row in rows[shard::count]:
        case, module, number, old, new, *extra = row.split("\t")
        new = new.replace(r"\n", "\n")
        others = extra[0] if extra else ""
        path = Path(module)
        original = path.read_text()
        lines = original.splitlines(keepends=True)
        if number == "0":
            (index,) = [i for i, line in enumerate(lines) if old in line]
        else:
            index = int(number) - 1
        assert lines[index].count(old) == 1 and old != new, case
        lines[index] = lines[index].replace(old, new)
        pages = (module, *filter(None, others.split(",")))
        command = ["qvr", "test", "--no-cache", *roots, *pages]
        if pages not in verified:
            print("Checking original", pages, flush=True)
            subprocess.run(command, check=True)
            verified.add(pages)
        print("Testing", case, module, index + 1, flush=True)
        try:
            path.write_text("".join(lines))
            result = subprocess.run(
                command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT
            )
        finally:
            path.write_text(original)
        detected = (
            result.returncode == 1
            and re.search(r"^FAIL\s+", result.stdout, re.M)
            and "0 errors, 0 modules failed to load" in result.stdout
        )
        if detected:
            print(case, "detected", flush=True)
            for line in result.stdout.splitlines():
                if line.startswith("FAIL"):
                    print(line)
        else:
            print(result.stdout)
            failures.append(case)
    if failures:
        raise SystemExit(f"Review these cases: {failures}")


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
