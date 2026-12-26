"""Checks that web/data has exactly the native sequences, and tries seqcalc on it.

usage: python test_site_data.py path/to/seqcalc [--finishing]

Exits with 77, which CTest shows as skipped, if web/data hasn't been made, or if something was
merged since the last full check: until the next one, web/data doesn't have the new sequences. scripts/full_check.py uses
--finishing to check it anyway.
"""

import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import ready  # noqa: E402

DATA = Path(__file__).parent.parent / "web" / "data"


def seqcalc(*arguments):
    command = [sys.argv[1], *arguments, "--data", str(DATA)]
    return subprocess.run(command, capture_output=True, text=True, encoding="utf-8")


def main():
    if not (DATA / "snapshot.json").exists():
        print("web/data is not there, so there is nothing to check")
        sys.exit(77)

    result = seqcalc("A000045", "100")
    assert result.stdout.strip() == "354224848179261915075" and "Native" in result.stderr, result
    result = seqcalc("A000045", "0..10")
    assert result.stdout.split()[1::2] == "0 1 1 2 3 5 8 13 21 34 55".split(), result
    assert "Published" in seqcalc("A000045", "10").stderr
    assert "starts at n = 1" in seqcalc("A000040", "0").stderr
    assert "no algorithm" in seqcalc("A000001", "5").stderr

    if "--finishing" not in sys.argv and not ready.passed_full_check():
        print("web/data may not have all native sequences until the next full check, see scripts/full_check.py")
        sys.exit(77)
    native = seqcalc("--list").stdout.split()
    snapshot = json.loads((DATA / "snapshot.json").read_text())
    assert snapshot["name_files"] == sorted(file.stem for file in (DATA / "names").glob("*.txt"))
    names = [line[:7] for file in snapshot["name_files"]
             for line in (DATA / "names" / f"{file}.txt").read_text(encoding="utf-8").splitlines()]
    files = sorted((DATA / "terms").glob("*.txt"))
    terms = [line[:7] for file in files for line in file.read_text(encoding="utf-8").splitlines()]
    advice = "run: python scripts/pack_site.py path/to/seqcalc"
    assert names == native, f"names/ is out of date, {advice}"
    assert terms == native, f"terms/ is out of date, {advice}"
    assert snapshot["sequences"] == len(native)
    print("site data tests passed")


if __name__ == "__main__":
    main()
