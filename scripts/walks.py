"""Makes the lines of web/data/tables for walks with a given set of steps, from the names of OEIS entries.

usage: python scripts/walks.py path/to/oeisdata path/to/seqcalc path/to/check_native [output folder]

It reads the entries of the family WL from the current commit of a local clone, except those that are in the C++ code.
Names such as "Number of walks within N^2 (the first quadrant of Z^2) starting at (0,0), ending on the vertical axis and
consisting of 2 n steps taken from {(-1, 0), (1, -1), (1, 1)}" say everything, so walk_rule turns them into a rule in the
language of src/native/walks.cpp.

A line is only written if it gives every published term, in the entry and in the b-file (check_native decides that), so
get the b-files first, with the command in docs/notes/WL.md. Lines of other kinds stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  151.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A151379,0,walk,,500,,"steps=-1,0 1,-1 1,1;region=x>=0 y>=0;end=x=0;length=2n"
The number is the largest n, see LARGEST.
"""

import re
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import families
from digits import compiled_native
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_table
from search_tables import check

NAME = re.compile(
    r"Number of walks within N\^([23]) \(the first (?:quadrant|octant) of Z\^\1\) starting (and ending )?at \((0(?:, ?0)+)\)"
    r"(,? ending on the vertical axis)?,? and consisting of (?:(\d+) ?\*? ?)?n steps taken from \{([-0-9, ()]+)\}"
    r"(?: \(king moves\))?\.?")

# The longest walks, by the number of coordinates that matter: a(n) for the largest n takes 1 to 10 seconds
LARGEST = {1: 5000, 2: 700, 3: 200}


def read_steps(text, dimensions):
    """[(-1, 0), ...] for "(-1, 0), (1, 1)", or None if that isn't a list of different steps"""
    if not re.fullmatch(r"\([-0-9, ]+\)(?:, ?\([-0-9, ]+\))*", text):
        return None
    steps = [tuple(int(number) for number in step.split(",")) for step in re.findall(r"\(([^)]*)\)", text)]
    if len(set(steps)) != len(steps) or any(len(step) != dimensions for step in steps):
        return None
    return steps


def walk_rule(name):
    """(the rule, the largest n) for a name, or None"""
    match = NAME.fullmatch(name)
    if not match:
        return None
    dimensions, closed, start, on_axis, times = int(match[1]), match[2], match[3], match[4], int(match[5] or 1)
    steps = read_steps(match[6], dimensions)
    if not steps or start.count("0") != dimensions or (closed and on_axis):
        return None
    axes = "xyz"[:dimensions]
    end = axes if closed else "x" if on_axis else ""
    rule = "steps=" + " ".join(",".join(map(str, step)) for step in steps)
    rule += ";region=" + " ".join(f"{axis}>=0" for axis in axes)
    if end:
        rule += ";end=" + " ".join(f"{axis}=0" for axis in end)
    if times > 1:
        rule += f";length={times}n"
    # walks.cpp leaves out the coordinates that can't go below 0 and don't matter at the end
    matter = [axis for i, axis in enumerate(axes) if axis in end or any(step[i] < 0 for step in steps)]
    return rule, LARGEST[max(1, len(matter))] // times


def last_published(entry, bfile):
    """The largest n with a published term"""
    last = entry["offset"] + len(entry["terms"].split(",")) - 1
    if bfile.exists():
        for line in bfile.read_text(encoding="utf-8", errors="replace").splitlines():
            if words := line.split("#")[0].split():
                last = max(last, int(words[0]))
    return last


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = Path(sys.argv[1]), *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    ids = {id for id, row in families.read_ledger().items() if row.family == "lattice-walks"} - compiled_native(seqcalc)
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    lines = {}
    for id, text in entries_at_head(oeisdata, folders):
        entry = read_entry(text)
        if id not in ids or "terms" not in entry or not (found := walk_rule(entry["name"])):
            continue
        rule, largest = found
        largest = max(largest, last_published(entry, families.ROOT / "reference" / "bfiles" / f"b{id:06}.txt"))
        lines[id] = csv_line([f"A{id:06}", entry["offset"], "walk", "", largest, "", rule])

    with tempfile.TemporaryDirectory() as folder:
        write_table(Path(folder) / "tables", sorted(lines.items()), stays=lambda row: False)
        passed, wrong = check(check_native, folder, sorted(lines))
    write_table(output, [(id, line) for id, line in sorted(lines.items()) if id in passed],
                stays=lambda row: row["kind"] != "walk")
    print(f"{len(passed):,} of the {len(ids):,} sequences, {sum(len(lines[id]) for id in passed):,} bytes")
    reasons = defaultdict(list)
    for id in sorted(lines.keys() - passed):
        reasons[wrong.get(id, "check_native gave no result")].append(f"A{id:06}")
    print(f"{len(lines) - len(passed):,} have a rule, but not the published terms:")
    for why, names in reasons.items():
        print(f"  {why}: {' '.join(names)}")


if __name__ == "__main__":
    main()
