"""Makes the lines of web/data/tables for the digits of constants, from the expressions in the OEIS entries.

usage: python scripts/constants.py path/to/oeisdata path/to/fit_constants [output folder]

It reads the entries of the family CD from the current commit of a local clone. oeis_constants.py translates the
expressions that they state as a fact, such as "Decimal expansion of 2*Pi/sqrt(3)." The program fit_constants (made by the
native build) keeps one that gives every known digit. Those are the digits in the entry and in the b-file, so run
fetch_bfiles.py for the family first. A sequence without such an expression is left out, and the script says why. Some
expressions use the constant of another sequence, so it always does all of them.

Lines of other kinds stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  019.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A019609,1,constant,,,,pi*e
           with the base in the column coefficients, if it isn't 10. The language is explained in
           src/native/constants.hpp
"""

import re
import sys
from collections import defaultdict
from math import log10
from pathlib import Path

import families
from fetch_bfiles import read_bfile, wrong_bfiles
from import_oeis import entries_at_head
from multiplicative import known_terms, run
from oeis_constants import has_series, suggestions
from recurrences import OUTPUT, csv_line, write_table

FEWEST_DIGITS = 15  # decimal ones. With fewer, a wrong expression could fit by accident


def fit(tool, questions):
    """The answers of fit_constants, as lists of its columns after the A-number"""
    lines = ["\t".join([f"A{id:06}", str(offset), " ".join(map(str, digits)), str(base), *found]) + "\n"
             for id, offset, digits, base, found in questions]
    return [line.split("\t")[1:] for line in run(tool, text="".join(lines))]


def with_start(suggested, fitted):
    """The constant itself, without a change for the offset, but with the start that fit_constants put into an equation"""
    if "?" not in suggested:
        return suggested
    start = re.search(re.escape(suggested).replace(re.escape("?"), r"(-?[\d.]+)", 1).split(re.escape("?"))[0], fitted)
    return suggested.replace("?", start[1])


def digits_problem(digits, base):
    if len(digits) * log10(base) < FEWEST_DIGITS:
        return "too few known digits"
    return None if all(0 <= digit < base for digit in digits) else "the terms aren't digits"


def is_shifted(id, offset, digits):
    """Whether the b-file has the digits at other n than the entry. check_native can't be right about both."""
    numbered = None if id in wrong_bfiles() else read_bfile(id, len(digits))
    return bool(numbered) and numbered[0][0] != offset and [value for _, value in numbered] == digits[:len(numbered)]


def rows_for(tool, entries):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    native = {int(line[1:]) for line in run(tool, "--list")}  # these need no line, but others can use them
    known, lines, left_out, tried = {}, [], {}, {}
    open_entries = dict(entries)
    with_series = False  # only when nothing else is left to find, because a closed form is a lot faster than a sum
    while True:  # another round for those that use a sequence that has an expression since the last one
        questions = []
        for id, text in open_entries.items():
            base, found, problems = suggestions(text, known)
            if not with_series and any(map(has_series, found)):
                found, problems = [expression for expression in found if not has_series(expression)], ["a sum"]
            if not found:
                left_out[id] = f"no expression that can be read ({problems[0]})" if problems else "no expression"
            elif found != tried.get(id):
                tried[id] = found
                offset, digits = known_terms(id, text)
                if problem := digits_problem(digits, base):
                    left_out[id] = problem
                elif is_shifted(id, offset, digits):
                    left_out[id] = "the b-file starts at another n than the entry"
                else:
                    questions.append((id, offset, digits, base, found))
        some_new = False
        for (id, offset, _, base, found), answer in zip(questions, fit(tool, questions), strict=True):
            if answer[0] != "fits":
                left_out[id] = "an expression doesn't fit: " + "; ".join(dict.fromkeys(answer[1:]))
                continue
            if id not in native:
                lines.append((id, csv_line([f"A{id:06}", offset, "constant", "", "" if base == 10 else base, "", answer[2]])))
            known[id] = with_start(found[int(answer[1])], answer[2])
            del open_entries[id]
            left_out.pop(id, None)
            some_new = True
        if not some_new and not with_series:
            with_series = True
        elif not some_new:
            return lines, {id: why for id, why in left_out.items() if id not in native}


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    ids = {id for id, row in families.read_ledger().items() if row.family == "constant-digits"}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    lines, left_out = rows_for(sys.argv[2], entries)
    output = Path(sys.argv[3]) if len(sys.argv) == 4 else OUTPUT
    write_table(output, lines, stays=lambda row: row["kind"] != "constant")
    print(f"{len(lines)} sequences, {sum(len(line) for _, line in lines):,} bytes. {len(left_out)} are left out:")
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    for why, found in sorted(reasons.items(), key=lambda item: -len(item[1])):
        print(f"{why}: {' '.join(found)}")
    print("to check them, with check_native --only and then families.py check:")
    print(",".join(f"A{id:06}" for id, _ in sorted(lines)))


if __name__ == "__main__":
    main()
