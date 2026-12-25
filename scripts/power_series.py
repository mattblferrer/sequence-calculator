"""Makes the lines of web/data/tables for a batch of power series, from the generating functions in the OEIS entries.

usage: python scripts/power_series.py path/to/oeisdata path/to/fit_series SR-2 [output folder]

It reads the entries from the current commit of a local clone. oeis_series.py translates the generating functions that
they state as a fact, and the program fit_series (made by the native build) keeps the first one that gives every known
term. Those are the terms in the entry and in the b-file, so run fetch_bfiles.py for the batch first. A sequence without
such a generating function is left out, and the script says why. Lines of other sequences stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  009.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A009006,0,series,,1 1 0 500,,1+tan(x)
           factorials, step, shift and the largest n: a(n) is the coefficient of x^m times m!^factorials, for
           m = step*n + shift. The language of the formula is explained in src/native/generating_functions.hpp
"""

import subprocess
import sys
from collections import Counter
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry
from oeis_series import suggestions
from recurrences import OUTPUT, csv_line, longer_list, write_table

MOST_TERMS = 20000  # of a b-file. check_native compares all of them


def known_terms(id, text):
    """(offset, terms), from the b-file if it has more"""
    entry = read_entry(text)
    terms = [int(term) for term in entry["terms"].split(",")]
    return entry["offset"], longer_list(id, entry["offset"], terms, MOST_TERMS) or terms


def fit(tool, questions):
    """The answers of fit_series, as lists of its columns after the A-number"""
    lines = ("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
             for id, offset, terms, found in questions)
    result = subprocess.run([str(Path(tool).resolve())], input="".join(lines), check=True, capture_output=True,
                            text=True, encoding="utf-8")
    return [line.split("\t")[1:] for line in result.stdout.splitlines()]


def rows_for(tool, entries):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    lines, left_out, questions = [], {}, []
    for id, text in entries:
        offset, terms = known_terms(id, text)
        found = suggestions(text, terms, offset)
        if found:
            questions.append((id, offset, terms, found))
        else:
            left_out[id] = "no generating function that can be read"
    for (id, offset, _, found), answer in zip(questions, fit(tool, questions), strict=True):
        if answer[0] == "fits":
            _, _, numbers, formula = answer
            lines.append((id, csv_line([f"A{id:06}", offset, "series", "", numbers, "", formula])))
        else:
            left_out[id] = answer[1]
    return lines, left_out


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    batch = families.parse_batch(sys.argv[3])
    if batch[0] != "series":
        sys.exit("only batches of SR are power series")
    ids = {id for id, row in families.read_ledger().items() if (row.family, row.batch) == batch}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    lines, left_out = rows_for(sys.argv[2], entries)
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines)} of {len(ids)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    print("check them with: check_native --only " + ",".join(f"A{id:06}" for id, _ in lines))
    for why, count in Counter(left_out.values()).most_common():
        print(f"{why}: {count} " + " ".join(f"A{id:06}" for id in sorted(left_out) if left_out[id] == why))


if __name__ == "__main__":
    main()
