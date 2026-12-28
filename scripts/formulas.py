"""Makes the lines of web/data/tables for the families FM and RC, from the formulas for a(n) in the OEIS entries. For RC,
these can also be recurrences, such as a(n) = n*a(n-1) + 1, and rules in words.

usage: python scripts/formulas.py path/to/oeisdata path/to/fit_formula FM-2 [output folder]
       python scripts/formulas.py path/to/oeisdata path/to/fit_formula RC [output folder]     all batches of RC

It reads the entries from the current commit of a local clone. oeis_closed_forms.py translates the formulas that they
state as a fact, and for RC oeis_rules.py also rules in words, such as "smallest number that ...". The program
fit_formula (made by the native build) keeps the one that gives every known term with the least work. Those are the terms
in the entry and in the b-file, so run fetch_bfiles.py for the batch first. A sequence without such a formula is left out,
and the script says why. Lines of other sequences stay as they are.

A whole family takes 1 to 3 hours. The answers of fit_formula are kept in reference/fitted, so if the run is interrupted,
the same command goes on where it stopped.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  001.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A001146,0,formula,,20,,2^(2^n)
           A002627,0,formula,,20000,0,n*a(n-1)+1
           the largest n, the terms before the formula holds, and the formula. The language of the formula is
           explained in src/native/formulas.cpp
"""

import sys
from collections import Counter
from pathlib import Path

import families
import oeis_closed_forms
import oeis_rules
from import_oeis import entries_at_head, read_entry
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, longer_list, write_table

MOST_TERMS = 100000  # of a b-file. check_native compares all of them
FAMILIES = {"formulas": False, "recurrences": True}  # can a formula have earlier terms?
TOO_MUCH = "too much work"  # as fit_formula says it
GROUP = 400  # sequences for one run of fit_formula: it shows how far it is, but has to wait for the slowest of them


def known_terms(id, text):
    """(offset, terms), from the b-file if it has more"""
    entry = read_entry(text)
    terms = [int(term) for term in entry["terms"].split(",")]
    return entry["offset"], longer_list(id, entry["offset"], terms, MOST_TERMS) or terms


def fit(tool, questions, reuse=False):
    """The answers of fit_formula, as lists of its columns after the A-number"""
    lines = "".join("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
             for id, offset, terms, found in questions)
    return [line.split("\t")[1:] for line in run_or_reuse([str(Path(tool).resolve())], lines, reuse).splitlines()]


def rows_for(tool, entries, recurrences=False):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    lines, left_out, questions = [], {}, []
    for id, text in entries:
        offset, terms = known_terms(id, text)
        found = oeis_rules.suggestions(text) if recurrences else oeis_closed_forms.suggestions(text)
        if found:
            questions.append((id, offset, terms, found))
        else:
            left_out[id] = "no formula for a(n) that can be read"
    for start in range(0, len(questions), GROUP):
        group = questions[start:start + GROUP]
        for (id, offset, terms, _), answer in zip(group, fit(tool, group, len(questions) > GROUP), strict=True):
            if answer[0] == "fits":
                _, _, before, largest, formula = answer
                first = " ".join(map(str, terms[:int(before)]))
                lines.append((id, csv_line([f"A{id:06}", offset, "formula", "", largest, first, formula])))
            else:
                left_out[id] = TOO_MUCH if TOO_MUCH in answer else answer[1]  # the others are about wrong readings
        if len(questions) > GROUP:
            print(f"{min(start + GROUP, len(questions))} of {len(questions)} sequences fitted", flush=True)
    return lines, left_out


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    family, batch = families.parse_batch(sys.argv[3]) if "-" in sys.argv[3] else (families.parse_family(sys.argv[3]), None)
    if family not in FAMILIES:
        sys.exit("only FM and RC are formulas for a(n)")
    wanted = lambda row: row.family == family and batch in (None, row.batch)
    ids = {id for id, row in families.read_ledger().items() if wanted(row)}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    lines, left_out = rows_for(sys.argv[2], entries, FAMILIES[family])
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    output.mkdir(parents=True, exist_ok=True)
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines)} of {len(ids)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    print("check them with: check_native --only " + ",".join(f"A{id:06}" for id, _ in lines))
    for why, count in Counter(left_out.values()).most_common():
        print(f"{why}: {count} " + " ".join(f"A{id:06}" for id in sorted(left_out) if left_out[id] == why))


if __name__ == "__main__":
    main()
