"""Makes the lines of web/data/tables for the multiplicative functions, from the formulas for a(p^e) in the OEIS entries.

usage: python scripts/multiplicative.py path/to/oeisdata path/to/fit_multiplicative [output folder]

It reads the entries of the family MU from the current commit of a local clone, except those of sequences that are in the
code. oeis_multiplicative.py translates the formulas that they state as a fact, and multiplicative_by_hand.py has the
others. The program fit_multiplicative (made by the native build) keeps one that gives every known term. Those are the
terms in the entry and in the b-file, so run fetch_bfiles.py for the family first. If a sequence has two formulas that
give all known terms but differ after them, none is used. A sequence without a formula is left out, and the script says
why. Some formulas use another sequence of the family, so it always does all of them.

Lines of other kinds stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  001.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A001615,1,multiplicative,,,,p^(e-1)*(p+1)
           with the status "derived" if the formula isn't in the OEIS, but was derived for this project, and
           with the coefficients c d, a(n) = f(c n + d) for the function f with the formula. Its language is explained
           in src/native/multiplicative_formulas.cpp
"""

import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry
from multiplicative_by_hand import DERIVED
from oeis_multiplicative import suggestions
from recurrences import OUTPUT, csv_line, longer_list, write_table

MOST_TERMS = 20000  # of a b-file. check_native compares all of them


def known_terms(id, text):
    """(offset, terms), from the b-file if it has more"""
    entry = read_entry(text)
    terms = [int(term) for term in entry["terms"].split(",")]
    return entry["offset"], longer_list(id, entry["offset"], terms, MOST_TERMS) or terms


def first_terms(coefficients, offset, terms):
    """Those with c n + d < 1, where a multiplicative function has no value"""
    factor, shift = map(int, coefficients.split() or (1, 0))
    return terms[:max(0, -((shift - 1) // factor) - offset)]


def run(tool, *arguments, text=""):
    result = subprocess.run([str(Path(tool).resolve()), *arguments], input=text, check=True, capture_output=True,
                            text=True, encoding="utf-8")
    return result.stdout.splitlines()


def fit(tool, questions):
    """The answers of fit_multiplicative, as lists of its columns after the A-number"""
    lines = []
    for id, offset, terms, found in questions:
        formulas = [f"{coefficients}|{' '.join(map(str, first_terms(coefficients, offset, terms)))}|{formula}"
                    for coefficients, formula in found]
        lines.append("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *formulas]) + "\n")
    return [line.split("\t")[1:] for line in run(tool, text="".join(lines))]


def rows_for(tool, entries):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    native = {int(line[1:]) for line in run(tool, "--list")}
    known, lines, left_out, tried = {}, [], {}, {}
    open_entries = {id: (text, *known_terms(id, text)) for id, text in entries if id not in native}
    while True:  # another round for those that use a sequence that has a formula since the last one
        questions = []
        for id, (text, offset, terms) in open_entries.items():
            found, problems = suggestions(text, native, known)
            if not found:
                left_out[id] = "no formula that can be read" + (f" ({problems[0]})" if problems else "")
            elif found != tried.get(id):
                tried[id] = found
                questions.append((id, offset, terms, found))
        some_new = False
        for (id, offset, terms, found), answer in zip(questions, fit(tool, questions), strict=True):
            if answer[0] != "fits":
                left_out[id] = "a formula doesn't fit: " + "; ".join(answer[1:])
                continue
            coefficients, formula = found[int(answer[1])]
            first = " ".join(map(str, first_terms(coefficients, offset, terms)))
            status = "derived" if id in DERIVED else ""
            lines.append((id, csv_line([f"A{id:06}", offset, "multiplicative", status, coefficients, first, formula])))
            if not coefficients:
                known[id] = formula
            del open_entries[id]
            left_out.pop(id, None)
            some_new = True
        if not some_new:
            return lines, left_out


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    ids = {id for id, row in families.read_ledger().items() if row.family == "multiplicative"}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    lines, left_out = rows_for(sys.argv[2], entries)
    output = Path(sys.argv[3]) if len(sys.argv) == 4 else OUTPUT
    write_table(output, lines, stays=lambda row: row["kind"] != "multiplicative")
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
