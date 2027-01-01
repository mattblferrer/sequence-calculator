"""Makes the lines of web/data/tables for the families FM, RC and FF, from the formulas for a(n) in the OEIS entries. For RC
and FF, these can also be recurrences, such as a(n) = n*a(n-1) + 1, and rules in words, and for FF, PARI and
Mathematica programs.

usage: python scripts/formulas.py path/to/oeisdata path/to/fit_formula FM-2 [output folder]
       python scripts/formulas.py path/to/oeisdata path/to/fit_formula RC [output folder]     all batches of RC
       PT or PW in place of RC does the partitions, or the permutations and words, after power_series.py: the row with the
       larger n is kept
       python scripts/formulas.py --largest path/to/fit_formula [output folder]     only raises the largest n

It reads the entries from the current commit of a local clone. oeis_closed_forms.py translates the formulas that they
state as a fact, and for RC and FF oeis_rules.py also rules in words, such as "smallest number that ...". For FF,
oeis_pari.py and oeis_mathematica.py read the programs too, which say what an entry means by its prime factors and divisors.
The program fit_formula (made by the native build) keeps the one that gives every known term with the least work. Those are the terms
in the entry and in the b-file, so run fetch_bfiles.py for the batch first. A sequence without such a formula is left out,
and the script says why. Lines of other sequences stay as they are.

A whole family takes 1 to 3 hours. The answers of fit_formula are kept in reference/fitted, so if the run is interrupted,
the same command goes on where it stopped.

With --largest, it keeps the formulas of the table and looks for a larger n that is still practical, which helps after the
calculations got faster.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  001.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A001146,0,formula,,20,,2^(2^n)
           A002627,0,formula,,20000,0,n*a(n-1)+1
           the largest n, the terms before the formula holds, and the formula. The language of the formula is
           explained in src/native/formulas.cpp
"""

import csv
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import families
from digits import beside, compiled_native
import oeis_closed_forms
import oeis_mathematica
import oeis_pari
import oeis_rules
from import_oeis import entries_at_head, read_entry
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, longer_list, write_better, write_table

MOST_TERMS = 100000  # of a b-file. check_native compares all of them
TOO_MUCH = "too much work"  # as fit_formula says it
# The formulas for these give every known term, but check_native takes about a minute or more for a part of them, which is
# its time limit. They are left out after the fit, so that the kept answers of fit_formula stay the same.
TOO_SLOW_TO_CHECK = {63667, 120610, 398751}
GROUP = 400  # sequences for one run of fit_formula, which shows how far it is
AT_ONCE = 2  # runs at the same time, because each has to wait for the slowest of its sequences


def known_terms(id, text, most=MOST_TERMS):
    """(offset, terms), from the b-file if it has more"""
    entry = read_entry(text)
    terms = [int(term) for term in entry["terms"].split(",")]
    return entry["offset"], longer_list(id, entry["offset"], terms, most) or terms


def fit(tool, questions, reuse=False):
    """The answers of fit_formula, as lists of its columns after the A-number"""
    lines = "".join("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
             for id, offset, terms, found in questions)
    return [line.split("\t")[1:] for line in run_or_reuse([str(Path(tool).resolve())], lines, reuse).splitlines()]


def closed_forms(text, id, native):
    return oeis_closed_forms.suggestions(text)


def rules(text, id, native):
    return oeis_rules.suggestions(text)


def all_kinds(text, id, native):
    return list(dict.fromkeys(oeis_closed_forms.suggestions(text) + oeis_pari.suggestions(text, id, native) +
                              oeis_rules.suggestions(text) + oeis_mathematica.suggestions(text, id, native)))


# What reads the formulas from an entry. native says if a formula can have the terms of a sequence, given its number
FAMILIES = {"formulas": closed_forms, "recurrences": rules, "factor-functions": all_kinds, "partitions": rules,
            "permutations-words": all_kinds}
SHARED = ("partitions", "permutations-words")  # power_series.py makes rows for these families too


def rows_for(tool, entries, read=closed_forms, native=lambda id: False):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    lines, left_out, questions = [], {}, []
    for id, text in entries:
        offset, terms = known_terms(id, text)
        found = read(text, id, native)
        if found:
            questions.append((id, offset, terms, found))
        else:
            left_out[id] = "no formula for a(n) that can be read"
    groups = [questions[start:start + GROUP] for start in range(0, len(questions), GROUP)]
    with ThreadPoolExecutor(AT_ONCE) as pool:
        answers = pool.map(lambda group: fit(tool, group, len(groups) > 1), groups)
        for done, (group, answered) in enumerate(zip(groups, answers, strict=True), 1):
            add_rows(group, answered, lines, left_out)
            if len(groups) > 1:
                print(f"{min(done * GROUP, len(questions))} of {len(questions)} sequences fitted", flush=True)
    return lines, left_out


def add_rows(group, answers, lines, left_out):
    """Adds the lines for the sequences with a formula, and says why the others have none"""
    for (id, offset, terms, _), answer in zip(group, answers, strict=True):
        if answer[0] == "fits" and id in TOO_SLOW_TO_CHECK:
            left_out[id] = "takes too long to check"
        elif answer[0] == "fits":
            _, _, before, largest, formula = answer
            first = " ".join(map(str, terms[:int(before)]))
            lines.append((id, csv_line([f"A{id:06}", offset, "formula", "", largest, first, formula])))
        else:
            left_out[id] = TOO_MUCH if TOO_MUCH in answer else answer[1]  # the others are about wrong readings


def raise_largest(tool, output):
    rows = [row for path in sorted(OUTPUT.glob("*.csv")) for row in csv.DictReader(path.open(encoding="utf-8"))
            if row["kind"] == "formula" and row["coefficients"]]
    questions = "".join("\t".join([row["sequence"], row["offset"], row["first_terms"], row["coefficients"],
                                   row["formula"]]) + "\n" for row in rows)
    result = subprocess.run([str(Path(tool).resolve()), "--largest"], input=questions, check=True, capture_output=True,
                            text=True, encoding="utf-8")
    lines, larger = [], []
    for row, answer in zip(rows, result.stdout.splitlines(), strict=True):
        id, largest = answer.split("\t")
        if id != row["sequence"]:
            sys.exit(f"fit_formula answered for {id} instead of {row['sequence']}")
        if largest != row["coefficients"]:
            larger.append(id)
        lines.append((int(id[1:]), csv_line([id, row["offset"], "formula", row["status"], largest, row["first_terms"],
                                             row["formula"]])))
    ids = {id for id, _ in lines}
    output.mkdir(parents=True, exist_ok=True)
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(larger)} of {len(rows)} formulas with a largest n go further now")


def main():
    if len(sys.argv) in (3, 4) and sys.argv[1] == "--largest":
        return raise_largest(sys.argv[2], Path(sys.argv[3]) if len(sys.argv) == 4 else OUTPUT)
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    family, batch = families.parse_batch(sys.argv[3]) if "-" in sys.argv[3] else (families.parse_family(sys.argv[3]), None)
    if family not in FAMILIES:
        sys.exit("only FM, RC, FF, PT and PW are supported by formulas.py")
    ledger = families.read_ledger()
    in_tables = {int(row["sequence"][1:]) for path in sorted(OUTPUT.glob("*.csv"))
                 for row in csv.DictReader(path.open(encoding="utf-8"))}
    # Keep compiled-in sequences (native in the ledger and not in web/data/tables/) out of the tables
    compiled_in = {id for id, row in ledger.items() if row.status == "native" and id not in in_tables}
    if family == "permutations-words":  # the ledger doesn't have those yet that no full check has seen
        compiled_in |= compiled_native(beside(sys.argv[2], "seqcalc"))
    wanted = lambda row: row.family == family and batch in (None, row.batch)
    ids = {id for id, row in ledger.items() if wanted(row) and id not in compiled_in}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    lines, left_out = rows_for(sys.argv[2], entries, FAMILIES[family], compiled_in.__contains__)
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    output.mkdir(parents=True, exist_ok=True)
    if family in SHARED:
        written = set(write_better(output, lines, ids, "formula"))
        print(f"{len(lines) - len(written)} more get further with another row")
        lines = [(id, line) for id, line in lines if id in written]
    else:
        write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines)} of {len(ids)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    print("check them with: check_native --only " + ",".join(f"A{id:06}" for id, _ in lines))
    for why, count in Counter(left_out.values()).most_common():
        print(f"{why}: {count} " + " ".join(f"A{id:06}" for id in sorted(left_out) if left_out[id] == why))


if __name__ == "__main__":
    main()
