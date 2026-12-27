"""Makes the lines of web/data/tables for continued fractions of constants, and for their convergents.

usage: python scripts/continued_fractions.py path/to/oeisdata path/to/fit_constants CF-1 [output folder]

CF-1 stands for a batch, a list such as A001203,A002485, or CF for the whole family. The names say what a sequence has,
such as "Numerators of convergents to Pi.", and what the constant is. If an entry names the sequence with the decimal
expansion of the constant, its expression in web/data/tables is used too, or else one from its entry, see constants.py.
The program fit_constants (made by the native build) keeps an expression that gives every known term, in the entry and in
the b-file, so run fetch_bfiles.py first. A sequence without one is left out, and the script says why.

Lines of other sequences stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  002.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A002485,0,fraction,,numerators -2,,pi
           where -2 says that the first one is p(-2) = 0, before p(-1) = 1 and p(0) = 3. The language for the constant is
           explained in src/native/constants.hpp
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import families
from constants import FEWEST_DIGITS, fit
from import_oeis import entries_at_head, read_entry
from multiplicative import known_terms
from oeis_constants import expressions_in, suggestions
from oeis_formulas import split_lines
from recurrences import OUTPUT, csv_line, write_table

OF = r"(?: (?:for|of|to|in))(?: the)? "
FRACTION = r"(?:(?:simple|regular|ordinary|infinite) )*continued[- ]fraction(?: (?:expansion|representation|development))?"
PARTS = {
    "terms": rf"(?:(?:terms|coefficients|elements|(?:partial )?quotients|partial denominators){OF})?{FRACTION}(?: terms)?{OF}",
    **{part: rf"{part[:-1]}s?{OF}(?:{FRACTION} |successive |principal )?convergents?{OF}(?:{FRACTION}{OF})?"
       for part in ("numerators", "denominators")},
}
SEQUENCE = r"(A\d{6})"
DECIMAL = r"\(?(?:(?:is|gives|for|has|=) )?(?:the )?decimal expansion"
DIGITS = re.compile(rf"{SEQUENCE}[ ,:]*{DECIMAL}|{DECIMAL[3:]}(?: (?:is|given|in|by|see|of the constant))*[ :=(]*{SEQUENCE}", re.IGNORECASE)


def part_and_constant(name):
    """("numerators", "Pi.") for "Numerators of convergents to Pi.", or None"""
    for part, words in PARTS.items():
        match = re.match(rf"(?:Apart from [^,]*, |The |a\(n\) = )?{words}(?=\S)", name, re.IGNORECASE)
        if match:
            return part, re.sub(rf",? \(?(?:see |cf\. ?)?{SEQUENCE}.*$", "", name[match.end():], flags=re.IGNORECASE)
    return None


def named_digits(text):
    """The sequences that an entry calls the decimal expansion of its constant"""
    found = []
    for line in text.splitlines():
        if line[:2] in ("%N", "%C", "%F", "%Y", "%E"):
            found += [int((match[1] or match[2])[1:]) for match in DIGITS.finditer(line[11:])]
    return list(dict.fromkeys(found))


def is_too_short(part, terms):
    """Could another constant fit by accident? A convergent p / q is off by less than 1 / q^2, so it gives twice as many
    digits as q has."""
    if part == "terms":
        before, last = 0, 1
        for term in terms[1:]:
            before, last = last, abs(term) * last + before
    else:
        last = terms[-1]
    return 2 * len(str(last)) < FEWEST_DIGITS


def expressions_of_digits(tool, ids, read_entries, folder=OUTPUT):
    """{A-number: expression} for those of these sequences with digits that have one"""
    found = {}
    for number in sorted({id // 1000 for id in ids}):
        path = folder / f"{number:03}.csv"
        if path.exists():
            with path.open(encoding="utf-8", newline="") as file:
                found |= {int(row["sequence"][1:]): row["formula"] for row in csv.DictReader(file) if row["kind"] == "constant"}
    found = {id: expression for id, expression in found.items() if id in ids}
    questions = []
    for id, text in read_entries(ids - found.keys()):  # such as pi, which is in the code
        base, suggested, _ = suggestions(text, found)
        entry = read_entry(text)
        if suggested and "terms" in entry:
            questions.append((id, entry["offset"], entry["terms"].split(","), base, suggested))
    for (id, *_), answer in zip(questions, fit(tool, questions), strict=True):
        if answer[0] == "fits":
            found[id] = answer[2]
    return found


def rows_for(tool, entries, read_entries=lambda ids: [], folder=OUTPUT):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)].
    read_entries(ids) gives those of other sequences."""
    digits = {id: named_digits(text) for id, text in entries}
    others = {int(name[1:]) for _, text in entries for name in re.findall(r"A\d{6}", read_entry(text)["name"])}
    known = expressions_of_digits(tool, others.union(*digits.values()), read_entries, folder)
    questions, lines, left_out = [], [], {}
    for id, text in entries:
        facts, _, _ = split_lines(text)
        name = read_entry(text)["name"]
        is_fact = facts and name.startswith(facts[0][:20])
        if not (is_fact and (read := part_and_constant(name))):
            left_out[id] = "not the terms or convergents of one constant"
            continue
        part, constant = read
        found, problems = expressions_in([constant], [constant], known)
        found += [known[other] for other in digits[id] if other in known and known[other] not in found]
        offset, terms = known_terms(id, text)
        if not found:
            left_out[id] = f"no expression ({problems[0] if problems else 'nothing to read'})"
        elif is_too_short(part, terms):
            left_out[id] = "too few known terms"
        else:
            questions.append((id, offset, terms, part, found))
    for (id, offset, *_), answer in zip(questions, fit(tool, questions), strict=True):
        if answer[0] == "fits":
            _, _, expression, what = answer
            lines.append((id, csv_line([f"A{id:06}", offset, "fraction", "", what, "", expression])))
        else:
            left_out[id] = "an expression doesn't fit: " + "; ".join(dict.fromkeys(answer[1:]))
    return lines, left_out


def wanted_ids(what):
    if re.fullmatch(r"A\d{6}(,A\d{6})*", what):
        return {int(id[1:]) for id in what.split(",")}
    family, batch = ("continued-fractions", None) if what == "CF" else families.parse_batch(what)
    if family != "continued-fractions":
        sys.exit("only batches of CF are continued fractions")
    return {id for id, row in families.read_ledger().items() if row.family == family and batch in (None, row.batch)}


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    ids = wanted_ids(sys.argv[3])

    def read_entries(wanted):
        files = [f"seq/A{id // 1000:03}/A{id:06}.seq" for id in sorted(wanted)]
        return sorted(entries_at_head(Path(sys.argv[1]), files)) if files else []

    lines, left_out = rows_for(sys.argv[2], read_entries(ids), read_entries)
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines)} of {len(ids)} sequences, {sum(len(line) for _, line in lines):,} bytes. {len(left_out)} are left out:")
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    for why, found in sorted(reasons.items(), key=lambda item: -len(item[1])):
        print(f"{why}: {' '.join(found)}")
    print("to check them, with check_native --only and then families.py check:")
    print(",".join(f"A{id:06}" for id, _ in sorted(lines)))


if __name__ == "__main__":
    main()
