"""Makes the lines of web/data/tables for the family of linear recurrences.

usage: python scripts/recurrences.py path/to/oeisdata LR-1       batches up to this one

The coefficients are the "signature" in the OEIS entry, read from the current commit of a local clone. One that doesn't
fit the published terms is left out. Those are the terms in the entry and in the b-file, so run fetch_bfiles.py first.
If the OEIS only conjectures the recurrence, another formula in the entry is used, if there is one that it states as a
fact. See oeis_formulas.py for how that is decided.

Output, split by thousands of A-numbers. src/native/tables.cpp reads it:
  000.txt  "A000073 0 recurrence proven c1,c2,...,ck term,term,...": a(n) = c1 a(n-1) + ... + ck a(n-k), and the first
           terms, up to where it starts to hold. "unproven" if the OEIS calls it a conjecture, and has nothing better
           "A006172 0 formula - 1+F(2*n+1)+(-1)^n*L(n)": the terms before the formula starts, or "-", and the formula
"""

import sys
from collections import defaultdict
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry, write_blocks
from fetch_bfiles import read_bfile
from oeis_formulas import best_row, enough, evaluator, recurrence_row, terms_needed

ROOT = Path(__file__).parent.parent
OUTPUT = ROOT / "web" / "data" / "tables"
MOST_TERMS = 3000  # enough to see where a recurrence starts. check_native compares all of them
OWN_ALGORITHM = {32, 45}  # Lucas and Fibonacci numbers, in src/native/recurrences.cpp

# Formulas that are stated as a fact, but in words or in several parts. {A-number: (first terms, formula)}. A formula
# with | has one part for each n mod 2, 3, ... = 0, 1, ...
BY_HAND = {
    5517: ([1, 2], "3*5^((n-3)/3)|5^((n-1)/3)|9*5^((n-5)/3)"),  # the first formula in the entry, from Gutman and Ivic
    11369: ([0, 0], "F(n-1)+1|F(n)+1|1"),  # from David W. Wilson
}

# Conjectures that the entry confirms, but not in words that oeis_formulas.py knows.
CONFIRMED_BY_HAND = {
    31149,  # Robert Israel solves it in the comments: "From this follow my formulas below and the G.f."
}


def by_hand(id, terms, offset):
    first, formula = BY_HAND[id]
    value = evaluator(formula)
    if first + [value(n) for n in range(offset + len(first), offset + len(terms))] != terms:
        sys.exit(f"A{id:06}: the formula in BY_HAND is wrong")
    return "another formula", f"formula {','.join(map(str, first)) or '-'} {formula}"


def longer_list(id, offset, terms):
    """The terms from the b-file, or None if there is none, or if it isn't a longer list of the same terms."""
    numbered = read_bfile(id, MOST_TERMS)
    if numbered is None:
        return None
    longer = [value for n, value in numbered if n >= offset]
    in_order = [n for n, _ in numbered if n >= offset] == list(range(offset, offset + len(longer)))
    return longer if in_order and len(longer) > len(terms) and longer[:len(terms)] == terms else None


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    family, last = families.parse_batch(sys.argv[2])
    if family != "linear-recurrences":
        sys.exit("only batches of LR have linear recurrences")
    ids = {id for id, row in families.read_ledger().items() if row.family == family and row.batch <= last}
    ids -= OWN_ALGORITHM
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})

    lines, reasons = [], defaultdict(list)
    for id, text in sorted(entries_at_head(Path(sys.argv[1]), folders)):
        if id not in ids:
            continue
        coefficients, entry = families.read_entry(text)["signature"], read_entry(text)
        terms, offset = [int(term) for term in entry["terms"].split(",")], entry["offset"]
        terms = longer_list(id, offset, terms) or terms
        if not enough(terms_needed(coefficients, terms), terms):
            reasons["left out, because it doesn't fit the published terms"].append(id)
            continue
        if id in BY_HAND:
            why, row = by_hand(id, terms, offset)
        elif id in CONFIRMED_BY_HAND:
            why = "conjecture confirmed"
            row = recurrence_row("proven", coefficients, terms[:terms_needed(coefficients, terms)])
        else:
            why, row = best_row(text, coefficients, terms, offset)
        reasons[why].append(id)
        lines.append((id, f"A{id:06} {offset} {row}\n"))

    write_blocks(OUTPUT, lines)
    print(f"{len(lines)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    for why, found in sorted(reasons.items(), key=lambda item: -len(item[1])):
        examples = "" if why == "listed as a fact" else " ".join(f"A{id:06}" for id in found[-20:])
        print(f"{why}: {len(found)} {examples}")


if __name__ == "__main__":
    main()
