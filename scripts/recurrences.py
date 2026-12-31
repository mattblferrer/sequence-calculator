"""Makes the lines of web/data/tables for the family of linear recurrences.

usage: python scripts/recurrences.py path/to/oeisdata LR-1       batches up to this one

The coefficients are the "signature" in the OEIS entry, read from the current commit of a local clone. One that doesn't
fit the published terms is left out. Those are the terms in the entry and in the b-file, so run fetch_bfiles.py first.
If the OEIS only conjectures the recurrence, another formula in the entry is used, if there is one that it states as a
fact. See oeis_formulas.py for how that is decided.

Output, split by thousands of A-numbers. src/native/tables.cpp reads it:
  000.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A000073,0,recurrence,proven,1 1 1,0 0 1,
           a(n) = c1 a(n-1) + ... + ck a(n-k), and the first terms, up to where it starts to hold. "unproven" if the
           OEIS calls it a conjecture, and has nothing better
           A006172,0,formula,,,,1+F(2*n+1)+(-1)^n*L(n)
           the first terms are those before the formula starts
"""

import csv
import hashlib
import io
import sys
from collections import defaultdict
from math import inf
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry, write_blocks
from fetch_bfiles import read_bfile, wrong_bfiles
from oeis_formulas import best_row, enough, evaluator, formula_row, recurrence_row, terms_needed

ROOT = Path(__file__).parent.parent
OUTPUT = ROOT / "web" / "data" / "tables"
COLUMNS = "sequence", "offset", "kind", "status", "coefficients", "first_terms", "formula"
MOST_TERMS = 3000  # enough to see where a recurrence starts. check_native compares all of them
OWN_ALGORITHM = {32, 45}  # Lucas and Fibonacci numbers, in src/native/recurrences.cpp

# Formulas that are stated as a fact, but in words or in several parts. {A-number: (first terms, formula)}. A formula
# with | has one part for each n mod 2, 3, ... = 0, 1, ...
BY_HAND = {
    5517: ([1, 2], "3*5^((n-3)/3)|5^((n-1)/3)|9*5^((n-5)/3)"),  # the first formula in the entry, from Gutman and Ivic
    11369: ([0, 0], "F(n-1)+1|F(n)+1|1"),  # from David W. Wilson
    114646: ([1], "70*n-93"),
    121453: ([], "3*(5*n-4)|3*(5*n-2)|3*(5*n-2)|3*(5*n-4)"),  # the sines and cosines, for n mod 4
    123167: ([], "2*n-1|4*n-2"),  # from the name
    159715: ([], "2*n*3^(n-2)"),  # with copies = 2
    165686: ([0], "floor((n^3+24*n^2-324*n+1080)/1080+(12-n)*((n%2)/24+((2*n^2+2*n)%3)/18))"),
    213244: ([], "(2^n-1)/5|2^n-1|2^n-1|2^n-1"),  # M/gcd(M, 5), where M = 2^n - 1
    213248: ([], "(2^n-1)/13" + "|2^n-1" * 11),  # M/gcd(M, 13)
    223852: ([], "24*2^n-50*3^n+35*4^n-10*5^n+6^n"),  # the sum, with the Stirling numbers written out
}

# Conjectures that the entry confirms, but not in words that oeis_formulas.py knows for sure. With what it says.
CONFIRMED_BY_HAND = {
    31149: "Robert Israel solves it in the comments. From this follow my formulas below and the G.f.",
    59133: "a(n) = 2*a(n-1) + 6n - 2, from which the formulas follow",
    76737: "This follows from the Somos formula for a(n+2)",
    96231: "the g.f. and the recurrence are now a theorem, no longer conjectures",
    108716: "To verify conjecture, note that the roots of ... are ...",
    126474: "The fact that ... = 0 implies Colin Barker's recursion, and the G.f. follows",
    157093: "For n > 1, a(n) = 18*a(n-1) - a(n-2) - 24, which is stated as a fact, gives the same recurrence",
    173989: "Conjectured by Colin Barker; proved by Max Alekseyev",
    176542: "These conjectures are true (see Fried link)",
    179095: "The conjectures in A179095-A179099 are true",
    185479: "For a proof of both formulas with Lean verification, see the linked note",
    188571: "The conjectures by Barker are true. See link",
    188572: "The conjectures by Mathar are true. See link",
    188573: "The conjectures by Greubel are true. See link",
    201554: "Barker conjectures confirmed using technique similar to A201553",
    203246: "Both conjectures are true. See link",
    208531: "For a proof of these conjectures see the Suzuki (2019) link",
    235089: "In particular, Barker's conjectures are true (see Fried link)",
    236326: "In particular, Barker's conjectures are true (see Fried link)",
    236327: "In particular, Barker's conjectures are true (see Fried link)",
    249457: "proving the conjecture of Colin Barker above",
    249458: "proving the conjecture of Colin Barker above",
    287271: "The g.f. and the recurrence for n > 20 are proved in the Martinez Jaime link",
}

# The opposite: the script would find a formula, but it is the conjecture itself in other words.
UNPROVEN_BY_HAND = {
    55427: "Appears to satisfy a 9-degree polynomial",
    85260: "the b-file, formulas and programs are based on the conjectured, so far apparently unproved recurrence",
}


# These start so late that few known terms are left to check them on. But the entry says where, and that fits.
LATE = {
    71451: "eventually periodic with period 36. The last exception is at n=210",
    94914: "a(n) = 3*a(n-1) - 3*a(n-2) + a(n-3) for 4 <= n <= 1163 and n >= 1167",
}


def by_hand(id, terms, offset):
    first, formula = BY_HAND[id]
    value = evaluator(formula)
    if first + [value(n) for n in range(offset + len(first), offset + len(terms))] != terms:
        sys.exit(f"A{id:06}: the formula in BY_HAND is wrong")
    return "another formula", formula_row(first, formula)


def csv_line(values):
    line = io.StringIO()
    csv.writer(line, lineterminator="\n").writerow(values)
    return line.getvalue()


def longer_list(id, offset, terms, most=MOST_TERMS):
    """The terms from the b-file, or None if there is none, if it is known to be wrong, or if it isn't a longer list of
    the same terms."""
    numbered = None if id in wrong_bfiles() else read_bfile(id, most)
    if numbered is None:
        return None
    longer = [value for n, value in numbered if n >= offset]
    in_order = [n for n, _ in numbered if n >= offset] == list(range(offset, offset + len(longer)))
    return longer if in_order and len(longer) > len(terms) and longer[:len(terms)] == terms else None


def checksum(folder):
    """Changes with every file in the folder"""
    files = sorted(folder.glob("*.csv"))
    return hashlib.sha256(b"\0".join(part for file in files for part in (file.name.encode(), file.read_bytes()))).hexdigest()


def write_table(folder, lines, stays):
    """Writes (id, line) pairs, and keeps the lines in the folder for which stays({column: value}) is true."""
    kept = []
    for path in folder.glob("*.csv"):
        with path.open(encoding="utf-8", newline="") as file:
            kept += [(int(row["sequence"][1:]), csv_line([row[column] for column in COLUMNS]))
                     for row in csv.DictReader(file) if stays(row)]
    if both := {id for id, _ in kept} & {id for id, _ in lines}:
        sys.exit(f"these would be in the table twice: {' '.join(f'A{id:06}' for id in sorted(both))}")
    write_blocks(folder, sorted(kept + lines), suffix=".csv", header=csv_line(COLUMNS))


def largest_of(row):
    """The largest n of a row. A formula without one is quick for every n, and other kinds of rows have none."""
    numbers = row["coefficients"].split() if row["kind"] in ("series", "formula", "transform") else []
    return int(numbers[-1]) if numbers else inf


def write_better(folder, lines, ids, kind):
    """For a family whose rows come from two scripts: writes the lines, which are all of this kind, in place of the rows
    of the kind that these sequences have. If one has a row of another kind, the one with the larger n is kept. Returns
    the A-numbers of the lines that were written."""
    others = {}
    for path in folder.glob("*.csv"):
        with path.open(encoding="utf-8", newline="") as file:
            others |= {int(row["sequence"][1:]): largest_of(row) for row in csv.DictReader(file) if row["kind"] != kind}
    better = [(id, line) for id, line in lines
              if id not in others or largest_of(dict(zip(COLUMNS, next(csv.reader([line]))))) > others[id]]
    written = {id for id, _ in better}

    def stays(row):
        id = int(row["sequence"][1:])
        return id not in ids or row["kind"] != kind and id not in written

    write_table(folder, better, stays)
    return sorted(written)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    family, last = families.parse_batch(sys.argv[2])
    if family != "linear-recurrences":
        sys.exit("only batches of LR have linear recurrences")
    ids = {id for id, row in families.read_ledger().items() if row.family == family and row.batch <= last}
    replaced = set(ids)
    ids -= OWN_ALGORITHM
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})

    lines, reasons = [], defaultdict(list)
    for id, text in sorted(entries_at_head(Path(sys.argv[1]), folders)):
        if id not in ids:
            continue
        coefficients, entry = families.read_entry(text)["signature"], read_entry(text)
        terms, offset = [int(term) for term in entry["terms"].split(",")], entry["offset"]
        terms = longer_list(id, offset, terms) or terms
        if not enough(terms_needed(coefficients, terms), terms) and id not in LATE:
            reasons["left out, because it doesn't fit the published terms"].append(id)
            continue
        if id in BY_HAND:
            why, row = by_hand(id, terms, offset)
        elif id in CONFIRMED_BY_HAND or id in UNPROVEN_BY_HAND:
            why, basis = ("conjecture confirmed", "proven") if id in CONFIRMED_BY_HAND else ("unproven", "unproven")
            row = recurrence_row(basis, coefficients, terms[:terms_needed(coefficients, terms)])
        else:
            why, row = best_row(text, coefficients, terms, offset)
        reasons[why].append(id)
        lines.append((id, csv_line([f"A{id:06}", offset, *row])))

    write_table(OUTPUT, lines, stays=lambda row: int(row["sequence"][1:]) not in replaced)
    print(f"{len(lines)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    for why, found in sorted(reasons.items(), key=lambda item: -len(item[1])):
        examples = "" if why == "listed as a fact" else " ".join(f"A{id:06}" for id in found[-20:])
        print(f"{why}: {len(found)} {examples}")


if __name__ == "__main__":
    main()
