"""Makes web/data/recurrences, the table of the linear recurrences that the calculator uses.

usage: python scripts/recurrences.py path/to/oeisdata LR-1       batches up to this one

The coefficients are the "signature" in the OEIS entry, read from the current commit of a local clone. One that doesn't
fit the published terms, with at least 5 to spare, is left out. Whether it is proven is also what the OEIS says: it is
"unproven" if the entry calls the recurrence or the generating function a conjecture, or empirical, and doesn't mention a
proof.

Output, split by thousands of A-numbers:
  000.txt  "A000073 offset proven c1,c2,...,ck term,term,..." per line: a(n) = c1 a(n-1) + ... + ck a(n-k), and the
           first terms, up to where it starts to hold
"""

import re
import sys
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry, write_blocks

ROOT = Path(__file__).parent.parent
OUTPUT = ROOT / "web" / "data" / "recurrences"
SPARE = 5
OWN_ALGORITHM = {32, 45}  # Lucas and Fibonacci numbers, in src/native/recurrences.cpp

DOUBT = re.compile(r"\b(conjectur|empiric|apparent|appears|seems)", re.IGNORECASE)
PROOF = re.compile(r"\b(proof|prove[dns]?\b|confirm|is true|is correct|follows from)", re.IGNORECASE)
RECURRENCE = re.compile(r"a\(n\) *= *[^;.]*a\(n *- *\d+\)|\bg\. ?f\.|generating function|recurrence|signature",
                        re.IGNORECASE)


def is_conjecture(text):
    """Does the entry only conjecture its recurrence? If in doubt, yes."""
    conjectured = in_block = False
    for line in text.splitlines():
        if line[:2] not in ("%C", "%F", "%H"):
            continue
        doubt = bool(DOUBT.search(line))
        if "(Start)" in line:  # "Conjectures from ...: (Start)" goes for all lines up to "(End)"
            in_block = doubt
        doubt = doubt or in_block
        if "(End)" in line:
            in_block = False
        if doubt and RECURRENCE.search(line):
            if PROOF.search(line):
                return False
            # titles of papers have these words too, so only the link with the signature counts
            conjectured = conjectured or line[:2] != "%H" or "signature" in line
    return conjectured


def terms_needed(coefficients, terms):
    """How many of the first terms have to be given, so that the recurrence gives all the others."""
    k = len(coefficients)
    for i in range(len(terms) - 1, k - 1, -1):
        if terms[i] != sum(c * terms[i - j] for j, c in enumerate(coefficients, 1)):
            return i + 1
    return k


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    family, last = families.parse_batch(sys.argv[2])
    if family != "linear-recurrences":
        sys.exit("only batches of LR have linear recurrences")
    ids = {id for id, row in families.read_ledger().items() if row.family == family and row.batch <= last}
    ids -= OWN_ALGORITHM
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})

    lines, unproven, left_out = [], [], []
    for id, text in sorted(entries_at_head(Path(sys.argv[1]), folders)):
        if id not in ids:
            continue
        coefficients, entry = families.read_entry(text)["signature"], read_entry(text)
        terms = [int(term) for term in entry["terms"].split(",")]
        given = terms_needed(coefficients, terms)
        if len(terms) - given < SPARE:
            left_out.append(f"A{id:06}")
            continue
        basis = "unproven" if is_conjecture(text) else "proven"
        if basis == "unproven":
            unproven.append(f"A{id:06}")
        lists = [",".join(map(str, numbers)) for numbers in (coefficients, terms[:given])]
        lines.append((id, f"A{id:06} {entry['offset']} {basis} {lists[0]} {lists[1]}\n"))

    write_blocks(OUTPUT, lines)
    print(f"{len(lines)} recurrences, {sum(len(line) for _, line in lines):,} bytes")
    print(f"unproven: {len(unproven)} {' '.join(unproven[:20])}")
    print(f"left out, because they don't fit the published terms: {len(left_out)} {' '.join(left_out[:20])}")


if __name__ == "__main__":
    main()
