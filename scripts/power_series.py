"""Makes the lines of web/data/tables for a batch of power series, from the generating functions in the OEIS entries.

usage: python scripts/power_series.py path/to/oeisdata path/to/fit_series SR-2 [output folder]
       python scripts/power_series.py path/to/oeisdata path/to/fit_series SR [output folder]     all batches of SR
       PT or PW in place of SR does the partitions, or the permutations and words. formulas.py makes rows for those too,
       and the one with the larger n is kept
       With A002288,A007332 in place of the batch, it does only those

It reads the entries from the current commit of a local clone. oeis_series.py translates the generating functions that
they state as a fact, and the program fit_series (made by the native build) keeps one that gives every known
term. Those are the terms in the entry and in the b-file, so run fetch_bfiles.py for the batch first. A sequence without
such a generating function is left out, and the script says why. Lines of other sequences stay as they are.

All batches together take about 3 hours. The answers of fit_series are kept in reference/fitted, so if the run is
interrupted, the next one goes on from there. They only count for exactly the same program and the same questions.

Some generating functions use another sequence that the calculator has no algorithm for. If that one has a generating
function itself, it is put in instead of the A-number. That comes from the same run, from its line in web/data/tables, or from its
entry.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  009.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A009006,0,series,,1 1 0 500,,1+tan(x)
           factorials, step, shift and the largest n: a(n) is the coefficient of x^m times m!^factorials, for
           m = step*n + shift. The language of the formula is explained in src/native/generating_functions.hpp
"""

import csv
import hashlib
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import families
from digits import beside, compiled_native
from fetch_bfiles import OUTPUT as BFILES
from import_oeis import entries_at_head, read_entry
from oeis_series import suggestions
from recurrences import OUTPUT, csv_line, longer_list, write_better, write_table

MOST_TERMS = 20000  # of a b-file. check_native compares all of them
MOST_CHARACTERS = 1500  # of a formula with others put into it
DEEPEST = 2  # sequences that are used by those that are used
GROUP = 500  # sequences for one run of fit_series, so that a long run shows how far it is
FITTED = Path(__file__).parent.parent / "reference" / "fitted"  # the answers for the groups of long runs
SHARED = ("PT", "PW")  # formulas.py makes rows for these families too
NOT_THERE = "a sequence in the formula isn't there"
TOO_SHORT = "too much work to get to the end of the b-file"
# One term takes about a minute, but fit_series counts less work. The first two have binomial(n^2, k^2) and
# binomial(n k, k^2), the others products over three numbers, such as 1 + x^(n^2 + k^2 + m^2)
TOO_SLOW = {206851, 228905, 321429, 321432}
USED = re.compile(r"A(\d{6})")
# The exponential generating function of a sequence, as series_writer.py writes it
EXPONENTIAL = re.compile(r"sum\(n=0,A(\d{6})\(n\)\*x\^n/n!\)")
# Generating functions that oeis_series.py can't read, in the form of its suggestions: factorials, step, shift, formula
BY_HAND = {
    # its name, with u1 = eta(q)^8 and u4 = 32 x eta(q^4)^8 put in, and the power of x that eta(q) leaves out
    226010: "0 1 0 x*eta(x)^8*(eta(x)^8+32*x*eta(x^4)^8)*(eta(x)^16-64*x*eta(x)^8*eta(x^4)^8-1024*x^2*eta(x^4)^16)"
            "/eta(x^2)^4",
}


def known_terms(id, text, used_by_another=False):
    """(offset, terms), from the b-file if it has more. The entry is enough for a sequence that another one uses,
    because the terms of that other one are all compared."""
    entry = read_entry(text)
    terms = [int(term) for term in entry["terms"].split(",")]
    longer = None if used_by_another else longer_list(id, entry["offset"], terms, MOST_TERMS)
    return entry["offset"], longer or terms


def end_of_bfile(id):
    """The last n in the b-file, which can have more than MOST_TERMS, or None if there is no b-file."""
    path, last = BFILES / f"b{id:06}.txt", None
    if path.exists():
        with path.open(encoding="utf-8", errors="replace") as lines:
            for line in lines:
                words = line.split("#")[0].split(maxsplit=1)
                last = int(words[0]) if len(words) == 2 else last
    return last


def up_to(numbers, last):
    """The numbers of a row, or None if its largest n is before the last one in the b-file. fit_series only gets
    MOST_TERMS terms, so if a few are missing, such as n = 20000 after 0 to 19999, that isn't more work."""
    *others, largest = numbers.split()
    if last is None or last <= int(largest):
        return numbers
    return " ".join([*others, str(last)]) if last <= 1.01 * int(largest) else None


def run_or_reuse(command, text, reuse, arguments=None, state=b""):
    """What the program prints. With reuse, it is kept in a file for the next time. If an argument is a folder, the answer
    also depends on what is in it, so arguments then says what to compare instead, such as a checksum. state: what else
    it depends on"""
    program = Path(command[0]).read_bytes() if reuse else b""
    compared = command[1:] if arguments is None else arguments
    parts = [program, *map(str.encode, compared), text.encode(), *[state] * bool(state)]
    checksum = hashlib.sha256(b"\0".join(parts)).hexdigest()
    kept = FITTED / f"{checksum}.txt"
    if reuse and kept.exists():
        return kept.read_text(encoding="utf-8")
    output = subprocess.run(command, input=text, check=True, capture_output=True, text=True, encoding="utf-8").stdout
    if reuse:
        FITTED.mkdir(parents=True, exist_ok=True)
        unfinished = kept.with_suffix(".new")
        unfinished.write_text(output, encoding="utf-8")
        unfinished.replace(kept)
    return output


def fit(tool, questions, quick=False):
    """The answers of fit_series, as lists of its columns after the A-number. quick: without looking for the largest n"""
    command = [str(Path(tool).resolve())] + ["--quick"] * quick
    long, answers = len(questions) > GROUP, []
    for start in range(0, len(questions), GROUP):
        lines = ["\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
                 for id, offset, terms, found in questions[start:start + GROUP]]
        answers += [line.split("\t")[1:] for line in run_or_reuse(command, "".join(lines), long).splitlines()]
        if long:
            print(f"{len(answers):,} of {len(questions):,} sequences tried", flush=True)
    return answers


# ---- the other sequences in a formula ----

def from_recurrence(offset, coefficients, first_terms):
    """The generating function of a(n) = c1 a(n-1) + ..., which holds after the first terms"""
    below = [1] + [-c for c in coefficients]
    terms = [0] * offset + first_terms
    above = [sum(below[i] * terms[n - i] for i in range(min(n + 1, len(below)))) for n in range(len(terms))]
    top, bottom = ("+".join(f"({c})*x^{i}" for i, c in enumerate(side) if c) or "0" for side in (above, below))
    return f"({top})/({bottom})"


def as_series(numbers, formula):
    """(sum of a(n) x^n, sum of a(n) x^n/n!) for a line of a table, or None if it isn't as simple as that"""
    factorials, step, shift = map(int, numbers.split()[:3])
    if step != 1 or re.search(r"N|numerator|denominator", formula):
        return None
    ordinary = f"scaled({formula},n!)" if factorials else f"({formula})"
    if shift:
        ordinary = f"({ordinary}/x^{shift})"
    return ordinary, f"({formula})" if factorials and not shift else f"scaled({ordinary},1/n!)"


def in_tables(ids, folder=OUTPUT):
    """{A-number: as_series} for those that have a line in a table already"""
    found = {}
    for block in sorted({id // 1000 for id in ids}):
        path = folder / f"{block:03}.csv"
        if not path.exists():
            continue
        with path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file):
                id = int(row["sequence"][1:])
                if id not in ids:
                    continue
                if row["kind"] == "series":
                    found[id] = as_series(row["coefficients"], row["formula"])
                elif row["kind"] == "recurrence" and row["status"] == "proven":
                    coefficients, first = row["coefficients"].split(), row["first_terms"].split()
                    formula = from_recurrence(int(row["offset"]), [int(c) for c in coefficients],
                                              [int(term) for term in first])
                    found[id] = formula, f"scaled({formula},1/n!)"
    return {id: series for id, series in found.items() if series}


def put_in(made, series):
    """A suggestion with the series of other sequences in it, or None if that isn't possible"""
    made = EXPONENTIAL.sub(lambda match: series[int(match[1])][1] if int(match[1]) in series else match[0], made)
    made = re.sub(r"A(\d{6})(?!\()",
                  lambda match: series[int(match[1])][0] if int(match[1]) in series else match[0], made)
    return made if len(made) <= MOST_CHARACTERS else None


def from_entries(tool, ids, read_entries, depth):
    """{A-number: as_series} for those that have a generating function in their entry"""
    answers = answers_for(tool, read_entries(ids), read_entries, depth) if ids else []
    return {id: series for id, _, answer in answers
            if answer[0] == "fits" and (series := as_series(answer[2], answer[3]))}


def with_others(tool, questions, answers, read_entries, depth):
    """The answers again, where the first ones failed because of sequences that aren't there. It takes several rounds,
    because a sequence that fits now can be what another one needs."""
    place = {id: i for i, (id, *_) in enumerate(questions)}
    others, looked_up, tried = {}, set(), {}
    while True:
        missing = [i for i, answer in enumerate(answers) if answer[0] == "none" and NOT_THERE in answer[1:]]
        used = {int(id) for i in missing for made in questions[i][3] for id in USED.findall(made)}
        new = used - place.keys() - looked_up
        looked_up |= new
        found = in_tables(new)
        others |= found | (from_entries(tool, new - found.keys(), read_entries, depth - 1) if depth else {})
        fitting = {id: as_series(*answers[place[id]][2:4]) for id in used & place.keys()
                   if answers[place[id]][0] == "fits"}
        series = others | {id: both for id, both in fitting.items() if both}
        again = []
        for i in missing:
            id, offset, terms, suggested = questions[i]
            changed = [made for before in suggested if (made := put_in(before, series)) and made != before]
            if changed and changed != tried.get(i):
                tried[i] = changed
                again.append((i, (id, offset, terms, changed)))
        if not again:
            return answers
        better = fit(tool, [question for _, question in again], depth < DEEPEST)
        for (i, _), answer in zip(again, better, strict=True):
            if answer[0] == "fits":
                answers[i] = answer


def answers_for(tool, entries, read_entries, depth=DEEPEST):
    """[(A-number, offset, the answer of fit_series)]. read_entries(ids) gives the entries of other sequences"""
    found, questions = [], []
    for id, text in entries:
        offset, terms = known_terms(id, text, depth < DEEPEST)
        if made := [BY_HAND[id]] if id in BY_HAND else suggestions(text, terms, offset):
            questions.append((id, offset, terms, made))
        else:
            found.append((id, offset, ["none", "no generating function that can be read"]))
    if questions:
        answers = with_others(tool, questions, fit(tool, questions, depth < DEEPEST), read_entries, depth)
        found += [(id, offset, answer) for (id, offset, _, _), answer in zip(questions, answers, strict=True)]
    return sorted(found)


def rows_for(tool, entries, read_entries=lambda ids: []):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, its text in the OEIS format)]"""
    lines, left_out = [], {}
    for id, offset, answer in answers_for(tool, entries, read_entries):
        if answer[0] == "fits":
            _, _, numbers, formula = answer
            if id in TOO_SLOW:
                left_out[id] = "too much work"
                continue
            if (numbers := up_to(numbers, end_of_bfile(id))) is None:
                left_out[id] = TOO_SHORT
                continue
            lines.append((id, csv_line([f"A{id:06}", offset, "series", "", numbers, "", formula])))
        else:
            left_out[id] = answer[1]
    return lines, left_out


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than the 4,300 digits that Python allows by default
    if re.fullmatch(r"A\d{6}(,A\d{6})*", sys.argv[3]):
        ids = {int(id[1:]) for id in sys.argv[3].split(",")}
    elif sys.argv[3] == "SR":
        ids = {id for id, row in families.read_ledger().items() if row.family == "series"}
    elif sys.argv[3] in SHARED:
        family = families.parse_family(sys.argv[3])
        ids = {id for id, row in families.read_ledger().items() if row.family == family}
        if sys.argv[3] == "PW":  # those of PW-1 in C++ stay out of the tables, also before a full check has seen them
            ids -= compiled_native(beside(sys.argv[2], "seqcalc"))
    else:
        batch = families.parse_batch(sys.argv[3])
        if batch[0] != "series":
            sys.exit("only batches of SR are power series, and PT and PW as a whole")
        ids = {id for id, row in families.read_ledger().items() if (row.family, row.batch) == batch}

    def read_entries(wanted):
        folders = sorted({f"seq/A{id // 1000:03}" for id in wanted})  # a list of files can be too long for a command
        return sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in wanted)

    lines, left_out = rows_for(sys.argv[2], read_entries(ids), read_entries)
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    output.mkdir(parents=True, exist_ok=True)
    if sys.argv[3] in SHARED:
        written = set(write_better(output, lines, ids, "series"))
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
