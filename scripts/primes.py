"""Makes the lines of web/data/tables for searches for primes, from OEIS entries.

usage: python scripts/primes.py path/to/oeisdata path/to/seqcalc path/to/check_native PS-1 [output folder]

It reads the names of the entries of one batch from the current commit of a local clone, or of PS for the whole family, or
of a list such as A000353,A001122. Sequences that are in the C++ code are left out. oeis_primes.py turns a name into one or
more searches in the language of src/native/prime_table.cpp, and BY_HAND has those for names that it can't read.

The program fit_search, from the same build as seqcalc, takes the first one that gives all known terms, so run
fetch_bfiles.py for the batch first. It also looks for the largest n that is practical, and writes it at the end, as in
"last 20000", if it is less than usual for such a search. If a search needs primes above 3.3 * 10^24, no test here proves
that they are prime. Then its status is "unproven". At last, check_native compares every published term. Lines of other
sequences stay as they are.

If a run of the whole family is interrupted, the same command goes on where it stopped, as for power series. Searches in
other sequences, such as "terms A002113", need those to be native, in C++ or in web/data/tables.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  000.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A000353,1,prime,,,,primes; mod 40 7 19 23; prime (p-1)/2
"""

import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import families
import oeis_primes
from digits import compiled_native
from formulas import GROUP, TOO_MUCH, known_terms
from import_oeis import entries_at_head, read_entry
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, write_table

ROOT = Path(__file__).parent.parent
AT_ONCE = 1000  # sequences for one call of check_native

# Names that don't say how to search, or not in a way that oeis_primes.py can read. {A-number: search}
BY_HAND = {
    57: "primes; symbol 5 -1; rank 1 -1 1",  # the entry: the first m with p | F(m) is p + 1
    2036: "primes; give round(p/log(p))",
    2313: "primes; mod 4 1 2",
    2383: "values 1 k^2+k+1",
    2385: "terms A002113",
    2407: "values 1 3*k^2+3*k+1",
    2515: "primes; mod 4 3; prime 2*p+1",
    2646: "form pos 2 1 0 0 0 1",
    2647: "form pos 1 1 0 -1 0 1",  # (x^6 + y^6) / (x^2 + y^2)
    2649: "form pos 1 1 1 1 1 1",  # (x^5 - y^5) / (x - y)
    2650: "form pos 1 1 -1 1 -1 1",  # (x^5 + y^5) / (x + y)
    4087: "primes; give A004086(p)",
    4139: "primes; mod 10 1 3 7 9",
}


def row(id, offset, search, status=""):
    return csv_line([f"A{id:06}", offset, "prime", status, "", "", search])


def chosen(text, family="prime-search", code="PS"):
    """The sequences of PS-1, PS or A000353,A001122, or of another family."""
    ledger = families.read_ledger()
    if text.startswith("A"):
        return {int(name[1:]) for name in text.split(",")}
    if "-" not in text:
        return {id for id, row in ledger.items() if row.family == family and text == code}
    name, batch = families.parse_batch(text)
    return {id for id, row in ledger.items() if row.family == name == family and row.batch == batch}


def fit(tool, questions):
    """{A-number: the columns of the answer of fit_search after it}"""
    command, answers = [str(tool), str(OUTPUT.parent)], {}
    # What is kept for the next run doesn't know if the tables have changed, so it can't have searches in other sequences
    groups = {False: [], True: []}
    for question in questions:
        groups[bool(re.search(r"A\d{6}", " ".join(question[3])))].append(question)
    for group, reuse in ((groups[False], len(groups[False]) > GROUP), (groups[True], False)):
        for start in range(0, len(group), GROUP):
            lines = "".join("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
                            for id, offset, terms, found in group[start:start + GROUP])
            for line in run_or_reuse(command, lines, reuse).splitlines():
                id, *answer = line.split("\t")
                answers[int(id[1:])] = answer
            if len(questions) > GROUP:
                print(f"{len(answers):,} of {len(questions):,} sequences tried", flush=True)
    return answers


def why_not(reasons):
    """The reason that says the most: the others are often about searches that were wrong from the start"""
    for reason in reasons:
        if reason.startswith("needs A"):
            return "needs a sequence that isn't native"
    if TOO_MUCH in reasons:
        return TOO_MUCH
    # what is wrong with a row comes after the row itself
    return "wrong terms" if reasons[0].startswith("wrong at") else reasons[0].rsplit(": ", 1)[-1]


def check(check_native, folder, ids):
    """Which of them give every published term, and what check_native says about the others"""
    passed, failed = set(), {}
    for start in range(0, len(ids), AT_ONCE):
        names = ",".join(f"A{id:06}" for id in ids[start:start + AT_ONCE])
        result = subprocess.run([check_native, "--tables", folder, "--reference", ROOT / "reference",
                                 "--wrong-bfiles", ROOT / "tools" / "wrong_bfiles.csv",
                                 "--wrong-terms", ROOT / "tools" / "wrong_terms.csv", "--only", names],
                                capture_output=True, text=True, encoding="utf-8")
        for line in result.stdout.splitlines():
            if line.startswith("A") and line[1:7].isdigit():
                if line.endswith(" 0 wrong"):
                    passed.add(int(line[1:7]))
                else:
                    failed[int(line[1:7])] = line[9:]
    return passed, failed


def find_searches(tool, entries):
    """({id: (offset, search, status)}, {id: why there is none}) for {id: the entry in the OEIS format}"""
    found, left_out, questions = {}, {}, []
    for id, text in entries.items():
        searches = [BY_HAND[id]] if id in BY_HAND else oeis_primes.searches(read_entry(text)["name"])
        if searches:
            questions.append((id, *known_terms(id, text), searches))
        else:
            left_out[id] = "no search for its name"
    offsets = {id: offset for id, offset, _, _ in questions}
    for id, (result, *answer) in fit(tool, questions).items():
        if result == "fits":
            status, largest, search = answer
            found[id] = (offsets[id], f"{search}; last {largest}" if largest else search, status)
        else:
            left_out[id] = why_not(answer)
    return found, left_out


def checked(check_native, found):
    """The searches that give every published term, and what check_native says about the others"""
    with tempfile.TemporaryDirectory() as folder:
        tables = Path(folder) / "tables"
        shutil.copytree(OUTPUT, tables)  # for the searches in other sequences
        write_table(tables, [(id, row(id, *line)) for id, line in found.items()],
                    stays=lambda row: int(row["sequence"][1:]) not in found)
        passed, wrong = check(check_native, folder, sorted(found))
    failed = {id: "check_native: " + wrong.get(id, "no result") for id in found.keys() - passed}
    return {id: line for id, line in found.items() if id in passed}, failed


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    oeisdata, seqcalc, check_native = sys.argv[1], *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[5]) if len(sys.argv) == 6 else OUTPUT
    ids = chosen(sys.argv[4]) - compiled_native(seqcalc)
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = {}
    for id, text in sorted(entries_at_head(Path(oeisdata), folders)):
        if id in ids and "terms" in read_entry(text):
            entries[id] = text

    found, left_out = find_searches(Path(seqcalc).with_name("fit_search"), entries)
    found, failed = checked(check_native, found)
    left_out.update(failed)
    lines = [(id, row(id, *line)) for id, line in sorted(found.items())]
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines):,} of {len(entries):,} sequences, {sum(len(line) for _, line in lines):,} bytes")
    for source, count in Counter(search.split(";")[0].split()[0] for _, search, _ in found.values()).most_common():
        print(f"  {source}: {count:,}")
    print(f"  unproven: {sum(status == 'unproven' for _, _, status in found.values()):,}")
    print(f"  with a smaller largest n: {sum('; last ' in search for _, search, _ in found.values()):,}")
    print("written: " + ",".join(f"A{id:06}" for id in sorted(found)))
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    print(f"{len(left_out):,} are left out:")
    for why, names in sorted(reasons.items(), key=lambda item: -len(item[1])):
        print(f"  {why}: {' '.join(names[:200])}")


if __name__ == "__main__":
    main()
