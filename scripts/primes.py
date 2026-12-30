"""Makes the lines of web/data/tables for searches for primes, from OEIS entries.

usage: python scripts/primes.py path/to/oeisdata path/to/seqcalc path/to/check_native PS-1 [output folder]

It reads the names of the entries of one batch from the current commit of a local clone, or of PS for the whole family, or
of a list such as A000353,A001122. Sequences that are in the C++ code or in another table are left out. oeis_primes.py
turns a name into one or more searches in the language of src/native/prime_table.cpp, and BY_HAND has those for names that
it can't read.

If a search needs primes above 3.3 * 10^24, no test here proves that they are prime. Then its status is "unproven".

A search is only written if it gives every published term, in the entry and in the b-file (check_native decides that), so
run fetch_bfiles.py for the batch first. Before that, it has to give the first terms within a few seconds, because a wrong
search may go on for very long. Lines of other sequences stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  000.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A000353,1,prime,,,,primes; mod 40 7 19 23; prime (p-1)/2
"""

import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import families
import oeis_primes
from digits import compiled_native
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_table

ROOT = Path(__file__).parent.parent
AT_ONCE = 1000  # sequences for one call of check_native
FIRST_TERMS = 12
SECONDS = 5  # for the first terms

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


TOO_LARGE_FOR_PROOF = "proves that it is prime"  # in the message of prime_table.cpp


def row(id, offset, search, status=""):
    return csv_line([f"A{id:06}", offset, "prime", status, "", "", search])


def chosen(text, family="prime-search", code="PS"):
    """The sequences of PS-1, PS or A000353,A001122, or the same for another family"""
    ledger = families.read_ledger()
    if text.startswith("A"):
        return {int(name[1:]) for name in text.split(",")}
    if "-" not in text:
        return {id for id, row in ledger.items() if row.family == family and text == code}
    name, batch = families.parse_batch(text)
    return {id for id, row in ledger.items() if row.family == name == family and row.batch == batch}


def why_not_first_terms(seqcalc, folder, id, offset, terms):
    """Empty if the search in the tables of this folder gives these terms soon, or why not"""
    last = offset + len(terms) - 1
    result = subprocess.run([seqcalc, f"A{id:06}", f"{offset}..{last}", "--data", folder, "--time", str(SECONDS)],
                            capture_output=True, text=True, encoding="utf-8")
    if result.returncode:
        return result.stderr.strip()
    found = [line.split()[-1] for line in result.stdout.splitlines()]
    return "" if found == list(map(str, terms)) else "wrong"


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


def prime_candidates(id, name):
    return [(search, "") for search in ([BY_HAND[id]] if id in BY_HAND else oeis_primes.searches(name))]


def find_searches(seqcalc, check_native, entries, candidates_of=prime_candidates, make_row=row):
    """({id: (offset, search, status)}, {id: why there is none}) for {id: (name, offset, first terms)}. candidates_of(id,
    name) gives the (search, status) pairs to try, and make_row(id, offset, search, status) the line of the table."""
    found, left_out, candidates = {}, {}, {}
    for id, (name, _, _) in entries.items():
        candidates[id] = candidates_of(id, name)
        if not candidates[id]:
            left_out[id] = "no search for its name"
    while trial := {id: searches.pop(0) for id, searches in candidates.items() if searches and id not in found}:
        with tempfile.TemporaryDirectory() as folder:
            # one table for each, so that one with an error doesn't stop the others
            def try_first(id):
                _, offset, terms = entries[id]
                own = Path(folder) / f"A{id:06}"
                write_table(own / "tables", [(id, make_row(id, offset, *trial[id]))], stays=lambda line: False)
                return why_not_first_terms(seqcalc, own, id, offset, terms)

            with ThreadPoolExecutor() as pool:
                failed = dict(zip(trial, pool.map(try_first, trial)))
            fits = sorted(id for id, why in failed.items() if not why)
            together = Path(folder) / "all"
            write_table(together / "tables", [(id, make_row(id, entries[id][1], *trial[id])) for id in fits],
                        stays=lambda line: False)
            passed, wrong = check(check_native, together, fits)
        failed.update(wrong)
        for id, (search, status) in trial.items():
            if id in passed:
                found[id] = (entries[id][1], search, status)
                left_out.pop(id, None)
                continue
            why = failed[id] or "check_native gave no result"
            left_out[id] = f"{search}: {why}"
            if TOO_LARGE_FOR_PROOF in why:  # the same search, but its terms are unproven
                candidates[id].insert(0, (search, "unproven"))
    return found, left_out


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = sys.argv[1], *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[5]) if len(sys.argv) == 6 else OUTPUT
    ids = chosen(sys.argv[4]) - compiled_native(seqcalc)
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = {}
    for id, text in sorted(entries_at_head(Path(oeisdata), folders)):
        if id in ids and "terms" in (entry := read_entry(text)):
            terms = [int(term) for term in entry["terms"].split(",") if term][:FIRST_TERMS]
            entries[id] = (entry["name"], entry["offset"], terms)

    found, left_out = find_searches(seqcalc, check_native, entries)
    lines = [(id, row(id, *line)) for id, line in sorted(found.items())]
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(lines):,} of {len(entries):,} sequences, {sum(len(line) for _, line in lines):,} bytes")
    for source, count in Counter(search.split(";")[0].split()[0] for _, search, _ in found.values()).most_common():
        print(f"  {source}: {count:,}")
    print(f"  unproven: {sum(status == 'unproven' for _, _, status in found.values()):,}")
    print("written: " + ",".join(f"A{id:06}" for id in sorted(found)))
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    print(f"{len(left_out):,} are left out:")
    for why, names in sorted(reasons.items(), key=lambda item: -len(item[1])):
        print(f"  {why}: {' '.join(names[:200])}")


if __name__ == "__main__":
    main()
