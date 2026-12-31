"""Makes the lines of web/data/tables for the family VS, least and largest, from OEIS entries.

usage: python scripts/values.py path/to/oeisdata path/to/seqcalc path/to/check_native VS-1 [output folder]

It reads the names of the entries of one batch from the current commit of a local clone, or of VS for the whole family, or
of a list such as A000015,A002373. Sequences that are in the C++ code are left out. oeis_values.py turns a name into one or
more searches in the language of src/native/value_table.cpp, and BY_HAND has those for names that it can't read. Some of
them are a formula or a search for primes instead, in the languages of formulas.cpp and prime_table.cpp.

A line is only written if it gives every published term, in the entry and in the b-file (check_native decides that), so
run fetch_bfiles.py for the batch first. Before that, it has to give the first terms within a few seconds, because a wrong
search may go on for very long. Lines of other sequences stay as they are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  000.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A002373,3,value,,,,least prime k >= 3; prime 2*n-k
"""

import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import oeis_values
from digits import compiled_native
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_table
from search_tables import Kind, check, chosen

FIRST_TERMS = 12
SECONDS = 5  # for the first terms

# The suborder of b mod m = b n + 1: the least e >= 1 with b^e = 1 or -1 mod m. If b^e = -1 for some e, then e is half the
# order. Otherwise it is the order. For m = 1, it is 1.
SUBORDER = "if(powmod({b},floor(order({b},{m})/2),{m})={m}-1,max(1,floor(order({b},{m})/2)),order({b},{m}))"

# the least y >= 1 where c p + d y^2 is a square, for the primes p of a search
LEAST_Y = "least(j=1,issquare({c}*p+{d}*j^2))"


def formula(text, first="", largest=""):
    """A formula, or a recurrence from the first terms that needs the largest n"""
    return ("formula", first, text, str(largest))


def primes(text):
    return ("prime", "", text, "")


# Names that don't say how to search, or not in a way that oeis_values.py can read. {A-number: search}. A tuple is a line of
# another kind: (kind, first terms, formula, coefficients).
BY_HAND = {
    15: "least k >= n; if A001221(k)<=1",  # a prime power, or 1
    423: formula("least(k=a(n-1)+1,ways(k,i<j,a(i)*a(j))>0)", "2 3", 1000),
    437: "first A000164(k) from 0",  # A000164 counts the ways as sums of 3 squares with 0
    531: formula("((2*n+1)!/(n!)^2-4^n)/2"),
    # 2^k up to the least k with 2^(n-k) <= k, and 2^(2^(n-k)) - 1 from there on
    802: formula("2^least(k=max(0,n-40),2^(n-k)<=k)-1+sum(j=0,n-least(k=max(0,n-40),2^(n-k)<=k),2^(2^j)-1)"),
    1115: formula("A001037(n)+sum(k=1,floor(n/2),A001037(k))"),
    1390: "least k >= 1; if order(k,A000040(n))=max(1,(A000040(n)-1)/2)",  # the order of a generator of the squares
    1918: "least k >= 1; if order(k,A000040(n))=A000040(n)-1",
    2120: formula("(-1)^(n+1)*n*isprime(n)-a(n-2)+sum(k=3,n-1,isprime(k)*a(n-k))", "0 -2", 2000),
    # the sum is over the odd primes, so the sign follows the program and the terms of the entry, not its words
    2123: formula("n*isprime(n)-sum(k=3,n-1,isprime(k)*a(n-k))", "0 0", 2000),
    2199: "least k >= 1; if order(-k,A000040(n))=A000040(n)-1",
    # the primes x^2 - 2 y^2 are 2 and those that are 1 or 7 mod 8. x is the least when y is
    2334: primes("primes; mod 8 1 2 7; give floor(sqrt(p+2*" + LEAST_Y.format(c=1, d=2) + "^2))"),
    2335: primes("primes; mod 8 1 2 7; give " + LEAST_Y.format(c=1, d=2)),
    # the odd primes where 5 is a square: 5, and those that are 1 or 4 mod 5
    2342: primes("primes; mod 10 1 5 9; give floor(sqrt(4*p+5*" + LEAST_Y.format(c=4, d=5) + "^2))"),
    2343: primes("primes; mod 10 1 5 9; give " + LEAST_Y.format(c=4, d=5)),
    2373: "least prime k >= 3; prime 2*n-k",
    2374: "greatest prime k <= n; prime 2*n-k",
    2467: formula("n*a(n-1)-(-1)^n", "0", 10000),
    2661: formula("ceiling(binomial(n+1,floor((n+1)/2))/2)"),
    2868: formula("if(n=0,1,maxof(k=1,n,n!*binomial(n-1,k-1)/k!))"),  # the largest Lah number of the row
    2869: formula("if(n=0,1,maxof(k=1,n,k!*stirling2(n,k)))"),
    2870: formula("maxof(k=1,n,stirling2(n,k))"),
    2938: formula("min(n^3-floor(sqrt(n^3))^2,(floor(sqrt(n^3))+1)^2-n^3)"),  # the distance to the nearest square
    # Alspach and Berggren, Theorem 5 in the entry, from the first 7 terms
    198: formula("if(n%9%3=0,3^(n/3)*a(n/3),if(or(n%9=1,or(n%9=2,n%9=4)),a(n-1),if(n%9=5,max(a(n-2),max(5*a(n-5),"
                 "21*a(n-7))),if(n%9=7,21*a(n-7),max(a(n-1),5*a(n-5))))))", "1 1 3 3 5 9 21", 10000),
}
for base, id in zip(range(2, 12), range(3558, 3568)):  # A003558 to A003567: b^e = 1 or -1 mod b n + 1
    BY_HAND[id] = formula(SUBORDER.format(b=base, m=f"({base}*n+1)"))


def row(id, offset, search):
    kind, first, text, coefficients = search if isinstance(search, tuple) else ("value", "", search, "")
    return csv_line([f"A{id:06}", offset, kind, "", coefficients, first, text])


def why_not_first_terms(seqcalc, folder, id, offset, terms):
    """Empty if the search in the tables of this folder gives these terms soon, or why not"""
    last = offset + len(terms) - 1
    result = subprocess.run([seqcalc, f"A{id:06}", f"{offset}..{last}", "--data", folder, "--time", str(SECONDS)],
                            capture_output=True, text=True, encoding="utf-8")
    if result.returncode:
        return result.stderr.strip()
    found = [line.split()[-1] for line in result.stdout.splitlines()]
    return "" if found == list(map(str, terms)) else "wrong"


def find_searches(seqcalc, check_native, entries):
    """({id: (offset, search)}, {id: why there is none}) for {id: (name, offset, first terms)}"""
    found, left_out, candidates = {}, {}, {}
    for id, (name, _, _) in entries.items():
        candidates[id] = [BY_HAND[id]] if id in BY_HAND else oeis_values.searches(name)
        if not candidates[id]:
            left_out[id] = "no search for its name"
    while trial := {id: searches.pop(0) for id, searches in candidates.items() if searches and id not in found}:
        with tempfile.TemporaryDirectory() as folder:
            # one table for each, so that one with an error doesn't stop the others
            def try_first(id):
                _, offset, terms = entries[id]
                own = Path(folder) / f"A{id:06}"
                write_table(own / "tables", [(id, row(id, offset, trial[id]))], stays=lambda line: False)
                return why_not_first_terms(seqcalc, own, id, offset, terms)

            with ThreadPoolExecutor() as pool:
                failed = dict(zip(trial, pool.map(try_first, trial)))
            fits = sorted(id for id, why in failed.items() if not why)
            together = Path(folder) / "all"
            write_table(together / "tables", [(id, row(id, entries[id][1], trial[id])) for id in fits],
                        stays=lambda line: False)
            passed, wrong = check(check_native, together, fits)
        failed.update(wrong)
        for id, search in trial.items():
            if id in passed:
                found[id] = (entries[id][1], search)
                left_out.pop(id, None)
            else:
                left_out[id] = f"{search}: {failed[id] or 'check_native gave no result'}"
    return found, left_out


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = sys.argv[1], *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[5]) if len(sys.argv) == 6 else OUTPUT
    ids = chosen(sys.argv[4], Kind("value", "value-search", "VS", BY_HAND, oeis_values.searches)) - compiled_native(seqcalc)
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = {}
    for id, text in sorted(entries_at_head(Path(oeisdata), folders)):
        if id in ids and "terms" in (entry := read_entry(text)):
            terms = [int(term) for term in entry["terms"].split(",") if term][:FIRST_TERMS]
            entries[id] = (entry["name"], entry["offset"], terms)

    found, left_out = find_searches(seqcalc, check_native, entries)
    lines = [(id, row(id, *line)) for id, line in sorted(found.items())]
    write_table(output, lines, stays=lambda line: int(line["sequence"][1:]) not in ids)
    print(f"{len(lines):,} of {len(entries):,} sequences, {sum(len(line) for _, line in lines):,} bytes")
    kinds = Counter(search[0] if isinstance(search, tuple) else search.split()[0] for _, search in found.values())
    for kind, count in kinds.most_common():
        print(f"  {kind}: {count:,}")
    print("written: " + ",".join(f"A{id:06}" for id in sorted(found)))
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    print(f"{len(left_out):,} are left out:")
    for why, names in sorted(reasons.items(), key=lambda item: -len(item[1])):
        print(f"  {why}: {' '.join(names[:200])}")


if __name__ == "__main__":
    main()
