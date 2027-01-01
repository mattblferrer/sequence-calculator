"""Makes lines of web/data/tables for partitions with a rule for their parts, from the names of OEIS entries.

usage: python scripts/partition_rules.py path/to/oeisdata path/to/seqcalc path/to/check_native [output folder]

It reads the entries of the family PT from the current commit of a local clone, except those that are in the C++ code or
have a line of another kind. oeis_partitions.py turns a name such as "Number of partitions of n into distinct odd primes"
into one or more rules, in the language of src/native/part_rules.hpp, and BY_HAND has those for names that it can't read.

A line is only written if it gives every published term, in the entry and in the b-file (check_native decides that), so
get the b-files first, with the command in docs/notes/PT.md. Run it after power_series.py, formulas.py and transforms.py,
because it leaves their lines as they are. Parts such as the Ulam numbers need the line of that sequence in the tables.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  035.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A035625,0,partition,,20000,,"parts=1 mod 4 and 3 mod 4"
The number is the largest n, see largest_n.
"""

import csv
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import families
import oeis_partitions
from digits import compiled_native
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_table
from search_tables import check
from walks import last_published

# Names that can't be read, or that don't say all of it
BY_HAND = {
    1935: "parts=not 0 mod 4",  # no even part is repeated
    210779: "parts=2^k where k<=1024+0*n;of=2^n",  # with n, because the engine has a quick method for that
    52335: "times=m<=k",  # at most k copies of k
    303942: "parts=k^2;times=m^2<=k",  # at most k copies of k^2
    6477: "parts=1 mod 2 and 0 mod 2",
    7000: "parts=A000045;kinds=2,1",
    76739: "parts=A000045;order=composition",
    83751: "parts=if k>1;count>=2",
    85811: "parts=if k>1;with=3",
    102420: "parts=1,2,3,4,5;count=5",
    102422: "parts=1,2,3,4,5;count<=5",
    107379: "parts=if k<=n;of=(n^2-n)/2",  # n odd parts: take 1 from each, and halve the rest
    115584: "times=(m=0)+(m>k)>0",
    117275: "parts=if k>1;times=if(k%2=0,m<=1,1)",
    117958: "parts=1 mod 2;times=(m=0)+(m%2=1)>0",
    131945: "times=if(k%2=1,m<=2,1)",
    134337: "parts=if (k%2=1)*(A008683(k)<>0);each=1",
    209037: "parts=if 3*k>n-3",  # n/3 is rounded down
    286330: "parts=if A008683(k)<>0;count=if(j=0,0,A008683(j)<>0)",
}

# The time limit here. check_native allows 60, but close to that, a row would pass or fail by how busy the computer is
SECONDS = 20

# The end of the b-file takes too long, and the check would wait a minute for each of these. For most, the number that is
# partitioned grows too fast: the engine goes up to 2,000,000, and p(n) alone is quick up to about 300,000.
TOO_SLOW = {
    66655: "n(n-1)/2", 72213: "n^2", 72243: "n^2, distinct parts", 104383: "n(n+1)/2, distinct parts", 120380: "n(n+1)",
    128854: "n^3", 281501: "n^3, distinct parts", 68413: "2^n", 69878: "10^n, distinct parts", 70177: "10^n",
    248728: "3^n", 248730: "5^n", 248732: "6^n", 72214: "Fibonacci(n)", 120381: "Bell(n)", 128855: "binomial(2n,n)",
    263432: "divisors of n up to 10,000", 339243: "divisors of n up to 10,400, at least twice",
    299168: "prime(n) into n primes, in order", 304208: "n^3 into n distinct parts", 333047: "2n into n powers of 2, in order",
    341071: "2n into n squarefree parts, in order",
    347626: "n^n, distinct odd parts", 347654: "10^n, distinct odd parts",
}


def largest_n(rule, last):
    """About where a term takes 1 to 10 seconds, but at least the last n with a published term"""
    own = dict(re.match(r"(\w+)(.*)", part).groups() for part in rule.split(";"))
    if "of" in own:
        return last
    count = own.get("count", "")
    composition = "order" in own
    if any(re.search(r"\bn\b", own.get(key, "")) for key in ("parts", "kinds", "count", "least", "greatest")) or \
            own.get("parts") == "=divisors":
        guess = 1000
    elif re.fullmatch(r"=(even|odd)|", count):
        guess = (1000 if own.get("each") == "=1" else 200) if composition and ("each" in own or "times" in own) else \
            5000 if composition or "least" in own or "greatest" in own or "kinds" in own else 20000
    elif re.fullmatch(r"[<>]?=\d+", count):
        guess = 10000 if int(re.search(r"\d+", count)[0]) <= 10 else 2000
    else:
        guess = 1000 if own.get("each") == "=1" else 300
    return max(guess, last)


def variants(rules):
    """The same rules, and then other meanings of a number of parts: 0 or negative numbers can be allowed too, such as in
    sums of 4 squares. The name often doesn't say so, but the terms do."""
    others = []
    for rule in rules:
        if "count=j=n" in rule:  # also with zeros
            others.append(rule.replace("count=j=n", "count=j<=n"))
        match = re.search(r"(?<=count=)\d+", rule)
        if not match or "parts=" not in rule:
            continue
        count, ordered = int(match[0]), "order=composition" in rule
        if "each=1" in rule:
            others.append(rule.replace(f"count={count}", f"count=(j={count})+(j={count - 1})"))
        elif not ordered:
            others.append(rule.replace(f"count={count}", f"count<={count}"))
        if "each" not in rule:
            composition = rule if ordered else f"{rule};order=composition"
            others += [f"{composition};zeros=1"] + [f"{composition};zeros=1;kinds=2"] * ("kinds" not in rule)
    return [*rules, *others]


def without_bfiles(folder):
    """reference/ in this folder, but as if no sequence had a b-file. The entries are short, so a wrong rule is found soon"""
    shutil.copytree(families.ROOT / "reference" / "terms", folder / "terms")
    shutil.copy(families.ROOT / "reference" / "snapshot.json", folder)
    (folder / "bfiles.txt").write_text("A000000\n")  # check_native refuses an empty list
    return folder


def readable(check_native, tables, lines):
    """Removes the lines that the engine can't read from the tables. It stops at the first one, so this takes a few runs.
    Returns the other lines, and {A-number: why} for these."""
    lines, refused = dict(lines), {}
    while True:
        result = subprocess.run([check_native, "--tables", tables.parent, "--time", "A000045"], capture_output=True,
                                text=True, encoding="utf-8")
        match = re.search(r"bad row in a table: A(\d{6}).*", result.stderr + result.stdout)
        if not match:
            return lines, refused
        id = int(match[1])
        refused[id] = match[0]
        del lines[id]  # a KeyError is a line of another script, which should be read without problems
        path = tables / f"{id // 1000:03}.csv"
        kept = [line for line in path.read_text(encoding="utf-8").splitlines(keepends=True)
                if not line.startswith(f"A{id:06},")]
        path.write_text("".join(kept), encoding="utf-8", newline="")


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = Path(sys.argv[1]), *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    ids = {id for id, row in families.read_ledger().items() if row.family == "partitions"} - compiled_native(seqcalc)
    for path in output.glob("*.csv"):
        with path.open(encoding="utf-8", newline="") as file:
            ids -= {int(row["sequence"][1:]) for row in csv.DictReader(file) if row["kind"] != "partition"}
    entries, candidates, too_slow = {}, {}, 0
    for id, text in entries_at_head(oeisdata, sorted({f"seq/A{id // 1000:03}" for id in ids})):
        entry = read_entry(text)
        if id not in ids or "terms" not in entry:
            continue
        if id in TOO_SLOW:
            too_slow += 1
            continue
        if rules := [BY_HAND[id]] if id in BY_HAND else oeis_partitions.rules(entry["name"]):
            entries[id] = entry["offset"], last_published(entry, families.ROOT / "reference" / "bfiles" / f"b{id:06}.txt")
            candidates[id] = variants(rules)

    found, why = {}, {}
    short = tempfile.TemporaryDirectory()
    entries_only = without_bfiles(Path(short.name))
    while trial := {id: rules.pop(0) for id, rules in candidates.items() if rules and id not in found}:
        with tempfile.TemporaryDirectory() as folder:
            tables = Path(folder) / "tables"
            shutil.copytree(OUTPUT, tables)  # for parts that are the terms of another sequence
            lines = {id: csv_line([f"A{id:06}", entries[id][0], "partition", "", largest_n(rule, entries[id][1]), "", rule])
                     for id, rule in trial.items()}
            write_table(tables, sorted(lines.items()), stays=lambda row: int(row["sequence"][1:]) not in ids)
            lines, refused = readable(check_native, tables, lines)
            fits, wrong = check(check_native, folder, sorted(lines), entries_only, SECONDS)
            passed, wrong_later = check(check_native, folder, sorted(fits), seconds=SECONDS)
            wrong |= refused | wrong_later
        found |= {id: lines[id] for id in passed}
        print(f"{len(passed):,} of {len(trial):,} rules give all terms, {len(fits):,} those in the entry", flush=True)
        for id in trial.keys() - passed:
            reason = wrong.get(id, "check_native gave no result")
            why.setdefault(id, f"{trial[id]}: {reason}")
            if reason.endswith(" 1 wrong") and "empty=" not in trial[id]:  # often the empty partition
                candidates[id] += [f"{trial[id]};empty={number}" for number in (0, 1)]
    short.cleanup()
    write_table(output, sorted(found.items()), stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(found):,} of {len(ids):,} sequences without another line, {sum(map(len, found.values())):,} bytes")
    print("written: " + ",".join(f"A{id:06}" for id in sorted(found)))
    print(f"{too_slow} left out because the end of the b-file takes too long, see TOO_SLOW")
    print(f"{len(entries) - len(found):,} have a rule, but not the published terms:")
    reasons = defaultdict(list)
    for id in sorted(why.keys() - found.keys()):
        reasons[why[id].rsplit(": ", 1)[-1] if "needs A" in why[id] else ""].append(f"A{id:06} {why[id]}")
    for lines in reasons.values():
        print("\n".join(f"  {line}" for line in lines))


if __name__ == "__main__":
    main()
