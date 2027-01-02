"""Makes the lines of web/data/tables for the family DF that are expressions with lists, such as the digits of n.

usage: python scripts/digit_lists.py path/to/oeisdata path/to/seqcalc path/to/check_native DF [output folder]
       A list, such as A102677,A037371, in place of DF does only these sequences

It reads the entries from the current commit of a local clone, except those of sequences that are in the C++ code or have a row
of another kind, such as those from digits.py, so run that one first. digit_names.py turns names such as "Number of digits >= 7 in
decimal representation of n" into an expression in the language of src/native/digit_lists.cpp, and list_programs.py does so with
the Mathematica and PARI programs of an entry. The program fit_search (made by the native build) keeps the first expression that
gives every known term, and says up to which n it is practical. Those are the terms in the entry and in the b-file, so run
fetch_bfiles.py for the family first. check_native then checks the rows again. Other sequences in an expression have to be native,
and those that get a row in one round can be used in the next one.

With another output folder, it is a trial: the tables are copied there first if it is empty.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  102.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A102677,0,list,,1000000000000000,,"count(x->x>6,digits(n,10))"
           the largest n, the terms before the expression holds, and the expression
"""

import csv
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import digit_names
import families
import list_programs
from digits import compiled_native
from formulas import known_terms
from import_oeis import entries_at_head, read_entry
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, write_table
from search_tables import check

AT_ONCE = 400       # sequences for one call of fit_search
MOST_WAYS = 8       # expressions that are tried for one sequence
LONG_LIST = 12000   # terms of a b-file that fit_search looks at. check_native looks at all
ROUNDS = 3
SEQUENCE = re.compile(r"\bA(\d{6})\(")

# What the OEIS only conjectures, or says that it isn't sure of. An expression that searches for the terms isn't about that, but
# one that takes a formula from there would be, so these are left out.
UNSURE = re.compile(r"\b(?:conjectured|apparently|it appears|probably|presumably)\b", re.I)


# Where a program stops at a fixed number, such as exponents up to 1000: which argument that is, and the numbers that are usual
# there for another reason, such as the digits up to 9
FIXED = {"range": (1, 10), "take": (1, 10), "nest": (2, 3), "fixeddigits": (2, 0)}


def arguments(text, start):
    """The arguments of a function, where start is the place after its ("""
    found, depth, last = [], 0, start
    for i in range(start, len(text)):
        if text[i] in ")]" and depth == 0:
            return found + [text[last:i]]
        if text[i] == "," and depth == 0:
            found.append(text[last:i])
            last = i + 1
        depth += (text[i] in "([") - (text[i] in ")]")
    return found


def stops(text):
    """Whether an expression can be wrong for a larger n, because it only looks at so many numbers. The size of a base that it
    uses, as in range(1,31), is no such number"""
    bases = {int(base) for name in ("digits", "bits", "value") for match in re.finditer(rf"\b{name}\(", text)
             for base in arguments(text, match.end())[1:2] if base.isdecimal()}
    for match in re.finditer(r"\b(range|take|nest|fixeddigits)\(", text):
        place, usual = FIXED[match[1]]
        parts = arguments(text, match.end())
        if len(parts) <= place or re.search(r"[a-z]", parts[place]) or parts[place].startswith("-"):
            continue
        if not (parts[place].isdecimal() and (int(parts[place]) <= usual or int(parts[place]) in {n for b in bases for n in (b - 1, b)})):
            return True
    return False


def gives_up(text):
    """Whether it stops a loop after 100 steps or more without an answer, which doesn't prove that there is none"""
    return any(re.search(r"<=?\d{3}", arguments(text, loop.end())[0]) for loop in re.finditer(r"\bwhile\(", text))


def has_other_rows(folder):
    """The sequences with a row of another kind"""
    found = set()
    for path in sorted(folder.glob("*.csv")):
        with path.open(encoding="utf-8", newline="") as file:
            found.update(int(row["sequence"][1:]) for row in csv.DictReader(file) if row["kind"] != "list")
    return found


def ways(id, text):
    """The expressions for an entry, as first terms and text"""
    entry = read_entry(text)
    if UNSURE.search(entry["name"]):
        return []
    start = int(entry["terms"].split(",")[0])
    found = digit_names.suggestions(entry["name"], entry["offset"], start)
    found += digit_names.formula_suggestions(text, entry["offset"])
    for first, expression in list_programs.suggestions(text, entry["offset"], start):
        found.append((first, expression))
    texts = [f"{' '.join(map(str, first))}|{expression}" for first, expression in found if not gives_up(expression)]
    return [text for text in dict.fromkeys(texts) if f"A{id:06}(" not in text][:MOST_WAYS]


def fit(tool, folder, questions):
    """{id: (largest n, first terms, expression)}, and {id: why there is none}"""
    found, reasons = {}, {}
    # What is kept for the next run doesn't know if the tables have changed
    for has_sequences in (False, True):
        group = [question for question in questions if any(SEQUENCE.search(way) for way in question[3]) == has_sequences]
        for start in range(0, len(group), AT_ONCE):
            lines = "".join("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms[:LONG_LIST])), *texts]) + "\n"
                            for id, offset, terms, texts in group[start:start + AT_ONCE])
            for line in run_or_reuse([str(tool), str(folder), "list"], lines, not has_sequences and len(group) > AT_ONCE).splitlines():
                name, result, *answer = line.split("\t")
                if result == "fits":
                    found[int(name[1:])] = (answer[1], *answer[2].split("|"))
                else:
                    reasons[int(name[1:])] = answer
            print(f"{min(start + AT_ONCE, len(group)):,} of {len(group):,} tried, {len(found):,} fit", flush=True)
    return found, reasons


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    sys.setrecursionlimit(5000)
    oeisdata, seqcalc, check_native = Path(sys.argv[1]), *(Path(name).resolve() for name in sys.argv[2:4])
    output = Path(sys.argv[5]) if len(sys.argv) == 6 else OUTPUT
    if output != OUTPUT and not any(output.glob("tables/*.csv")):
        shutil.copytree(OUTPUT, output / "tables", dirs_exist_ok=True)
    tables = output if output == OUTPUT else output / "tables"
    ledger = families.read_ledger()
    if sys.argv[4] == "DF":
        family, chosen = "digit-functions", {id for id, row in ledger.items() if row.family == "digit-functions"}
    elif sys.argv[4] == "PS":
        family, chosen = "prime-search", {id for id, row in ledger.items() if row.family == "prime-search"}
    else:
        wanted = {int(name[1:]) for name in sys.argv[4].split(",")}
        family = next((ledger[id].family for id in wanted if id in ledger), "digit-functions")
        chosen = {id for id in wanted if id in ledger and ledger[id].family in ("digit-functions", "prime-search")}
    chosen -= compiled_native(seqcalc) | has_other_rows(tables)

    prime_searches = None
    if family == "prime-search":
        import prime_digits
        import primes as prime_searches
        chosen -= set(prime_searches.BY_HAND)

    def ways_for(id, text):
        if prime_searches is not None:
            if prime_searches.searches(text, id, lambda _: True):
                return []
            entry = read_entry(text)
            if UNSURE.search(entry["name"]):
                return []
            start = int(entry["terms"].split(",")[0])
            found = prime_digits.suggestions(entry["name"]) + list_programs.suggestions(text, entry["offset"], start)
            texts = [f"{' '.join(map(str, first))}|{expression}" for first, expression in found if not gives_up(expression)]
            return [t for t in dict.fromkeys(texts) if f"A{id:06}(" not in t][:MOST_WAYS]
        return ways(id, text)

    entries = entries_at_head(oeisdata, sorted({f"seq/A{id // 1000:03}" for id in chosen}))
    questions = [(id, *known_terms(id, text), texts) for id, text in sorted(entries)
                 if id in chosen and "terms" in read_entry(text) and (texts := ways_for(id, text))]
    offsets = {id: offset for id, offset, _, _ in questions}
    published = {id: offset + len(terms) - 1 for id, offset, terms, _ in questions}  # the last n
    print(f"{len(questions):,} of {len(chosen):,} sequences have an expression", flush=True)
    rows, reasons = {}, {}
    write_table(tables, [], stays=lambda row: int(row["sequence"][1:]) not in chosen)
    for _ in range(ROUNDS):
        asked = [question for question in questions if question[0] not in rows
                 and (question[0] not in reasons or any(reason.startswith("needs A") for reason in reasons[question[0]]))]
        found, why = fit(seqcalc.with_name("fit_search" + seqcalc.suffix), tables.parent, asked)
        reasons.update(why)
        new = {}
        for id, (largest, first, text) in found.items():
            # the word counts of digit_names.py have their base in range(1,31), but no digits
            last = published[id] if stops(text) and "repeat(1," not in text else max(int(largest), published[id])
            new[id] = csv_line([f"A{id:06}", offsets[id], "list", "", last, first, text])
        write_table(tables, sorted({**rows, **new}.items()), stays=lambda row: int(row["sequence"][1:]) not in chosen)
        passed, wrong = check(str(check_native), tables.parent, sorted(new), seconds=20)
        reasons.update({id: ["check_native: " + wrong.get(id, "no result")] for id in new.keys() - passed})
        rows.update({id: line for id, line in new.items() if id in passed})
        write_table(tables, sorted(rows.items()), stays=lambda row: int(row["sequence"][1:]) not in chosen)
        print(f"{len(rows):,} rows", flush=True)
        if not passed:
            break
    print(f"{len(rows):,} sequences, {sum(map(len, rows.values())):,} bytes")
    by_reason = defaultdict(list)
    for id in sorted(reasons.keys() - rows.keys()):
        reason = reasons[id][0] if reasons[id] else "no answer"
        by_reason[re.sub(r"at n = -?\d+", "", reason)[:80]].append(f"A{id:06}")
    for reason, names in sorted(by_reason.items(), key=lambda item: -len(item[1]))[:60]:
        print(f"  {reason}: {len(names)}, such as {' '.join(names[:8])}")


if __name__ == "__main__":
    main()
