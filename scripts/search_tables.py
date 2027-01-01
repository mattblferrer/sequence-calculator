"""What primes.py and number_searches.py share: they turn the names of OEIS entries into searches, take the first one that gives
all published terms, and write it to web/data/tables. See primes.py.
"""

import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import families
from digits import compiled_native
from formulas import GROUP, TOO_MUCH, known_terms
from import_oeis import entries_at_head, read_entry
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, write_table

ROOT = Path(__file__).parent.parent
AT_ONCE = 1000  # sequences for one call of check_native


@dataclass
class Kind:
    name: str    # in the tables
    family: str  # in the ledger
    code: str    # of the family, such as PS
    by_hand: dict[int, str]                 # {A-number: search}
    searches: Callable[[str, int, Callable[[int], bool]], list[str]]    # for an entry in the OEIS format, its number, and what says if a sequence is in C++


def row(id, kind, offset, search, status=""):
    return csv_line([f"A{id:06}", offset, kind.name, status, "", "", search])


def chosen(text, kind):
    """The sequences of PS-1, PS or A000353,A001122, for the kind of PS."""
    ledger = families.read_ledger()
    if text.startswith("A"):
        return {int(name[1:]) for name in text.split(",")}
    if "-" not in text:
        return {id for id, row in ledger.items() if row.family == kind.family and text == kind.code}
    family, batch = families.parse_batch(text)
    return {id for id, row in ledger.items() if row.family == family == kind.family and row.batch == batch}


def fit(tool, kind, questions):
    """{A-number: the columns of the answer of fit_search after it}"""
    command, answers = [str(tool), str(OUTPUT.parent), kind.name], {}
    # What is kept for the next run doesn't know if the tables have changed, so it can't have searches in other sequences
    groups = {False: [], True: []}
    for question in questions:
        groups[bool(re.search(r"\bterms A\d{6}", " ".join(question[3])))].append(question)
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


def check(check_native, folder, ids, reference=ROOT / "reference", seconds=60):
    """Which of them give every published term, and what check_native says about the others"""
    passed, failed = set(), {}
    for start in range(0, len(ids), AT_ONCE):
        names = ",".join(f"A{id:06}" for id in ids[start:start + AT_ONCE])
        result = subprocess.run([check_native, "--tables", folder, "--reference", reference, "--seconds", str(seconds),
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


def find_searches(tool, kind, entries, native):
    """({id: (offset, search, status)}, {id: why there is none}) for {id: the entry in the OEIS format}"""
    found, left_out, questions = {}, {}, []
    for id, text in entries.items():
        searches = [kind.by_hand[id]] if id in kind.by_hand else kind.searches(text, id, native)
        if searches:
            questions.append((id, *known_terms(id, text), searches))
        else:
            left_out[id] = "nothing that can be read"
    offsets = {id: offset for id, offset, _, _ in questions}
    for id, (result, *answer) in fit(tool, kind, questions).items():
        if result == "fits":
            status, largest, search = answer
            found[id] = (offsets[id], f"{search}; last {largest}" if largest else search, status)
        else:
            left_out[id] = why_not(answer)
    return found, left_out


def checked(check_native, kind, found):
    """The searches that give every published term, and what check_native says about the others"""
    with tempfile.TemporaryDirectory() as folder:
        tables = Path(folder) / "tables"
        shutil.copytree(OUTPUT, tables)  # for the searches in other sequences
        write_table(tables, [(id, row(id, kind, *line)) for id, line in found.items()],
                    stays=lambda row: int(row["sequence"][1:]) not in found)
        passed, wrong = check(check_native, folder, sorted(found))
    failed = {id: "check_native: " + wrong.get(id, "no result") for id in found.keys() - passed}
    return {id: line for id, line in found.items() if id in passed}, failed


def main(usage, kind):
    if len(sys.argv) not in (5, 6):
        sys.exit(usage)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    oeisdata, seqcalc, check_native = sys.argv[1], *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[5]) if len(sys.argv) == 6 else OUTPUT
    compiled = compiled_native(seqcalc)
    ids = chosen(sys.argv[4], kind) - compiled
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = {}
    for id, text in sorted(entries_at_head(Path(oeisdata), folders)):
        if id in ids and "terms" in read_entry(text):
            entries[id] = text

    found, left_out = find_searches(Path(seqcalc).with_name("fit_search"), kind, entries, compiled.__contains__)
    found, failed = checked(check_native, kind, found)
    left_out.update(failed)
    lines = [(id, row(id, kind, *line)) for id, line in sorted(found.items())]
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
