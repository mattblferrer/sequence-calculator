"""Makes the lines of web/data/tables for the family TF: sequences that are made from others, such as partial sums.

usage: python scripts/transforms.py path/to/oeisdata path/to/fit_formula TF-1 [output folder]
       python scripts/transforms.py path/to/oeisdata path/to/fit_formula TF [output folder]     all batches
       PT in place of TF does the partitions that have no row from power_series.py or formulas.py, such as those that are
       counted by the difference of two others, and FF the divisors and factors that have none from formulas.py, such as
       Dirichlet inverses. For FF, it also reads the programs in the entries, and takes about two hours. PW in place of TF
       does the permutations and words without a row
       A list, such as A007431,A046692, does only these sequences, which have to be of one family

It reads the entries from the current commit of a local clone. oeis_transforms.py finds out what they say about other
sequences, oeis_triangle_parts.py which row, column, diagonal or sum of a triangle a sequence is, and
transforms_by_hand.py and factors_by_hand.py have what they can't read. The program fit_formula (made by the native build)
keeps the one that gives every known term with the least work. Those are the terms in the entry and in the b-file, so run
fetch_bfiles.py for the batch first. Sequences that don't fit are left out, and the script says why.

The other sequences have to be native, either in C++ or in the tables. Those of this family can also need each other, so
it goes on until a round finds no more. The answers of fit_formula for many sequences are kept in reference/fitted, so if
the run is interrupted, the same command goes on where it stopped.

With another output folder, it is a trial: the tables are copied there first if it is empty.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  001.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A001463,1,transform,,1000000,,sums(A001462)
           A000708,1,transform,,3000,,A000111(n+1)-2*A000111(n)
           the largest n, the terms before a formula holds, and the transform or formula
"""

import csv
import re
import shutil
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import factors_by_hand
import families
import oeis_transforms
import oeis_triangle_parts
from digits import beside, compiled_native
from fetch_bfiles import OUTPUT as BFILES, REFERENCE
from formulas import AT_ONCE, GROUP, TOO_MUCH, TOO_SLOW_TO_CHECK, known_terms
from import_oeis import entries_at_head
from power_series import end_of_bfile, run_or_reuse
from recurrences import OUTPUT, checksum, csv_line, longer_list, wrong_bfiles, write_table
from transforms_by_hand import BY_HAND as TRANSFORMS
from triangles import native_layouts

BY_HAND = TRANSFORMS | factors_by_hand.FORMULAS

NEEDS = re.compile(r"needs A(\d{6})")  # as fit_formula says that another sequence isn't native


def published(ids):
    """{A-number: (offset, terms)} from the entries, as import_oeis.py wrote them"""
    found = {}
    for block in sorted({id // 1000 for id in ids}):
        path = REFERENCE / "terms" / f"{block:03}.txt"
        for line in path.read_text(encoding="utf-8").splitlines():
            name, offset, terms, *_ = line.split(" ", 3)
            if int(name[1:]) in ids:
                found[int(name[1:])] = int(offset), [int(term) for term in terms.split(",") if term]
    return found


def parts_of_triangles(tool, output, entries):
    """What reads which part of a triangle a sequence is, for these entries"""
    others = native_layouts(Path(tool).with_name("fit_triangle" + Path(tool).suffix), output.parent)
    known = published({int(id) for _, text in entries for id in re.findall(r"A(\d{6})", text)} & others.keys())

    def terms_of(id):
        if id not in known:
            return None
        has_bfile = (BFILES / f"b{id:06}.txt").exists()  # those that aren't there only make the comparison shorter
        return has_bfile and longer_list(id, *known[id], oeis_triangle_parts.MOST_KNOWN) or known[id][1]
    return oeis_triangle_parts.Parts(others, terms_of)


def suggestions(id, text, offset, terms, native=None, parts=None):
    """native: only if the programs count too. It says if a sequence is native, given its number.
    parts: only if the parts of triangles count too, from parts_of_triangles"""
    if id in BY_HAND:
        return [BY_HAND[id]]
    found = oeis_transforms.suggestions(text)
    if native:
        found += oeis_transforms.from_programs(text, id, native)
    if parts:
        more = parts.suggestions(id, text, offset, terms)
        found += [] if found and oeis_triangle_parts.is_missing(more) else more
    return list(dict.fromkeys(found))


def fit(tool, output, questions):
    """{A-number: the columns of the answer of fit_formula after it}"""
    command, answers = [str(Path(tool).resolve()), "--transforms", str(output.parent)], {}
    long, tables = len(questions) > GROUP, checksum(output)  # more is native with other tables, so the answers differ

    def fit_group(group):
        lines = "".join("\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), *found]) + "\n"
                        for id, offset, terms, found in group)
        return run_or_reuse(command, lines, long, ["--transforms", tables]).splitlines()

    with ThreadPoolExecutor(AT_ONCE) as pool:
        for lines in pool.map(fit_group, [questions[start:start + GROUP] for start in range(0, len(questions), GROUP)]):
            for line in lines:
                id, *answer = line.split("\t")
                answers[int(id[1:])] = answer
            if long:
                print(f"{len(answers):,} of {len(questions):,} sequences fitted", flush=True)
    return answers


def why_not(answer):
    """The reason that says the most: a sequence that isn't native can be soon, and the others are about wrong readings"""
    needed = [reason for reason in answer if NEEDS.match(reason)]
    if needed:
        return "needs a sequence that isn't native"
    if len(answer) == 1:
        return "nothing about other sequences that can be read"
    return TOO_MUCH if TOO_MUCH in answer else answer[1]


def line_for(id, offset, terms, answer):
    _, _, before, largest, formula = answer
    if largest and id not in wrong_bfiles():  # it is empty if there is none
        # fit_formula doesn't get all terms of a very long b-file, so its n can be before the end. check_native goes there
        largest = max(int(largest), end_of_bfile(id) or 0)
    first = " ".join(map(str, terms[:int(before)]))
    return id, csv_line([f"A{id:06}", offset, "transform", "", largest, first, formula])


def rows_for(tool, output, entries, native=None, parts=None):
    """Writes the rows into the tables, one round after the other. Gives the lines, and {A-number: why it was left out}."""
    lines = []
    questions = {}
    for id, text in entries:
        offset, terms = known_terms(id, text)
        questions[id] = id, offset, terms, suggestions(id, text, offset, terms, native, parts)
    answers = {id: ["none"] for id in questions}  # most entries say nothing that can be read, and need no fit
    write_table(output, [], stays=lambda row: int(row["sequence"][1:]) not in questions)
    found, next_ones = set(), [question for question in questions.values() if question[-1]]
    while next_ones:
        answers.update(fit(tool, output, next_ones))
        new = {id for id, *_ in next_ones if answers[id][0] == "fits"}
        lines += [line_for(id, *questions[id][1:3], answers[id]) for id in sorted(new)]
        write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in questions)
        found |= new
        # another try for all that need one of these, also if they had to wait for more than one round
        next_ones = [question for id, question in questions.items() if id not in found
                     and any(match and int(match[1]) in new for match in map(NEEDS.match, answers[id]))]
    return lines, {id: why_not(answer) for id, answer in answers.items() if id not in found}


def chosen(which, ledger):
    """(the family, the A-numbers) for a family, a batch or a list, such as TF, TF-1 or A007431,A046692"""
    if re.fullmatch(r"A\d{6}(,A\d{6})*", which):
        ids = {int(id[1:]) for id in which.split(",")}
        found = {ledger[id].family if id in ledger else "none" for id in ids}
        if len(found) > 1:
            sys.exit(f"these sequences are of several families: {', '.join(sorted(found))}")
        return found.pop(), ids
    family, batch = families.parse_batch(which) if "-" in which else (families.parse_family(which), None)
    return family, {id for id, row in ledger.items() if row.family == family and batch in (None, row.batch)}


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    ledger = families.read_ledger()
    family, ids = chosen(sys.argv[3], ledger)
    if family not in ("transforms", "partitions", "factor-functions", "permutations-words"):
        sys.exit("only TF, PT, FF and PW have sequences made from others here")
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(sys.argv[1]), folders) if id in ids)

    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    if output.name != "tables":
        sys.exit("the output folder has to be named tables, as in web/data/tables")
    output.mkdir(parents=True, exist_ok=True)
    if not any(output.iterdir()):
        shutil.copytree(OUTPUT, output, dirs_exist_ok=True)
    native = None
    if family != "transforms":
        kinds = {int(row["sequence"][1:]): row["kind"] for path in output.glob("*.csv")
                 for row in csv.DictReader(path.open(encoding="utf-8"))}
        have_row = {id for id, kind in kinds.items() if kind != "transform"}
        if family == "factor-functions":
            compiled_in = {id for id, row in ledger.items() if row.status == "native" and id not in kinds}
            have_row |= compiled_in
            native = (compiled_in | set(kinds)).__contains__
        if family == "permutations-words":  # the ledger doesn't have those yet that no full check has seen
            have_row |= compiled_native(beside(sys.argv[2], "seqcalc"))
        entries = [(id, text) for id, text in entries if id not in have_row | TOO_SLOW_TO_CHECK]
    parts = parts_of_triangles(sys.argv[2], output, entries) if family == "transforms" else None
    lines, left_out = rows_for(sys.argv[2], output, entries, native, parts)
    print(f"{len(lines)} of {len(entries)} sequences, {sum(len(line) for _, line in lines):,} bytes")
    print("check them with: check_native --only " + ",".join(f"A{id:06}" for id, _ in sorted(lines)))
    for why, count in Counter(left_out.values()).most_common():
        print(f"{why}: {count} " + " ".join(f"A{id:06}" for id in sorted(left_out) if left_out[id] == why))


if __name__ == "__main__":
    main()
