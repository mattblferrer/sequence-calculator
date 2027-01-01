"""Makes the lines of web/data/tables for the family TR, from the formulas for T(n,k) in the OEIS entries.

usage: python scripts/triangles.py path/to/oeisdata path/to/fit_triangle [output folder]
       python scripts/triangles.py path/to/oeisdata path/to/fit_triangle TR-2 [output folder]
       python scripts/triangles.py path/to/oeisdata path/to/fit_triangle A000001,A000002 [output folder]

It reads the entries from the current commit of a local clone. oeis_triangles.py translates the formulas, recurrences and
definitions in programs, and the ways in which the terms may be read. The program fit_triangle (made by the native
build) keeps the one that gives every known term with the least work. Those are the terms in the entry and in the b-file,
so run fetch_bfiles.py for TR first. A sequence without such a formula is left out, and the script says why. Lines of
other sequences stay as they are.

If a formula has entries of another triangle in it, such as A028246(n,k), it takes the formula that was found for that
one. So it goes through the entries that are left over again, until nothing new is found.

Those for which no formula fits then get the generating functions that oeis_triangle_series.py reads: of the rows, the
columns or Riordan arrays. They come last because a formula is quicker. What is still left over gets those of
oeis_triangle_pairs.py: generating functions in two variables, and polynomials given by a recurrence.

After that come those that are made from others: formulas with the entries or terms of any other native sequence, and what
oeis_triangle_relations.py reads, such as matrix products and mirror images. The others can be of this family too, so it
writes the table and tries again until a round finds no more.

Those that are left over then get the programs that oeis_programs.py reads: definitions in Maple and Mathematica with helper
functions, such as b(n,i). Another round looks for those that are made from one of these.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  008.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A008277,1,triangle,,rows 1 1 n 2001000,1,"k*T(n-1,k)+T(n-1,k-1)"
           the layout and the largest n, the terms before the formula holds, and the formula. Both languages are
           explained in src/native/triangle_formulas.hpp
"""

import hashlib
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import families
import oeis_programs
import oeis_triangle_pairs
import oeis_triangle_relations
import oeis_triangle_series
import oeis_triangles
from formulas import known_terms
from import_oeis import entries_at_head
from power_series import run_or_reuse
from recurrences import OUTPUT, csv_line, write_table

GROUP = 400      # sequences for one run of fit_triangle, which shows how far it is
MOST_ROUNDS = 4  # through the entries that refer to others
ALL_TERMS = 1000000  # of a b-file, which has fewer. The largest index of a row has to be at least that of the last one


def fit(tool, questions, quick=False, folder=None):
    """[(layout, how many terms come first, formula), or why there is none] for [(A-number, offset, terms, layouts, formulas)].
    folder: where "tables" with the other sequences in the formulas is"""
    command, answers = [str(Path(tool).resolve())] + ["--quick"] * quick, []
    state, compared = b"", [*command[1:], *["--tables"] * bool(folder)]  # what is in the folder counts, not where it is
    if folder:
        command += ["--tables", str(folder)]
        state = hashlib.sha256(b"".join(path.read_bytes() for path in sorted((folder / "tables").glob("*.csv")))).digest()
    for start in range(0, len(questions), GROUP):
        lines = ["\t".join([f"A{id:06}", str(offset), " ".join(map(str, terms)), ";".join(layouts), *found]) + "\n"
                 for id, offset, terms, layouts, found in questions[start:start + GROUP]]
        for line in run_or_reuse(command, "".join(lines), len(questions) > GROUP, compared, state).splitlines():
            _, fits, *answer = line.split("\t")
            answers.append(tuple(answer) if fits == "fits" else answer[0])
        if len(questions) > GROUP:
            print(f"{len(answers):,} of {len(questions):,} sequences tried", flush=True)
    return answers


def rows_for(tool, entries, quick=False):
    """(the lines for the table, {A-number: why it was left out}). entries: [(A-number, the entry in the OEIS format)]"""
    lines, left_out, known, tried = [], {}, dict(oeis_triangles.BUILT_IN), {}
    waiting = list(entries)
    for _ in range(MOST_ROUNDS):
        questions = []
        for id, text in waiting:
            layouts, found = oeis_triangles.suggestions(text, known)
            new = [formula for formula in found if formula not in tried.setdefault(id, set())]
            if not new:
                left_out.setdefault(id, "no formula for T(n,k) that can be read")
                continue
            tried[id].update(new)
            questions.append((id, *known_terms(id, text, ALL_TERMS), layouts, new))
        direct = {}
        for (id, offset, terms, _, _), answer in zip(questions, fit(tool, questions, quick), strict=True):
            if isinstance(answer, str):
                left_out[id] = answer
                continue
            left_out.pop(id, None)
            lines.append(row(id, offset, terms, answer))
            _, before, formula = answer
            if before == "0" and "T(" not in formula:
                direct[id] = formula
        done = {id for id, _ in lines}
        known |= oeis_triangles.known_triangles(direct)
        names = {f"A{id:06}" for id in direct}
        # only those that mention one of the new ones can have a new formula now
        waiting = [(id, text) for id, text in waiting if id not in done and names & set(re.findall(r"A\d{6}", text))]
        if not waiting:
            break
    for reader in (oeis_triangle_series, oeis_triangle_pairs):
        more, left_out = rows_from_series(reader, tool, entries, {id for id, _ in lines}, left_out, quick)
        lines += more
    return sorted(lines), left_out


def row(id, offset, terms, answer):
    """(A-number, its line in the table)"""
    layout, before, formula = answer
    return id, csv_line([f"A{id:06}", offset, "triangle", "", layout, " ".join(map(str, terms[:int(before)])), formula])


def rows_from_series(reader, tool, entries, done, left_out, quick, folder=None):
    """The same as rows_for with the generating functions or programs that a module reads, for the entries that aren't done"""
    lines, questions, left_out = [], [], dict(left_out)
    for id, text in entries:
        if id in done:
            continue
        layouts, found = reader.suggestions(text)
        if found:
            questions.append((id, *known_terms(id, text, ALL_TERMS), layouts, found))
    for (id, offset, terms, _, _), answer in zip(questions, fit(tool, questions, quick, folder), strict=True):
        if isinstance(answer, str):
            left_out[id] = answer
            continue
        left_out.pop(id, None)
        lines.append(row(id, offset, terms, answer))
    return lines, left_out


def native_layouts(tool, folder):
    """{A-number: (offset, layout)} of all native sequences. The layout is "" for one that isn't a triangle"""
    printed = subprocess.run([str(Path(tool).resolve()), "--layouts", str(folder)], check=True, capture_output=True, text=True).stdout
    rows = (line.split("\t") for line in printed.splitlines())
    return {int(id[1:]): (int(offset), layout) for id, offset, layout in rows}


def suggestions_from_others(id, text, others, known, mentioned):
    """(layouts, formulas) with other sequences in them"""
    for name, (other, count) in oeis_triangle_relations.aliases(text, others).items():
        arguments = [("name", letter) for letter in "nk"[:count]]
        known = known | {name: [oeis_triangles.Clause(name, arguments, None, ("call", other, arguments))]}
    layouts, found = oeis_triangles.suggestions(text, known)
    found = [formula for formula in found if re.search(r"A\d{6}", formula)]
    _, relations = oeis_triangle_relations.suggestions(id, text, others, mentioned)
    return layouts, list(dict.fromkeys(relations + found))


def rows_from_others(tool, output, entries, lines, left_out, quick=False, new=None):
    """Adds the lines of those that are made from others, also to the tables in the output folder. What other entries say
    about them is only known from the same entries. new: only tries those that have something to do with these"""
    lines, left_out, tried = list(lines), dict(left_out), {}
    mentions = oeis_triangle_relations.mentions(entries)
    ids = {id for id, _ in entries}
    left = [(id, text) for id, text in entries if id in left_out]

    def about(found):
        """Those left over that mention one of these, or that one of these says something about"""
        mentioned = {other for id in found for other, _ in mentions.get(id, [])}
        mentioned |= {id for id, said in mentions.items() if any(other in found for other, _ in said)}
        names = {f"A{id:06}" for id in found}
        return [(id, text) for id, text in left if id in mentioned or names & set(re.findall(r"A\d{6}", text))]

    waiting = left if new is None else about(new)
    while waiting:
        others, questions = native_layouts(tool, output.parent), []
        known = {f"A{id:06}": [] for id, (_, layout) in others.items() if layout} | oeis_triangles.BUILT_IN
        for id, text in waiting:
            if id in others:  # built in
                continue
            layouts, found = suggestions_from_others(id, text, others, known, mentions.get(id, []))
            before = tried.setdefault(id, set())
            new = [formula for formula in found if formula not in before]
            before.update(new)
            if new:
                questions.append((id, *known_terms(id, text, ALL_TERMS), layouts, new))
        found = {}
        for (id, offset, terms, _, _), answer in zip(questions, fit(tool, questions, quick, output.parent), strict=True):
            if isinstance(answer, str):
                left_out[id] = answer
            else:
                found[id] = row(id, offset, terms, answer)
                del left_out[id]
        lines += found.values()
        write_table(output, sorted(lines), stays=lambda row: int(row["sequence"][1:]) not in ids)
        print(f"{len(found):,} made from others", flush=True)
        left = [(id, text) for id, text in left if id not in found]
        waiting = about(found)
    return sorted(lines), left_out


def rows_from_programs(tool, output, entries, lines, left_out, quick=False):
    """Adds the lines of those with programs, and then of those that are made from them"""
    ids = {id for id, _ in entries}
    more, left_out = rows_from_series(oeis_programs, tool, entries, {id for id, _ in lines}, left_out, quick, output.parent)
    lines = sorted([*lines, *more])
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    print(f"{len(more):,} from programs", flush=True)
    return rows_from_others(tool, output, entries, lines, left_out, quick, {id for id, _ in more}) if more else (lines, left_out)


def main():
    arguments = sys.argv[1:]
    if len(arguments) not in (2, 3, 4):
        sys.exit(__doc__)
    oeisdata, tool, *rest = arguments
    chosen = rest.pop(0) if rest and re.fullmatch(r"TR(-\d+)?|A\d{6}(,A\d{6})*", rest[0]) else "TR"
    if len(rest) > 1:
        sys.exit(__doc__)
    sys.set_int_max_str_digits(0)  # terms in b-files can have more than 4,300 digits
    ledger = families.read_ledger()
    if chosen[0] == "A":
        ids = {int(id[1:]) for id in chosen.split(",")}
    else:
        family, batch = families.parse_batch(chosen) if "-" in chosen else (families.parse_family(chosen), None)
        ids = {id for id, row in ledger.items() if row.family == family and batch in (None, row.batch)}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(oeisdata), folders) if id in ids)

    lines, left_out = rows_for(tool, entries)
    output = Path(rest[0]) if rest else OUTPUT
    if output.name != "tables":
        sys.exit("the output folder has to be named tables, as in web/data/tables")
    output.mkdir(parents=True, exist_ok=True)
    if not any(output.iterdir()):  # a trial also needs the other sequences
        shutil.copytree(OUTPUT, output, dirs_exist_ok=True)
    write_table(output, lines, stays=lambda row: int(row["sequence"][1:]) not in ids)
    lines, left_out = rows_from_others(tool, output, entries, lines, left_out)
    lines, left_out = rows_from_programs(tool, output, entries, lines, left_out)
    print(f"{len(lines):,} of {len(ids):,} sequences, {sum(len(line) for _, line in lines):,} bytes")
    if chosen != "TR":
        print("check them with: check_native --only " + ",".join(f"A{id:06}" for id, _ in lines))
    for why, count in Counter(left_out.values()).most_common():
        print(f"{why}: {count:,} " + " ".join(f"A{id:06}" for id in sorted(left_out)[:2000] if left_out[id] == why)[:200])


if __name__ == "__main__":
    main()
