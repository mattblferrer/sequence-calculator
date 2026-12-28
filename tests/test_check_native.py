"""Checks that check_native only accepts a sequence if every term matches, also those in the b-file.

usage: python test_check_native.py path/to/check_native
"""

import subprocess
import sys
import tempfile
from pathlib import Path


TABLE_HEADER = "sequence,offset,kind,status,coefficients,first_terms,formula\n"


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def run(folder, entry="A000045 0 0,1,1,2,3,5 Fibonacci numbers", listed="A000045\n", bfile=None, known="", terms=""):
    (folder / "terms").mkdir(exist_ok=True)
    (folder / "bfiles").mkdir(exist_ok=True)
    (folder / "terms" / "000.txt").write_text(entry + "\n")
    (folder / "bfiles.txt").write_text(listed)
    (folder / "snapshot.json").write_text("{}")
    path = folder / "bfiles" / "b000045.txt"
    path.unlink(missing_ok=True)
    if bfile:
        path.write_text(bfile)
    (folder / "wrong.csv").write_text("sequence,from,wrong,why\n" + known)
    (folder / "wrong_terms.csv").write_text("sequence,n,published,computed,why\n" + terms)
    command = [sys.argv[1], "--only", "A000045", "--reference", str(folder),
               "--wrong-bfiles", str(folder / "wrong.csv"), "--wrong-terms", str(folder / "wrong_terms.csv")]
    result = subprocess.run(command, capture_output=True, text=True)
    return result.returncode, result.stdout


def test_largest():
    """All terms are right, but the calculator refuses the last one, because its table says that it stops before."""
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        for made in ("terms", "bfiles", "tables"):
            (folder / made).mkdir()
        (folder / "terms" / "999.txt").write_text("A999999 0 1,1,1,1,1 Made up\n")
        (folder / "bfiles.txt").write_text("A999999\n")
        (folder / "snapshot.json").write_text("{}")
        (folder / "bfiles" / "b999999.txt").write_text("".join(f"{n} 1\n" for n in range(101)))
        for largest, code, text in ((100, 0, "101 in the b-file, 0 wrong"), (99, 1, "only goes up to n = 99")):
            (folder / "tables" / "999.csv").write_text("sequence,offset,kind,status,coefficients,first_terms,formula\n"
                                                       f"A999999,0,series,,0 1 0 {largest},,1/(1-x)\n")
            result = subprocess.run([sys.argv[1], "--only", "A999999", "--reference", name, "--tables", name],
                                    capture_output=True, text=True)
            assert result.returncode == code and text in result.stdout, (largest, result.stdout, result.stderr)


def test_many():
    """More sequences than threads, some with long b-files and some without: they are printed in order, every term is
    compared, and a failure only counts for its own sequence."""
    ids, wrong, missing = range(999000, 999300), {999007, 999150, 999299}, {999000, 999151}
    entries, table, listed, compared = [], [TABLE_HEADER], [], 0
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        for made in ("terms", "bfiles", "tables"):
            (folder / made).mkdir()
        for id in ids:
            entries.append(f"A{id} 0 1,1,1,1,1 Made up\n")
            table.append(f"A{id},0,series,,0 1 0 10000,,1/(1-x)\n")
            compared += 5
            if id % 3 == 0 or id in wrong | missing:
                listed.append(f"A{id}\n")
            if (id % 3 == 0 or id in wrong) and id not in missing:
                count = 3000 if id % 50 == 0 else id % 7 + 1
                last = 2 if id in wrong else 1
                (folder / "bfiles" / f"b{id}.txt").write_text(
                    "".join(f"{n} {last if n == count - 1 else 1}\n" for n in range(count)))
                compared += count
        (folder / "terms" / "999.txt").write_text("".join(entries))
        (folder / "tables" / "999.csv").write_text("".join(table))
        (folder / "bfiles.txt").write_text("".join(listed))
        (folder / "snapshot.json").write_text("{}")
        command = [sys.argv[1], "--only", ",".join(f"A{id}" for id in ids), "--reference", name, "--tables", name]
        result = subprocess.run(command, capture_output=True, text=True)
    *lines, terms, summary = result.stdout.splitlines()
    assert result.returncode == 1 and summary == f"300 checked, {len(wrong | missing)} failed", result.stdout[-500:]
    assert [line[:7] for line in lines] == [f"A{id}" for id in ids], "not in order"
    assert {int(line[1:7]) for line in lines if line.endswith(", 1 wrong")} == wrong, lines
    assert {int(line[1:7]) for line in lines if "b-file isn't there" in line} == missing, lines
    assert sum(line.endswith(", 0 wrong") for line in lines) == len(ids) - len(wrong | missing), lines
    assert terms == f"{compared} terms compared", (terms, compared)


def test_time(folder):
    """Every sequence gets a time, also n^(n^n), which has too many digits at n = 7."""
    (folder / "tables").mkdir()
    (folder / "tables" / "002.csv").write_text(TABLE_HEADER + "A002488,-1,formula,,4,,n^(n^n)\n")
    command = [sys.argv[1], "--time", "A000045,A002488", "--tables", str(folder)]
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    times = {line.split()[0]: line.split()[1:] for line in result.stdout.splitlines()}
    assert int(times["A000045"][0]) >= 97 and times["A002488"][0] == "4", result.stdout
    assert all(float(ms) >= 0 for _, ms in times.values()), result.stdout


def main():
    test_largest()
    test_many()
    good = f"# Fibonacci numbers\n0 0\n1 1\n\n2 1 # a comment\n300 {fibonacci(300)}\n"
    bad, known = good.replace("2 1 #", "2 5 #"), 'A000045,2,1,"why, in words"\n'
    typo, listed = "A000045 0 0,1,1,2,4 Fibonacci numbers", 'A000045,4,4,3,"why, in words"\n'
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        for expected, text, options in (
            (0, "6 published terms, 4 in the b-file, 0 wrong", {"bfile": good}),
            (1, "1 wrong", {"bfile": good.replace("2 1 #", "2 5 #")}),
            (1, "1 wrong", {"bfile": good, "entry": "A000045 0 0,1,1,2,4 Fibonacci numbers"}),
            (1, "b-file isn't there", {}),
            (1, "1 wrong", {"bfile": good.replace("2 1 #", "2 1x #")}),  # a damaged number
            (0, "6 published terms, 0 wrong", {"listed": "A000040\n"}),  # the OEIS has no b-file for it
            (1, "start at n = 1", {"bfile": good, "entry": "A000045 1 0,1,1,2 Fibonacci numbers"}),
            (1, "no bfiles.txt", {"listed": ""}),
            # a b-file that is known to be wrong: only with exactly these terms, and never for a term in the entry
            (0, "4 in the b-file, 1 of them known to be wrong there, 0 wrong", {"bfile": bad, "known": known}),
            (1, "0 wrong in the b-file, which isn't", {"bfile": good, "known": known}),
            (1, "2 wrong in the b-file, which isn't", {"bfile": bad.replace("1 1\n", "1 7\n"), "known": known}),
            (1, "1 wrong in the b-file, which isn't", {"bfile": good.replace("1 1\n", "1 7\n"), "known": known}),
            (1, "there, 1 wrong", {"bfile": bad, "known": known, "entry": "A000045 0 0,1,1,2,4 Fibonacci numbers"}),
            # a term in the entry that is known to be wrong: only this one, and only with these two values
            (0, "1 of them known to be wrong in the entry, 0 wrong", {"bfile": good, "entry": typo, "terms": listed}),
            (1, "aren't those", {"bfile": good, "terms": listed}),  # the OEIS corrected it
            (1, "aren't those", {"bfile": good, "entry": typo.replace("2,4", "2,5"), "terms": listed}),
            (1, "aren't those", {"bfile": good, "entry": typo, "terms": listed.replace("4,3", "4,7")}),
            (1, "entry, 1 wrong", {"bfile": good, "entry": typo.replace("0,1,1", "0,1,8"), "terms": listed}),
            (1, "entry, 1 wrong", {"bfile": good.replace("1 1\n", "1 7\n"), "entry": typo, "terms": listed}),
        ):
            code, output = run(folder, **options)
            assert code == expected and text in output, (options, code, output)
        test_time(folder)
    print("check_native tests passed")


if __name__ == "__main__":
    main()
