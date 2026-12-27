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


def run(folder, entry="A000045 0 0,1,1,2,3,5 Fibonacci numbers", listed="A000045\n", bfile=None, known=""):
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
    command = [sys.argv[1], "--only", "A000045", "--reference", str(folder),
               "--wrong-bfiles", str(folder / "wrong.csv")]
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
    good = f"# Fibonacci numbers\n0 0\n1 1\n\n2 1 # a comment\n300 {fibonacci(300)}\n"
    bad, known = good.replace("2 1 #", "2 5 #"), 'A000045,2,1,"why, in words"\n'
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        for expected, text, options in (
            (0, "6 published terms, 4 in the b-file, 0 wrong", {"bfile": good}),
            (1, "1 wrong", {"bfile": good.replace("2 1 #", "2 5 #")}),
            (1, "1 wrong", {"bfile": good, "entry": "A000045 0 0,1,1,2,4 Fibonacci numbers"}),
            (1, "b-file isn't there", {}),
            (0, "6 published terms, 0 wrong", {"listed": "A000040\n"}),  # the OEIS has no b-file for it
            (1, "start at n = 1", {"bfile": good, "entry": "A000045 1 0,1,1,2 Fibonacci numbers"}),
            (1, "no bfiles.txt", {"listed": ""}),
            # a b-file that is known to be wrong: only with exactly these terms, and never for a term in the entry
            (0, "4 in the b-file, 1 of them known to be wrong there, 0 wrong", {"bfile": bad, "known": known}),
            (1, "0 wrong in the b-file, which isn't", {"bfile": good, "known": known}),
            (1, "2 wrong in the b-file, which isn't", {"bfile": bad.replace("1 1\n", "1 7\n"), "known": known}),
            (1, "1 wrong in the b-file, which isn't", {"bfile": good.replace("1 1\n", "1 7\n"), "known": known}),
            (1, "there, 1 wrong", {"bfile": bad, "known": known, "entry": "A000045 0 0,1,1,2,4 Fibonacci numbers"}),
        ):
            code, output = run(folder, **options)
            assert code == expected and text in output, (options, code, output)
        test_time(folder)
    print("check_native tests passed")


if __name__ == "__main__":
    main()
