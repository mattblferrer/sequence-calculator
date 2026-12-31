"""Tests how sequences made from others get from OEIS entries into the tables: oeis_transforms.py reads the entries, and
transforms.py writes the rows of TF.

usage: python test_transforms.py path/to/fit_formula path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
import power_series  # noqa: E402
import transforms  # noqa: E402
from oeis_transforms import suggestions  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formulas.longer_list = lambda *_: None


def entry(name, offset=1, terms="0", id=999999, more=""):
    return f"%S A{id} {terms}\n%N A{id} {name}\n{more}%O A{id} {offset},1\n"


READ = {
    "Partial sums of A000203.": ["sums(A000203)"],
    "Partial sums of the sequence A000203 (sigma).": ["sums(A000203)"],
    "Partial products of A000040.": ["products(A000040)"],
    "First differences of A001463.": ["differences(A001463,1)"],
    "Differences of A000040; prime gaps.": ["differences(A000040,1)"],
    "4th differences of A000041.": ["differences(A000041,4)"],
    "Convolution of A000040 with itself.": ["convolution(A000040,A000040)"],
    "Self-convolution of A000040.": ["convolution(A000040,A000040)"],
    "Convolution of A000040 and A000045.": ["convolution(A000040,A000045)"],
    "Convolution inverse of A143348.": ["inverse_convolution(A143348)"],
    "Bisection of A000040.": ["every(A000040,2,0)", "every(A000040,2,1)"],
    "Trisection of A000040.": ["every(A000040,3,0)", "every(A000040,3,1)", "every(A000040,3,2)"],
    "Boustrophedon transform of A000040.": ["boustrophedon(A000040)"],
    "Binomial transform of A000040.": ["binomial_transform(A000040)"],
    "Inverse binomial transform of A000040.": ["inverse_binomial_transform(A000040)"],
    "Second binomial transform of A000040.": ["binomial_transform(binomial_transform(A000040))"],
    "Positions of 3 in A000005.": ["positions(A000005,3)"],
    "Positions of 0's in A000005.": ["positions(A000005,0)"],
    "Numbers k such that A000005(k) = 4.": ["positions(A000005,4)"],
    "Records in A000005.": ["records(A000005)"],
    "Where records occur in A000005.": ["record_positions(A000005)"],
    "Complement of A000040.": ["missing_from(A000040,1)", "missing_from(A000040,0)"],
    "Inverse permutation to A006368.": ["inverse(A006368)"],
    "a(n) = A000203(n) - 2*n.": ["A000203(n)-2*n"],
    "a(n) = A000005(A000010(n)).": ["A000005(A000010(n))"],
    # not what they look like at first
    "Partial sums of A000203 and A000005.": [],
    "Partial sums of primes.": [],
    "Positions of 3 in A000005 that are squares.": [],
    "Numbers k such that A000005(n) = 4.": [],
    "Conjecture: partial sums of A000203.": [],
}


def test_reading():
    for name, expected in READ.items():
        found = suggestions(entry(name))
        # oeis_closed_forms.py can add other ways to read a formula
        assert found[:len(expected)] == expected and (expected or not found), (name, found)
    # what is said in a comment as a fact counts too, but not a guess
    assert suggestions(entry("A name.", more="%F A999999 Partial sums of A000010.\n")) == ["sums(A000010)"]
    assert suggestions(entry("A name.", more="%F A999999 Conjecture: partial sums of A000010.\n")) == []


SIGMA_SUMS = "1 4 8 15 21 33 41 56 69 87 99 127 141 165 189 220"


def test_rows(tool, seqcalc):
    comma = lambda terms: terms.replace(" ", ",")
    sums = list(map(int, SIGMA_SUMS.split()))
    twice = [sum(sums[:i + 1]) for i in range(len(sums))]
    thrice = [sum(twice[:i + 1]) for i in range(len(twice))]
    entries = [
        (900000, entry("Partial sums of A900001.", 1, ",".join(map(str, thrice)), 900000)),  # has to wait for two rounds
        (900001, entry("Partial sums of A900002.", 1, ",".join(map(str, twice)), 900001)),  # needs the next one
        (900002, entry("Partial sums of A000203.", 1, comma(SIGMA_SUMS), 900002)),
        (900003, entry("a(n) = A000203(n) + 1.", 1, "7," + ",".join(str(b - a + 1) for a, b in zip(sums, sums[1:])), 900003)),
        (900004, entry("Partial sums of A000005.", 1, comma(SIGMA_SUMS), 900004)),      # that isn't true
        (900005, entry("Partial sums of A900006.", 1, comma(SIGMA_SUMS), 900005)),      # these two need each other
        (900006, entry("First differences of A900005.", 1, "1,3,4,7,6,12,8,15,13,18", 900006)),
        (900007, entry("Something else.", 1, "1,2,3,5,8", 900007)),
        (900008, entry("Partial sums of A900010.", 0, "1,3,7,15,31,63,127,255,511,1023", 900008)),  # in the table already
        (40, entry("Partial sums of A001223.", 1, "2,3,5,7,11,13,17,19,23,29", "000040")),  # in C++
    ]
    other = "A900010,0,recurrence,proven,2,1,\n"
    with tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "tables"
        output.mkdir()
        header = "sequence,offset,kind,status,coefficients,first_terms,formula\n"
        # The row of A900002 from before is replaced, and the one that isn't about these sequences stays.
        (output / "900.csv").write_text(header + "A900002,1,transform,,5,,sums(A000005)\n" + other, encoding="utf-8")
        lines, left_out = transforms.rows_for(tool, output, entries)
        rows = {f"A{id:06}": line.rstrip().split(",", 3)[3] for id, line in lines}
        assert set(rows) == {"A900000", "A900001", "A900002", "A900003", "A900008"}, rows
        assert rows["A900001"].endswith(",,sums(A900002)") and rows["A900002"].endswith(",,sums(A000203)")
        assert rows["A900003"].endswith(",7,A000203(n)+1"), rows  # its first term is another one
        assert int(rows["A900002"].split(",")[1]) >= 10000
        needs = "needs a sequence that isn't native"
        nothing = "nothing about other sequences that can be read"
        assert left_out == {900004: "doesn't give the terms", 900005: needs, 900006: needs, 900007: nothing,
                            40: "built in already"}, left_out
        table = (output / "900.csv").read_text(encoding="utf-8")
        assert table.count("A900002,") == 1 and other in table

        def terms(id, count):
            result = subprocess.run([seqcalc, id, f"1..{count}", "--data", folder], check=True, capture_output=True, text=True)
            return [int(line.split()[1]) for line in result.stdout.splitlines()]
        sigma = [sum(d for d in range(1, n + 1) if n % d == 0) for n in range(1, 101)]
        assert terms("A900002", 100) == [sum(sigma[:n]) for n in range(1, 101)]
        assert terms("A900001", 60) == [sum(sum(sigma[:k]) for k in range(1, n + 1)) for n in range(1, 61)]
        assert terms("A900003", 100) == [7] + [s + 1 for s in sigma[1:]]
        # once more, for one of them: the same row, and nothing is there twice
        assert transforms.rows_for(tool, output, entries[3:4])[0][0] in lines
        assert (output / "900.csv").read_text(encoding="utf-8") == table


def test_end_of_bfile():
    """A row goes at least to the end of a b-file that is longer than what fit_formula gets."""
    usual = transforms.end_of_bfile
    try:
        for end, fitted, largest in ((524287, 300000, 524287), (1000, 300000, 300000), (None, 300000, 300000), (9, "", "")):
            transforms.end_of_bfile = lambda id: end
            line = transforms.line_for(900001, 0, [1, 2], ["fits", "", "1", str(fitted), "sums(A000203)"])
            assert line == (900001, f"A900001,0,transform,,{largest},1,sums(A000203)\n"), line
    finally:
        transforms.end_of_bfile = usual


def test_reuse(tool):
    """The answers of a long run are kept, but not when the tables have changed: then more sequences are native."""
    usual = power_series.FITTED, transforms.GROUP
    transforms.GROUP = 1  # so that two sequences are a long run
    try:
        with tempfile.TemporaryDirectory() as folder:
            power_series.FITTED = Path(folder) / "fitted"
            output = Path(folder) / "tables"
            output.mkdir()
            table = output / "900.csv"
            header = "sequence,offset,kind,status,coefficients,first_terms,formula\n"
            table.write_text(header, encoding="utf-8")
            questions = [(900001, 0, [1, 3, 7, 15, 31, 63, 127, 255], ["sums(A900010)"]),
                         (900002, 1, list(map(int, SIGMA_SUMS.split())), ["sums(A000203)"])]
            before = transforms.fit(tool, output, questions)
            assert before[900001] == ["none", "needs A900010"] and before[900002][0] == "fits", before
            assert transforms.fit(tool, output, questions) == before
            assert len(list(power_series.FITTED.iterdir())) == 2  # one for each group, used twice
            table.write_text(header + "A900010,0,recurrence,proven,2,1,\n", encoding="utf-8")
            after = transforms.fit(tool, output, questions)
            assert after[900001][0] == "fits" and after[900002] == before[900002], after
    finally:
        power_series.FITTED, transforms.GROUP = usual


if __name__ == "__main__":
    test_reading()
    test_end_of_bfile()
    test_reuse(str(Path(sys.argv[1]).resolve()))
    test_rows(*(str(Path(path).resolve()) for path in sys.argv[1:3]))
    print("ok")
