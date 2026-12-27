"""Tests how continued fractions get from OEIS entries into the tables: continued_fractions.py reads the entries,
fit_constants checks the expressions, and continued_fractions.py writes the rows.

usage: python test_continued_fractions.py path/to/fit_constants path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import continued_fractions  # noqa: E402
from constants import fit  # noqa: E402
from continued_fractions import (digits_known, has_expansion, named_digits, part_and_constant, related,  # noqa: E402
                                 rows_for, with_powers_of_e, with_starts)
from recurrences import COLUMNS, csv_line  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
continued_fractions.longer_list = lambda *_: None

PI = [3, 7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14, 2, 1, 1, 2, 2, 2, 2]
PI_NUMERATORS = [3, 22, 333, 355, 103993, 104348, 208341, 312689, 833719, 1146408, 4272943]
PI_DENOMINATORS = [1, 7, 106, 113, 33102, 33215, 66317, 99532, 265381, 364913, 1360120]
LONG_PI = [*PI, 1, 84, 2, 1, 1, 15, 3, 13, 1, 4, 2, 6, 6, 99]
CUBE_ROOT_OF_2 = [1, 3, 1, 5, 1, 1, 4, 1, 1, 8, 1, 14, 1, 10, 2, 1, 4, 12, 2, 3, 2, 1, 3, 4, 1, 1, 2, 14]
ENGEL_PI = [1, 1, 1, 8, 8, 17, 19, 300, 1991, 2492, 7236, 10586, 34588, 63403]
LOG_2 = [0, 1, 2, 3, 1, 6, 3, 1, 1, 2, 1, 1, 1, 1, 3, 10, 1, 1, 1, 2]


def entry(id, name, terms, *others, offset=0):
    lines = [f"%S {','.join(map(str, terms))}", f"%N {name}", *others, f"%O {offset},1"]
    return id, "\n".join(f"{line[:2]} A{id:06} {line[3:]}" for line in lines)


def test_names():
    for name, expected in {
        "Continued fraction for cube root of 2.": ("terms", "cube root of 2."),
        "Simple continued fraction expansion of Pi.": ("terms", "Pi."),
        "Continued fraction expansion for log_10(2).": ("terms", "log_10(2)."),
        "The simple continued fraction expansion of e.": ("terms", "e."),
        "Partial quotients in continued fraction expansion of Pi.": ("terms", "Pi."),
        "Numerators of convergents to Pi.": ("numerators", "Pi."),
        "Numerators of continued fraction convergents to sqrt(709).": ("numerators", "sqrt(709)."),
        "Numerator of the convergents of the continued fraction for log(2).": ("numerators", "log(2)."),
        "Denominators of the continued fraction convergents of log_10(11).": ("denominators", "log_10(11)."),
        "Apart from two leading terms, denominators of convergents to Pi (A002485 gives numerators).": ("denominators", "Pi"),
        "Numerator of the n-th convergent to e^(2/3).": ("numerators", "e^(2/3)."),
        "Continued fraction for the constant in A065445.": ("terms", "constant in"),
        "Engel expansion of Pi.": ("Engel", "Pi."),
        "Pierce expansion for 1/e.": ("Pierce", "1/e."),
        "Egyptian fraction expansion of sqrt(3).": ("Egyptian", "sqrt(3)."),
        "(Greedy) Egyptian fraction expansion of log 2.": ("Egyptian", "log 2."),
        "Denominators of greedy Egyptian fraction expansion of Pi - 3.": ("Egyptian", "Pi - 3."),
        "Period of continued fraction for sqrt(n).": None,
        "Sum of terms of continued fraction for Pi.": None,
        "Expansion of a continued fraction.": None,
        "Position of first occurrence of n in the continued fraction for Pi.": None,
    }.items():
        found = part_and_constant(name)
        found = found and (found[0], found[1].strip())
        assert found == expected, (name, found)


def test_named_digits():
    for line, expected in {
        "%Y Cf. A016679 (decimal expansion).": [16679],
        "%Y Cf. A010581 = Decimal expansion. - _Some One_, May 08 2009": [10581],
        "%Y Cf. A000796 for decimal expansion. See A007541 for records.": [796],
        "%Y Cf. A014538, A006752 (decimal expansion), A099789.": [6752],
        "%C Decimal expansion is given by A093054.": [93054],
        "%Y Cf. A002951, A002364.": [],
        "%H Someone, The decimal expansion of A000796": [],
    }.items():
        assert named_digits(f"{line[:2]} A999999 {line[3:]}") == expected, line


def test_related():
    _, text = entry(999999, "Continued fraction for A000003.", PI, "%Y Cf. A000001, A000002.", "%C See A000004.", "%Y A000001.")
    assert related(text) == [3, 1, 2], related(text)


def test_known_terms():
    assert digits_known("terms", [1, 2, 3, 4, 5]) == 6 and digits_known("terms", PI) == 20  # 225 is the denominator, not 1393
    assert digits_known("numerators", [3, 22, 333, 355]) == 6
    assert digits_known("Engel", [2, 3, 50]) == 3 and digits_known("Pierce", [3, 4]) == 2  # the product
    assert digits_known("Egyptian", [2, 3, 5000]) == 4  # the last term
    assert digits_known("terms", [1000000000, 1, 1]) == 2  # the first term says little about the constant


def test_expansions():
    assert has_expansion(entry(1, "Engel expansion of Pi.", ENGEL_PI)[1])
    assert not has_expansion(entry(1, "Continued fraction for Pi.", PI)[1])
    assert with_powers_of_e("tanh(1)+sinh(3)") == "((e^2-1)/(e^2+1))+(((e^3)-1/(e^3))/2)"
    assert with_powers_of_e("cosh(1/2)") == "cosh(1/2)"


def test_starts():
    assert list(with_starts(["pi", "solve(sin(x),?)"], "terms", PI)) == [
        "pi", "solve(sin(x),3.141593)", "solve(sin(x),3.14159265358979)"]
    assert list(with_starts(["solve(sin(x),?)"], "terms", [-4, 1, 6, *PI[2:]])) == [
        "solve(sin(x),-3.141593)", "solve(sin(x),-3.14159265358979)"]
    assert list(with_starts(["pi", "solve(sin(x),?)"], "numerators", PI_NUMERATORS)) == ["pi"]


def test_fit(tool):
    def answer(part, terms, *expressions):
        return fit(tool, [(999999, 0, terms, part, list(expressions))])[0]

    assert answer("terms", PI, "e", "pi") == ["fits", "1", "pi", "terms 0"]
    assert answer("terms", LOG_2[1:], "log(2)") == ["fits", "0", "log(2)", "terms 1"]  # without the 0
    assert answer("numerators", [0, 1, *PI_NUMERATORS], "pi") == ["fits", "0", "pi", "numerators -2"]
    assert answer("denominators", [0, *PI_DENOMINATORS], "pi") == ["fits", "0", "pi", "denominators -1"]
    assert answer("denominators", PI_DENOMINATORS, "pi") == ["fits", "0", "pi", "denominators 0"]
    assert answer("terms", PI, "3-pi-3") == ["fits", "0", "-(3-pi-3)", "terms 0"]  # the terms of the number without its sign
    assert answer("terms", [*PI[:-1], 3], "pi") == ["wrong", "different from term 20 of 20"]
    assert answer("terms", [4, *PI[1:]], "pi") == ["wrong", "the first terms are different"]
    assert answer("Engel", ENGEL_PI, "e", "pi") == ["fits", "1", "pi", "Engel 0"]
    assert answer("Pierce", [3, 22, 118, 383, 571, 635], "1/pi") == ["fits", "0", "1/pi", "Pierce 0"]
    assert answer("Egyptian", [8, 61, 5020, 128541455], "pi-3") == ["fits", "0", "pi-3", "Egyptian 0"]
    assert answer("Engel", ENGEL_PI, "-pi")[0] == "wrong"  # only for positive numbers
    assert answer("terms", PI, "pi+")[0] == "wrong"


def test_rows(tool, seqcalc):
    digits = "3141592653589793238462643383279502884197"
    others = {id: text for id, text in [entry(1, "Decimal expansion of Pi.", digits, offset=1)]}
    entries = [
        entry(999001, "Continued fraction for Pi.", PI),
        entry(999002, "Continued fraction for Someone's constant.", PI, "%Y Cf. A000001 (decimal expansion)."),
        entry(999003, "Numerators of convergents to Pi.", [*PI_NUMERATORS, 5419351, 80143857], offset=1),
        entry(999004, "Continued fraction for Pi.", [*LOG_2, 1, 1, 6, 1, 1, 3, 1, 23]),
        entry(999005, "Continued fraction for Pi.", PI[:4]),
        entry(999006, "Continued fraction for Someone's constant.", PI, "%Y Cf. A000001."),  # few digits for only that
        entry(999009, "Continued fraction for Someone's constant.", LONG_PI, "%Y Cf. A000001."),
        entry(999010, "Continued fraction for Someone's constant.", LONG_PI, "%Y Cf. A000002."),
        entry(999011, "Continued fraction of the solution of x^3 - 2 = 0.", CUBE_ROOT_OF_2),
        entry(999012, "Engel expansion of Pi.", ENGEL_PI, offset=1),
        entry(999007, "Period of the continued fraction for sqrt(n).", PI),
        entry(999008, "Conjectured continued fraction for Pi.", PI),
    ]
    lines, left_out = rows_for(tool, entries, lambda ids: [(id, others[id]) for id in ids],
                               lambda id: id == 1, Path("no such folder"))
    assert dict(lines) == {999001: "A999001,0,fraction,,terms 0,,pi\n", 999002: "A999002,0,fraction,,terms 0,,pi\n",
                           999003: "A999003,1,fraction,,numerators 0,,pi\n", 999009: "A999009,0,fraction,,terms 0,,pi\n",
                           999011: 'A999011,0,fraction,,terms 0,,"solve(x^3-2,1.259921)"\n',
                           999012: "A999012,1,fraction,,Engel 0,,pi\n"}, lines
    assert "doesn't fit" in left_out[999004] and left_out[999005] == "too few known terms", left_out
    assert left_out.keys() == {999004, 999005, 999006, 999007, 999008, 999010}, left_out

    with tempfile.TemporaryDirectory() as folder:
        (Path(folder) / "tables").mkdir()
        table = csv_line(COLUMNS) + "".join(line for _, line in lines)
        (Path(folder) / "tables" / "999.csv").write_text(table, encoding="utf-8", newline="\n")
        result = subprocess.run([seqcalc, "--data", folder, "A999003", "1..11"], capture_output=True, text=True)
        assert list(map(int, result.stdout.split()[1::2])) == PI_NUMERATORS, result


def main():
    tool, seqcalc = (str(Path(path).resolve()) for path in sys.argv[1:3])
    test_names()
    test_named_digits()
    test_related()
    test_known_terms()
    test_expansions()
    test_starts()
    test_fit(tool)
    test_rows(tool, seqcalc)
    print("continued fractions tests passed")


if __name__ == "__main__":
    main()
