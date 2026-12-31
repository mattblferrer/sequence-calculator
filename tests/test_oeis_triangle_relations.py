"""Tests scripts/oeis_triangle_relations.py, which reads from OEIS entries how triangles are made from others, and what
scripts/triangles.py makes of that with the program fit_triangle.

usage: python tests/test_oeis_triangle_relations.py path/to/fit_triangle path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import triangles  # noqa: E402
from oeis_triangle_relations import aliases, mentions, regular, suggestions  # noqa: E402
from recurrences import csv_line, write_table  # noqa: E402
from test_oeis_triangles import entry, terms_of  # noqa: E402

OTHERS = {7318: (0, "rows 0 0 n"), 12: (0, ""), 5: (1, ""), 8277: (1, "rows 1 1 n"), 900001: (0, "rows 0 0 n 500"),
          900002: (0, "up 0 0"), 900003: (1, "rows 1 0 2*n"), 900004: (1, "down 1 1"), 900005: (1, "rows 0 1 n")}


def made(*lines, **more):
    return suggestions(999999, entry(*lines, **more), OTHERS)[1]


def test_layouts():
    assert regular("rows 0 0 n 99") == ("rows", 0, 0) and regular("rows 1 0 n-1") == ("rows", 1, 0)
    assert regular("rows 0 1 n") == ("rows", 1, 1)  # row 0 is empty
    assert regular("up 0 1") == ("up", 0, 1)
    assert not regular("rows 0 0 2*n") and not regular("rows 0 0 n+1") and not regular("")


def test_products():
    first = lambda *lines: made(*lines)[0]  # noqa: E731
    assert first("%N A007318 * A900001 as infinite lower triangular matrices.") == (
        "rows 0 0 n|sum(m=k,n,binomial(n,m)*A900001(m,k))")
    # rows that start with 1, and an array by antidiagonals, as a matrix
    assert first("%N Triangle read by rows, A900001 * A008277.") == "rows 0 0 n|sum(m=k,n,A900001(n,m)*A008277(m+1,k+1))"
    assert first("%N A900001 * A900002.") == "rows 0 0 n|sum(m=k,n,A900001(n,m)*A900002(m-k,k))"
    # a sequence is a diagonal matrix
    assert first("%N A900001 * A000005 as a diagonalized matrix.") == "rows 0 0 n|A900001(n,k)*A000005(k+1)"
    assert first("%N A900001 * (A000005 * 0^(n-k)).") == "rows 0 0 n|A900001(n,k)*A000005(k+1)"
    # powers, sums and numbers
    assert first("%N A900001^2.") == "rows 0 0 n|sum(m=k,n,A900001(n,m)*A900001(m,k))"
    assert first("%N 2*A900001 - A000012.") == "rows 0 0 n|2*A900001(n,k)-1"
    assert "sum(m=k,n,sum(j=m,n,A900001(n,j)*A900001(j,m))*A900001(m,k))" in first("%N Matrix cube of triangle A900001.")
    # inverses, on both sides
    assert first("%N Matrix inverse of A900001.") == (
        "rows 0 0 n|(if(n=k,1,0)-sum(m=k,n-1,A900001(n,m)*T(m,k)))/A900001(n,n)")
    assert first("%N A900001^(-1) * A007318.") == (
        "rows 0 0 n|(binomial(n,k)-sum(m=k,n-1,A900001(n,m)*T(m,k)))/A900001(n,n)")
    assert first("%N A007318 * A900001^(-1).") == (
        "rows 0 0 n|(binomial(n,k)-sum(m=k+1,n,T(n,m)*A900001(m,k)))/A900001(k,k)")
    assert first("%N A900001 * A007318^(-1).") == "rows 0 0 n|sum(m=k,n,A900001(n,m)*(-1)^(m-k)*binomial(m,k))"
    # rows of different lengths, one that isn't native, and a conjecture
    assert not made("%N A900003 * A900001.") and not made("%N A123456 * A900001.")
    assert not made("%N x", "%F Conjecture: this is A900001 * A007318.")


def test_words():
    assert made("%N Mirror of the triangle A900001.")[0] == "rows 0 0 n|A900001(n,n-k)"
    assert made("%N x", "%C Row reversed version of A900003.")[0] == "rows 1 0 2*n|A900003(n,2*n-k)"
    assert "up 1 1|A900004(k,n)" in made("%N Transpose of square array A900004.")
    assert "rows 0 0 n|sum(j=0,k,A900001(n,j))" in made("%N Partial sums of the rows of A900001.")
    assert "A900001(n,k+1)-A900001(n,k)" in made("%N First differences of each row of A900001.")
    assert "rows 0 0 n|abs(A900001(n,k))" in made("%N x", "%Y Unsigned version of A900001.")
    assert not made("%N x", "%Y Cf. A900001.")  # no word for what it is
    said = mentions([(900001, entry("%N x", "%Y A999999 is the mirror image.")), (900002, entry("%N x", "%Y Cf. A999999."))])
    assert [id for id, _ in said[999999]] == [900001]
    assert suggestions(999999, entry("%N x"), OTHERS, said[999999])[1][0] == "rows 0 0 n|A900001(n,n-k)"
    assert aliases(entry("%N T(n,k) = E2(n,k)*f(k), where E2 are the numbers A900001 and f = A000005."), OTHERS) == {
        "E2": ("A900001", 2), "f": ("A000005", 1)}


def test_fit(tool, seqcalc):
    """The whole way, where the third one needs the second, which needs the first"""
    size = 12
    first = [[comb(n, k) * (k + 1) ** 2 + (n > k) for k in range(n + 1)] for n in range(size)]
    mirror = [row[::-1] for row in first]
    ones = [[sum(mirror[m][k] for m in range(k, n + 1)) for k in range(n + 1)] for n in range(size)]  # A000012 * mirror
    plus = [[3 * value + n for value in row] for n, row in enumerate(ones)]
    entries = [(999001, entry("%N x", terms=terms_of(first))), (999002, entry("%N Mirror of the triangle A999001.", terms=terms_of(mirror))),
               (999003, entry("%N A000012 * A999002.", terms=terms_of(ones))),
               (999004, entry("%N Triangle T(n,k) = 3*A999003(n,k) + n.", terms=terms_of(plus))),
               (999005, entry("%N Mirror of the triangle A999003.", terms=terms_of(first)))]
    known = [(999001, csv_line(["A999001", 0, "triangle", "", "rows 0 0 n", "", "binomial(n,k)*(k+1)^2+if(n>k,1,0)"]))]
    with tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "tables"
        output.mkdir()
        write_table(output, known, stays=lambda row: False)
        waiting = {id: "nothing" for id, _ in entries[1:]}
        lines, left_out = triangles.rows_from_others(tool, output, entries, known, waiting)
        rows = {id: next(csv.reader([line])) for id, line in lines}
        assert set(rows) == {999001, 999002, 999003, 999004} and left_out == {999005: "doesn't give the terms"}, (rows, left_out)
        assert rows[999002][6] == "A999001(n,n-k)" and rows[999003][6] == "sum(m=k,n,A999002(m,k))"
        assert rows[999004][6] == "3*A999003(n,k)+n"
        # the entry (20, 3), which isn't in any of them
        expected = 3 * sum(comb(m, m - 3) * (m - 2) ** 2 + (3 > 0) for m in range(3, 21)) + 20
        result = subprocess.run([seqcalc, "--data", folder, "A999004", str(20 * 21 // 2 + 3)], capture_output=True, text=True)
        assert result.stdout.split()[:1] == [str(expected)], (result.stdout[:200], result.stderr[:200], expected)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    test_layouts()
    test_products()
    test_words()
    test_fit(*sys.argv[1:])
    print("all right")
