"""Tests how formulas for a(n) get from OEIS entries into the tables: oeis_closed_forms.py reads them, fit_formula
checks them, and formulas.py writes the rows.

usage: python test_closed_forms.py path/to/fit_formula path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
from formulas import fit, rows_for  # noqa: E402
from oeis_closed_forms import suggestions  # noqa: E402
from recurrences import csv_line, write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formulas.longer_list = lambda *_: None

SQUARES = [n * n for n in range(30)]


def entry(*lines):
    return "\n".join(f"{line[:2]} A999999 {line[3:]}" for line in lines)


def found(*lines):
    return suggestions(entry(*lines))


def first(line):
    return next(iter(found(line)), None)


# ---- reading ----

def test_formulas():
    for line, expected in {
        "%N a(n) = n^2.": "n^2",
        "%F a(n) = binomial(2*n, n)/(n+1).": "binomial(2*n,n)/(n+1)",
        "%F a(n) = Sum_{k=0..n} C(n,k)^2.": "sum(k=0,n,binomial(n,k)^2)",
        "%F a(n) = Sum_{d|n} phi(d)*2^(n/d)/n.": "sumdiv(k,n,A000010(k)*2^(n/k)/n)",
        "%F a(n) = Product_{d|n} d.": "proddiv(k,n,k)",
        "%F a(n) = Sum_{p|n, p prime} p*tau(n/p).": "sumprimes(n,p*A000005(n/p))",
        "%F a(n) = Product_{p prime, p|n} (p+1).": "prodprimes(n,p+1)",
        "%F a(n) = Sum_{d|n} Sum_{p|d} p.": "sumdiv(k,n,sumprimes(k,p))",
        "%F a(n) = floor(n*(1+2^(2/3))).": "floor(n*(1+root(2,3)^2))",
        "%F a(n) = n + floor((3*n)^(1/3) - 2/3).": "n+floor(root(3*n,3)-2/3)",
        "%F a(n) = (p^p-1)/(p-1) where p = prime(n).": "(A000040(n)^A000040(n)-1)/(A000040(n)-1)",
        "%F a(n) = 1^2 + 2^2 + ... + n^2.": "sum(k=1,n,k^2)",
        "%F a(n) = n!!.": "product(k=0,floor((n-1)/2),n-2*k)",
        "%F a(n) = |Stirling1(n,2)|.": "abs((-1)^(n-2)*stirling1(n,2))",
        "%N Wilson remainders: a(n) = ((p-1)!+1)/p mod p, where p = prime(n).":
            "(((A000040(n)-1)!+1)/A000040(n))%A000040(n)",
        "%N a(n) = 3^n reduced modulo 2^n.": "3^n%2^n",
        "%F a(n) = 2*n + (n mod 2).": "2*n+n%2",
        "%N a(n) = integer nearest n*(1+sqrt(2)).": "round(n*(1+sqrt(2)))",
        "%N a(n) = floor(e^((n-1)/2)).": "floor(exp((n-1)/2))",
        "%N a(n) = round( Gamma(n+1/4)/Gamma(1/4) ).": "round(product(k=0,n-1,k+1/4))",
        "%N a(n) = floor( Gamma(n+1/2) ).": "floor((sqrt(pi)*(2*n)!/(4^n*n!)))",
        "%F a(n) = Gamma(n)*Gamma(2*n-1).": "(n-1)!*(2*n-2)!",
        "%N Powers of fourth root of 21 rounded to nearest integer.": "round(root(21,4)^n)",
        "%N Powers of 12th root of 3 rounded down.": "floor(root(3,12)^n)",
        "%F a(n) = Sum_{k=1..n} sign(n-2*k).": "sum(k=1,n,sign(n-2*k))",
        "%F a(n) = F(2*n) + F(3).": "F(2*n)+F(3)",  # Fibonacci numbers, not hypergeometric functions
        "%F a(n) = 2**(n+1).": "2^(n+1)",
    }.items():
        assert first(line) == expected, (line, found(line))


def test_definitions_and_notation():
    # several definitions after "where", products of letters, and [] for floor
    assert first("%N n+[nr/s]+[nt/s], where r=sqrt(2), s=sqrt(3), t=sqrt(5), and []=floor.") == \
        "n+floor(n*sqrt(2)/sqrt(3))+floor(n*sqrt(5)/sqrt(3))"
    assert first("%N a(n) = [1/r]+[2/r]+...+[n/r], where r = golden ratio = (1+sqrt(5))/2 and []=floor.") == \
        "sum(k=1,n,floor(k/((1+sqrt(5))/2)))"
    assert first("%F a(n) = floor(n*r + h), where r = sqrt(Pi), h = -1/2.") == "floor(n*sqrt(pi)+((-1)/2))"
    # [x] can be floor(x) without a note, so both are tried, but not in [x^n]
    assert found("%N a(n) = 2^(n-1) + 2^[ n/2 ] - F(n+3).") == ["2^(n-1)+2^(n/2)-F(n+3)", "2^(n-1)+2^floor(n/2)-F(n+3)"]
    assert found("%F a(n) = [x^n] (1+x)^(2*n).") == []
    # A023864, which once never ended. fit_formula finds out that this isn't it
    assert found("%N a(n) = k*t(n), where k=floor((n+1)/2) and t = (F(2), F(3), F(4), ...), F(n) = Fibonacci(n).") == ["F(n)"]
    assert found("%F a(n) = s_{1} + s_{2} + ... + s_{n}.") == []  # braces, which once made it fail


def test_refused():
    for line in ("%F a(n) = Sum_{k=0..n} f(k).",               # an unknown function
                 "%F Conjecture: a(n) = 2^n.",                  # not a fact
                 "%F a(n) = 3*a(n-1) - a(n-2).",                # a recurrence, which is another family
                 "%F a(n) = n*x."):                             # an unknown name
        assert found(line) == [], (line, found(line))


# ---- checking ----

def answers(*questions):
    return fit(sys.argv[1], questions)


def test_fit():
    roots = [isqrt(n) for n in range(30)]
    results = answers(
        (999999, 0, SQUARES, ["nonsense(", "n^3", "n^2"]),
        (999998, 0, [5] + SQUARES[1:], ["n^2"]),                    # one term before the formula holds
        (999997, 0, roots, ["floor(sqrt(n))"]),
        (999996, 0, SQUARES[:3], ["n^2"]),
        (45, 0, [0, 1, 1, 2, 3, 5, 8, 13, 21, 34], ["round(((1+sqrt(5))/2)^n/sqrt(5))"]),
    )
    assert results[0][:3] == ["fits", "2", "0"] and results[0][4] == "n^2", results[0]
    assert results[0][3] == "", results[0]                         # good to 10^18
    assert results[1][:3] == ["fits", "0", "1"], results[1]
    assert results[2][:3] == ["fits", "0", "0"], results[2]
    assert [row[:2] for row in results[3:]] == [["none", "too few terms to compare with"], ["none", "built in already"]]
    assert answers((999999, 0, SQUARES[:-1] + [0], ["n^2"])) == [["none", "doesn't give the terms"]]


def test_recurrences():
    for line, expected in {
        "%N a(n) = n*a(n-1) + 1, a(0) = 0.": "n*a(n-1)+1",
        "%N a(n+1) = n*a(n) + a(n-1) with a(0)=1, a(1)=0.": "(n-1)*a(n-1)+a(n-2)",
        "%N a(n+2) = (a(n+1)^2 + 1)/a(n).": "(a(n-1)^2+1)/a(n-2)",
        "%N a(n) = n - a(a(n-1)) - a(a(n-2)).": "n-a(a(n-1))-a(a(n-2))",
        "%F a(n) = a(floor(n/2)) + a(ceiling(n/2)) + n.": "a(floor(n/2))+a(ceiling(n/2))+n",
        "%F a(n) = Sum_{k=0..n-1} a(k)*a(n-1-k).": "sum(k=0,n-1,a(k)*a(n-1-k))",
        # equations, by the term that is furthest on
        "%F n*a(n) = 2*(2*n-1)*a(n-1).": "2*(2*n-1)*a(n-1)/n",
        "%F D-finite with recurrence: n*a(n) - (2*n-1)*a(n-1) + 3*a(n-2) = 0.": "((2*n-1)*a(n-1)-3*a(n-2))/n",
        "%F a(n)*a(n-3) = a(n-1)*a(n-2) + 1.": "(a(n-1)*a(n-2)+1)/a(n-3)",
        "%F 0 = a(n) + a(n+1) - a(n+2).": "a(n-2)+a(n-1)",
    }.items():
        read = suggestions(entry(line), recurrences=True)
        assert expected in read, (line, read)
        assert expected not in found(line), line  # only if asked for
    for line in ("%F a(n)^2 - a(n-1) = 3.", "%F Conjecture: n*a(n) = a(n-1).",
                 "%F a(n)*(a(n)+1) = a(n-1).", "%C n*a(n) = 2*a(n-1)."):
        assert not suggestions(entry(line), recurrences=True), line


def test_fit_recurrences():
    factorials = [1]
    for n in range(1, 30):
        factorials.append(n * factorials[-1])
    doubled = [3]
    while len(doubled) < 12:
        doubled.append(doubled[-1] ** 2 - 2)
    ones = [n.bit_count() for n in range(40)]
    results = answers(
        (999999, 0, factorials, ["(n+1)*a(n-1)", "a(n+1)/(n+1)", "a(n)", "n*a(n-1)"]),
        (999998, 0, factorials[:9] + [7] + factorials[10:], ["n*a(n-1)"]),  # a wrong term, and the one after it
        (999997, 0, doubled, ["a(n-1)^2-2"]),
        (999996, 0, ones, ["a(floor(n/2))+n%2"]),                           # as far as a formula
        (999995, 0, SQUARES, ["a(n-1)+2*n-1", "n^2"]),                      # the formula gets further
        (999994, 0, [n * n for n in range(9)] + list(range(65, 105)), ["a(n-1)+1"]),  # wrong too often at first
        (999993, 0, [1, 2, 4, 8, 16], ["2*a(n-1)"]),                        # small terms, and only four of them given
        (999992, 0, [3 ** 3 ** n for n in range(6)], ["a(n-1)^3"]),         # as few, but long ones
    )
    assert results[0][:3] == ["fits", "3", "1"] and int(results[0][3]) >= 5000, results[0]
    assert results[1][:3] == ["fits", "0", "11"], results[1]
    assert results[2][:3] == ["fits", "0", "1"] and 15 <= int(results[2][3]) < 30, results[2]
    assert results[3] == ["fits", "0", "1", "", "a(floor(n/2))+n%2"], results[3]
    assert results[4] == ["fits", "1", "0", "", "n^2"], results[4]
    assert results[5] == ["none", "gives too many of the first terms wrong"], results[5]
    assert results[6] == ["none", "gives too few terms to compare with"], results[6]
    assert results[7][:3] == ["fits", "0", "1"], results[7]


def test_script():
    """From the entries to a table, and to the calculator."""
    catalan = [comb(2 * n, n) // (n + 1) for n in range(25)]
    entries = [
        (999997, entry("%N Catalan numbers.", "%O 0,3", f"%S {','.join(map(str, catalan))}",
                       "%F a(n) = binomial(2*n,n)/(n+1).")),
        (999998, entry("%N a(n) = n^2.", "%O 0,3", "%S " + ",".join(map(str, SQUARES)))),
        (999999, entry("%N Primes.", "%O 1,1", "%S 2,3,5,7,11,13,17,19,23,29")),
    ]
    lines, left_out = rows_for(sys.argv[1], entries)
    assert [id for id, _ in lines] == [999997, 999998]
    assert left_out == {999999: "no formula for a(n) that can be read"}
    other = csv_line(["A999000", 0, "recurrence", "proven", "2", "1", ""])
    old = csv_line(["A999998", 0, "formula", "", "", "", "n^3"])
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name) / "tables"
        write_table(folder, [(999000, other), (999998, old)], stays=lambda row: True)
        write_table(folder, lines, stays=lambda row: row["sequence"] != "A999998")
        with (folder / "999.csv").open(encoding="utf-8", newline="") as file:
            rows = list(csv.DictReader(file))
        assert [row["sequence"] for row in rows] == ["A999000", "A999997", "A999998"]
        assert rows[2]["formula"] == "n^2"
        for id, n, expected in (("A999000", 10, 1024), ("A999997", 300, comb(600, 300) // 301),
                                ("A999998", 10**12, 10**24)):
            result = subprocess.run([sys.argv[2], id, str(n), "--data", name], capture_output=True, text=True)
            assert result.stdout.strip() == str(expected), (id, result.stdout, result.stderr)


def test_larger():
    """--largest keeps the formulas and other rows, and only makes the largest n larger, if that is practical."""
    rows = {"A999000": [0, "recurrence", "proven", "2", "1", ""],
            "A999001": [0, "formula", "", "20", "7 7", "binomial(2*n,n)"],  # practical far beyond 20
            "A999002": [0, "formula", "", "19", "", "2^(2^n)"],             # 2^(2^30) has far too many digits
            "A999003": [0, "formula", "", "", "", "n^2"],                   # no largest n
            "A999004": [0, "formula", "", "50", "", "n+1"]}                 # none is needed any more
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        write_table(folder, [(int(id[1:]), csv_line([id, *row])) for id, row in rows.items()], stays=lambda row: True)
        formulas.OUTPUT = folder
        formulas.raise_largest(sys.argv[1], folder)
        with (folder / "999.csv").open(encoding="utf-8", newline="") as file:
            after = {row["sequence"]: list(row.values())[1:] for row in csv.DictReader(file)}
    largest = {id: row[3] for id, row in after.items()}
    assert int(largest.pop("A999001")) >= 100000, after
    assert int(largest.pop("A999002")) in (19, 20, 21), after
    assert largest == {"A999000": "2", "A999003": "", "A999004": ""}, after
    for id, row in rows.items():
        assert after[id][:3] + after[id][4:] == [str(cell) for cell in row[:3] + row[4:]], (id, after[id])


def test_iverson_brackets():
    where = "where [ ] is the Iverson bracket"
    for text, expected in (
        (f"a(n) = Sum_{{k=1..n}} [gcd(k,n) = 1], {where}.", "sum(k=1,n,(gcd(k,n)=1))"),
        (f"a(n) = Sum_{{k=1..n}} (1 - [k^2 >= n]), {where}.", "sum(k=1,n,1-(n<=k^2))"),
        (f"a(n) = Sum_{{i=1..n}} i*[Omega(i) = 2]*c(n-i), {where}, c = A010051 and Omega = A001222.",
         "sum(k=1,n,k*(A001222(k)=2)*A010051(n-k))"),
        (f"a(n) = Sum_{{k=1..n}} [d(k) = d(n) = 2], {where}.",
         "sum(k=1,n,(A000005(k)=A000005(n))*(A000005(n)=2))"),
    ):
        found = suggestions(entry("%N test", "%O 1,1", "%S 1,2,3", f"%F {text}"))
        assert found == [expected], (text, expected, found)


def test_factor_names():
    for text, expected in (
        ("%F a(n) = sopf(prime(n) - 3).", "A008472(A000040(n)-3)"),
        ("%F a(n) = sopfr(n) + usigma(n) + pod(n).", "A001414(n)+A034448(n)+A007955(n)"),
        ("%F a(n) = PrimeNu(n) + PrimeOmega(n) + CarmichaelLambda(n).",
         "A001221(n)+A001222(n)+A002322(n)"),
        ("%F a(n) = issquarefree(n) + isprime(n).", "A008966(n)+A010051(n)"),
        ("%F a(n) = CatalanNumber(n).", "A000108(n)"),
    ):
        found = suggestions(entry("%N test", "%O 1,1", "%S 1,2,3", text))
        assert expected in found, (text, expected, found)


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("closed form tests passed")


if __name__ == "__main__":
    main()
