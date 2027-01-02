"""Tests how sequences made from others get from OEIS entries into the tables: oeis_transforms.py reads the entries, and
transforms.py writes the rows of TF.

usage: python test_transforms.py path/to/fit_formula path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
import oeis_pari_lists  # noqa: E402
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
    "Position of n-th 2 in A020906.": ["positions(A020906,2)"],
    "Positions of 0's in {A327174(n) : n > 0}.": ["positions(A327174,0)"],
    "Indices of 0's in A090303.": ["positions(A090303,0)"],
    "Positions of odd terms in A004001.": ["positions(modulo(A004001,2),1)"],
    "Positions of even numbers in A024412.": ["positions(modulo(A024412,2),0)"],
    "Positions of multiples of 3 in A204890 (differences of primes).": ["positions(modulo(A204890,3),0)"],
    "Positions of numbers in A000462 that end in 2.": ["positions(modulo(A000462,10),2)"],
    "Indices of prime terms in A255004.": ["prime_positions(A255004)"],
    "a(n)=(# 1's)-(# 0's) in first n terms of A030353.": [
        "sums(terms(0,if(A030353(n)=1,1,if(A030353(n)=0,-1,0))))",
        "sums(terms(1,if(A030353(n)=1,1,if(A030353(n)=0,-1,0))))",
    ],
    "Index of first occurrence of n in A005229.": ["first_positions(A005229,0)", "first_positions(A005229,1)"],
    "First occurrence of n in A007599.": ["first_positions(A007599,0)", "first_positions(A007599,1)"],
    "a(n) = position of n in A026136.": ["inverse(A026136)", "first_positions(A026136,0)", "first_positions(A026136,1)"],
    "Numbers k such that A000005(k) = 4.": ["positions(A000005,4)"],
    "Records in A000005.": ["records(A000005)"],
    "Record high values in A064413.": ["records(A064413)"],
    "Where records occur in A000005.": ["record_positions(A000005)"],
    "Where record values occur in A113504.": ["record_positions(A113504)"],
    "Positions of record values in A030727.": ["record_positions(A030727)"],
    "Complement of A000040.": ["missing_from(A000040,1)", "missing_from(A000040,0)"],
    "Numbers missing from A038161.": ["missing_from(A038161,1)", "missing_from(A038161,0)"],
    "Run lengths in A071542.": ["run_lengths(A071542)"],
    "Lengths of runs in A048820.": ["run_lengths(A048820)"],
    "Length of n-th run of 0's in A030302.": ["run_lengths_of(A030302,0)"],
    "Fixed points of A000045.": ["fixed_points(A000045)"],
    "Inverse permutation to A006368.": ["inverse(A006368)"],
    "a(n) = A000203(n) - 2*n.": ["A000203(n)-2*n"],
    "a(n) = A000005(A000010(n)).": ["A000005(A000010(n))"],
    "Dirichlet convolution of A000010 with itself.": ["dirichlet(A000010,A000010)"],
    "Dirichlet convolution of A003961 with the Dirichlet inverse of A048673, where A003961 is multiplicative.":
        ["dirichlet(A003961,inverse_dirichlet(A048673))"],
    "Dirichlet convolution of A000027 with A349348 (Dirichlet inverse of A252463).": ["dirichlet(A000027,A349348)"],
    "Dirichlet inverse of A003415.": ["inverse_dirichlet(A003415)"],
    "Dirichlet inverse of Mertens function (A002321).": ["inverse_dirichlet(A002321)"],
    "Sum of A063994 and its Dirichlet inverse, where A063994 is a product.": ["plus(A063994,inverse_dirichlet(A063994))"],
    "Parity of A358777, where A358777 is an inverse.": ["modulo(A358777,2)"],
    "M\u00f6bius transform of A000040.": ["moebius_transform(A000040)", "moebius_transform(terms(1,A000040(n-1)))"],
    "Moebius transform of A000031 (starting at term 0).": ["moebius_transform(A000031)", "moebius_transform(terms(1,A000031(n-1)))"],
    "Inverse Moebius transform of A000040.": ["dirichlet(A000040,terms(1,1))"],
    "Denominators of rational valued sequence whose Dirichlet convolution with itself yields Euler's phi (A000010).":
        ["dirichlet_root_denominators(A000010)"],
    "Numerators of the sequence whose Dirichlet convolution with itself yields A001221.": ["dirichlet_root(A001221)"],
    "Ordinal transform of cototient (A051953).": ["ordinal(A051953)"],
    "Number of values of k, 1 <= k <= n, with A000005(k) = A000005(n).": ["ordinal(A000005)"],
    "Restricted growth sequence transform of A046523.": ["restricted_growth(A046523)"],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => A000005(i) = A000005(j) and "
    "phi(i) = phi(j), for all i, j >= 1.": ["restricted_growth(terms(1,A000005(n)),terms(1,A000010(n)))"],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => A046523(A122111(i)) = A046523(A122111(j)), for "
    "all i, j >= 1, where A122111 is a permutation.": ["restricted_growth(terms(1,A046523(A122111(n))))"],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => f(i) = f(j), where f(n) = [A000005(n), A000010(n)] "
    "for n > 1, with f(1) = 0.":
        ["restricted_growth(terms(1,n=1),terms(1,if(n=1,0,A000005(n))),terms(1,if(n=1,0,A000010(n))))"],
    "Number of values of k, 1 <= k <= n, with f(k) = f(n), where f(n) = [A001222(n), A061395(n)].":
        ["ordinal(restricted_growth(terms(1,A001222(n)),terms(1,A061395(n))))"],
    "Number of divisors of A175050(n).": ["A000005(A175050(n))"],
    "a(n) is the number of distinct prime factors of A095137(n).": ["A001221(A095137(n))"],
    "Number of factorizations into composite numbers indexed by prime signatures. A050370(A025487).": ["A050370(A025487(n))"],
    # not what they look like at first
    "Number of divisors of A175050(2*n).": [],
    "Dirichlet convolution of A000010 with the squares.": [],
    "Number of values of k, 1 <= k <= n, with A000005(k) = A000010(n).": [],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => A000005(i) = A000010(j), for all i, j >= 1.": [],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => A000005(i) = A000005(j) and a prime, for all i.": [],
    "Lexicographically earliest infinite sequence such that a(i) = a(j) => f(i) = f(j), where f(n) = [A000005(n), g(n)].": [],
    "Partial sums of A000203 and A000005.": [],
    "Partial sums of primes.": [],
    "Positions of 3 in A000005 that are squares.": [],
    "Numbers k such that A000005(n) = 4.": [],
    "Conjecture: partial sums of A000203.": [],
}


HELPERS = """rgs_transform(invec) = { my(om = Map(), outvec = vector(length(invec)), u=1); (outvec); };
ordinal_transform(invec) = { my(om = Map()); (outvec); };
DirInverseCorrect(v) = { my(u=vector(#v)); u[1] = (1/v[1]); (u) };
DirSqrt(v) = {my(n=#v, u=vector(n)); u[1]=1; u};
"""
RECURSION = """memo = Map();
A000002(n) = if(1==n,1,my(v); if(mapisdefined(memo,n,&v), v, v = -sumdiv(n,d,if(d<n,A000005(n/d)*A000002(d),0)); mapput(memo,n,v); (v)));
"""
# PARI programs, and the transforms in them. Only A000005 and A000010 are native here.
PROGRAMS = {
    "v1 = rgs_transform(vector(up_to, n, [A000005(n), A000010(n)]));\nA999999(n) = v1[n];":
        ["restricted_growth(terms(1,A000005(n)),terms(1,A000010(n)))"],
    "Aux(n) = if(1==n,0,[A000005(n), eulerphi(n)]);\nv1 = rgs_transform(vector(up_to, n, Aux(n)));\nA999999(n) = v1[n];":
        ["restricted_growth(terms(1,1=n),terms(1,if(1=n,0,A000005(n))),terms(1,if(1=n,0,A000010(n))))"],
    "v1 = ordinal_transform(vector(up_to,n,A000005(n)));\nA999999(n) = v1[n];": ["ordinal(terms(1,A000005(n)))"],
    "Aux(n) = [A000005(n), A000010(n)];\nv1 = ordinal_transform(vector(up_to,n,Aux(n)));\nA999999(n) = v1[n];":
        ["ordinal(restricted_growth(terms(1,A000005(n)),terms(1,A000010(n))))"],
    "v1 = DirInverseCorrect(vector(up_to,n,A000005(n)));\nA000003(n) = v1[n];\nA999999(n) = (A000005(n)+A000003(n));":
        ["plus(terms(1,A000005(n)),inverse_dirichlet(terms(1,A000005(n))))"],
    "v1 = DirInverseCorrect(vector(up_to,n,A000005(n)));\nv2 = rgs_transform(vector(up_to,n,[A000010(n),v1[n]]));\nA999999(n) = v2[n];":
        ["restricted_growth(terms(1,A000010(n)),inverse_dirichlet(terms(1,A000005(n))))"],
    "v1 = DirSqrt(vector(up_to, n, A000010(n)));\nA999999(n) = denominator(v1[n]);":
        ["dirichlet_root_denominators(terms(1,A000010(n)))"],
    RECURSION + "A999999(n) = sumdiv(n,d,A000010(n/d)*A000002(d));":
        ["dirichlet(terms(1,A000010(n)),inverse_dirichlet(terms(1,A000005(n))))"],
    RECURSION + "A999999(n) = (A000002(n)%2);": ["modulo(inverse_dirichlet(terms(1,A000005(n))),2)"],
    "f(n) = if(1==n,1,(eulerphi(n)-sumdiv(n,d,if((d>1)&&(d<n),f(d)*f(n/d),0)))/2);\nA999999(n) = numerator(f(n));":
        ["dirichlet_root(terms(1,A000010(n)))"],
    # these can't be read
    "v1 = rgs_transform(vector(up_to, n, [A000005(n), unknown(n)]));\nA999999(n) = v1[n];": [],
    "v1 = other_transform(vector(up_to, n, A000005(n)));\nA999999(n) = v1[n];": [],
    "A000002(n) = if(1==n,1,-sumdiv(n,d,if(d<n,A000002(d)+1,0)));\nA999999(n) = (A000002(n)%2);": [],
    RECURSION + "A999999(n) = sumdiv(n,d,(n+d)*A000002(d));": [],
    "v1 = DirInverseCorrect(vector(up_to,n,A000005(n)));\nA999999(n) = numerator(v1[n]);": [],
}


def test_programs():
    for program, expected in PROGRAMS.items():
        lines = "".join(f"%o A999999 {line}\n" for line in ("(PARI)\n" + HELPERS + program).split("\n"))
        found = oeis_pari_lists.suggestions(entry("A name.", more=lines), 999999, {5, 10}.__contains__)
        assert found[:1] == expected, (program, found)


def test_chosen():
    ledger = {1: SimpleNamespace(family="transforms", batch=1), 2: SimpleNamespace(family="transforms", batch=2),
              3: SimpleNamespace(family="partitions", batch=1)}
    assert transforms.chosen("TF", ledger) == ("transforms", {1, 2})
    assert transforms.chosen("TF-2", ledger) == ("transforms", {2})
    assert transforms.chosen("A000001,A000002", ledger) == ("transforms", {1, 2})
    assert transforms.chosen("A000003", ledger) == ("partitions", {3})
    try:
        transforms.chosen("A000001,A000003", ledger)
    except SystemExit as stopped:
        assert "several families" in str(stopped)
    else:
        raise AssertionError("a list of several families has to stop it")


def test_kept_answers():
    """The answers that are kept only count as long as the tables are the same"""
    before, group = power_series.FITTED, transforms.GROUP
    with tempfile.TemporaryDirectory() as name:
        power_series.FITTED, transforms.GROUP = Path(name) / "fitted", 1
        output = Path(name) / "tables"
        output.mkdir()
        questions = [(1, 1, [1], ["A000002(n)"]), (2, 1, [1], ["A000001(n)"])]
        original = subprocess.run
        runs = []

        def fake_run(command, input, **_):
            runs.append(command)
            return SimpleNamespace(stdout=input.split("\t")[0] + "\tnone\n")
        subprocess.run = fake_run
        try:
            for text, expected in (("one", 2), ("one", 2), ("another", 4), ("one", 4)):
                (output / "000.csv").write_text(text)
                assert transforms.fit(sys.executable, output, questions) == {1: ["none"], 2: ["none"]}
                assert len(runs) == expected, (text, len(runs))
        finally:
            subprocess.run = original
            power_series.FITTED, transforms.GROUP = before, group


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
    test_chosen()
    test_kept_answers()
    test_reading()
    test_end_of_bfile()
    test_programs()
    test_reuse(str(Path(sys.argv[1]).resolve()))
    test_rows(*(str(Path(path).resolve()) for path in sys.argv[1:3]))
    print("ok")
