"""Checks the family rules on a few entries, how batches are filled, and that docs/families matches the ledger."""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))
import families
from families import Row

failures = 0


def check(what, got, expected):
    global failures
    if got != expected:
        failures += 1
        print(f"{what}: got {got}, expected {expected}")


def entry(name, keywords="nonn", terms="1,2,3", links=""):
    return families.read_entry(f"%S A000001 {terms}\n%N A000001 {name}\n%H A000001 {links}\n%K A000001 {keywords}\n")


def test_rules():
    fibonacci = '<a href="/index/Rec#order_02">Index</a>, signature (1,1).'
    for expected, given in {
        "linear-recurrences": entry("Fibonacci numbers", terms="0,1,1,2,3,5,8,13", links=fibonacci),
        "x-dead": entry("Erroneous version of A000045.", "dead"),
        "x-complete": entry("Divisors of 12.", "nonn,fini,full"),
        "x-hard": entry("Number of groups of order n.", "nonn,hard"),
        "x-physical": entry("Decimal expansion of electron mass (mass units).", "nonn,cons"),
        "prime-search": entry("Primes of the form k^2+1."),
        "number-search": entry("Numbers k such that 2^k - 1 is prime."),
        "multiplicative": entry("Number of divisors of n.", "nonn,mult"),
        "constant-digits": entry("Decimal expansion of Pi.", "nonn,cons"),
        "recurrences": entry("a(0) = 1; a(n) = Sum_{k=1..n} binomial(n,k) * a(n-k)."),
        "series": entry("Expansion of Product_{k>=1} (1 + x^k)."),
        "transforms": entry("Partial sums of A000040.", "nonn,base"),
        "iterations": entry("Number of steps to reach 1 in the 3x+1 problem."),
        "counting": entry("Number of trees with n nodes."),
        "grid-counting": entry("T(n,k) = Number of n X k 0..1 arrays with no two adjacent ones.", "nonn,tabl"),
        "triangles": entry("Pascal's triangle read by rows.", "nonn,tabl"),
        "unsorted": entry("The Wild Numbers."),
    }.items():
        check(given["name"], families.classify(given), expected)
    # a recurrence that doesn't fit the terms, or has fewer than 5 terms to check it on, isn't used
    check("wrong recurrence", families.classify(entry("X", terms="0,1,1,2,3,5,8,14", links=fibonacci)), "unsorted")
    check("too few terms", families.classify(entry("X", terms="0,1,1,2,3,5", links=fibonacci)), "unsorted")
    check("topics", families.topics_of(entry("Number of binary partitions into primes")),
          ["primes", "binary", "partitions"])


def test_batches():
    ledger = {id: Row("partitions") for id in range(1, 251)}
    ledger[300] = Row("x-dead")
    families.fill_batches(ledger)
    check("A-number order", [ledger[id].batch for id in (1, 100, 101, 200, 201, 250)], [1, 1, 2, 2, 3, 3])
    check("left out", ledger[300].batch, 0)
    before = {id: row.batch for id, row in ledger.items()}
    ledger[7000] = Row("partitions")
    families.fill_batches(ledger)
    check("room in the last batch", ledger[7000].batch, 3)
    ledger[7000].status = "native"
    ledger[7001] = Row("partitions")
    families.fill_batches(ledger)
    check("the last batch was started", ledger[7001].batch, 4)
    check("old batches", {id: ledger[id].batch for id in before}, before)


def test_ledger_file():
    original = families.LEDGER
    with tempfile.TemporaryDirectory() as folder:
        families.LEDGER = Path(folder) / "ledger.csv"
        families.write_ledger({45: Row("linear-recurrences", 1, "native", ["core", "fibonacci"], "999997", "3.250"),
                               1: Row("x-hard")})
        text = families.LEDGER.read_text(encoding="utf-8")
        check("ledger file", text, "sequence,family,batch,status,topics,n,ms\nA000001,x-hard,,todo,,,\n"
              "A000045,linear-recurrences,LR-1,native,core fibonacci,999997,3.250\n")
        families.write_ledger(families.read_ledger())
        check("read and written again", families.LEDGER.read_text(encoding="utf-8"), text)
        families.move(["A000001", "A000045"], "x-physical")
        check("moved", families.LEDGER.read_text(encoding="utf-8"), "sequence,family,batch,status,topics,n,ms\n"
              "A000001,x-physical,,todo,,,\nA000045,x-physical,,native,core fibonacci,999997,3.250\n")
    families.LEDGER = original
    timed = {id for id, row in families.read_ledger().items() if row.ms}
    check("times", timed, {id for id, row in families.read_ledger().items() if row.status == "native"})


def test_ids():
    check("a code for each family", len(set(families.CODES.values())), len(families.FAMILIES))
    check("codes", {code for code in families.CODES.values() if not (len(code) == 2 and code.isupper())}, set())
    check("LR-12", families.parse_batch("LR-12"), ("linear-recurrences", 12))
    check("back", families.batch_id(*families.parse_batch("pt-3")), "PT-3")
    for bad in ("LR", "LR-0", "LR12", "XX-1", "12"):
        try:
            check(bad, families.parse_batch(bad), "an error")
        except SystemExit:
            pass


def test_waiting():
    original = families.TO_FINISH
    with tempfile.TemporaryDirectory() as folder:
        families.TO_FINISH = Path(folder)
        check("nothing waits", families.waiting("formulas"), [])
        for branch, text in {"a": '{"new": {"FM": 9125, "MU": 2}}', "b": '{"new": {"CD": 1}}', "old": "{}"}.items():
            (Path(folder) / f"{branch}.json").write_text(text, encoding="utf-8")
        (Path(folder) / "a.txt").write_text("formulas.py x\n", encoding="utf-8")
        check("waiting", families.waiting("formulas"), [("a", 9125)])
        check("another family", families.waiting("series"), [])
    families.TO_FINISH = original


def test_pages():
    ledger = {id: Row("partitions", 1 + (id > 2), "native" if id < 4 else "todo") for id in range(1, 5)}
    page = next(text for file, text in families.render(ledger).items() if file.endswith("-partitions.md"))
    check("a finished batch", "| [x] PT-1 | A000001 to A000002 | 2/2 | all |\n" in page, True)
    check("an unfinished batch", "| [ ] PT-2 | A000003 to A000004 | 1/2 | A000003 |\n" in page, True)

    ledger = families.read_ledger()
    names = {rule[0] for rule in families.RULES} | {"unsorted"}
    check("families of the rules", names, set(families.FAMILIES) | set(families.LEFT_OUT))
    check("families in the ledger", {row.family for row in ledger.values()} - names, set())
    for file, text in families.render(ledger).items():
        path = families.PAGES / file
        check(f"{file} is up to date", path.exists() and path.read_text(encoding="utf-8") == text, True)


test_rules()
test_ledger_file()
test_batches()
test_ids()
test_waiting()
test_pages()
print(f"{failures} failures")
sys.exit(1 if failures else 0)
