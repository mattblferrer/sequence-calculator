"""Sorts the OEIS sequences into families by how a term is computed, and keeps the checklist of what is native.

usage: python scripts/families.py assign path/to/oeisdata      give new sequences a family and a batch
       python scripts/families.py check path/to/check_native [LR-1 or A000009,A000031]
                                                               run it, for all, a batch or a list, and record what passed
       python scripts/families.py move A000123 PT              correct the family of a sequence or a list, or leave
                                                               them out, such as with x-physical
       python scripts/families.py list PT-1                    print A-numbers and names (needs reference/names.txt), and
                                                               warn if some wait for the full check
       python scripts/families.py pages                        write docs/families again from the ledger

The ledger, docs/ledger/ledger.csv, has a row for every sequence: A-number, family, batch, status, topics, n and ms.
The last two say how fast a native sequence is: a(n) took ms milliseconds, where n is the largest of 7, 97, 997, ... that
takes at most 100 ms, or the largest n it has if that is less than 7. "check" measures them for sequences without a
time, and again if you name a batch or a list. The ledger is the only record; the pages in docs/families are made from it.

Every family has a code of two letters, and LR-12 is batch 12 of the family LR. Codes and batches never change. Batches
have 100 sequences and are filled in A-number order. A sequence that has a batch keeps it. New ones go at the end, into the last batch if it has room and nothing in it is
native yet, and then into new batches.
"""

import csv
import json
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).parent.parent
LEDGER = ROOT / "docs" / "ledger" / "ledger.csv"
COLUMNS = ["sequence", "family", "batch", "status", "topics", "n", "ms"]  # topics are separated by spaces
PAGES = ROOT / "docs" / "families"
REFERENCE = ROOT / "reference"
TO_FINISH = ROOT / "docs" / "to_finish"
BATCH_SIZE = 100


# ---- the families ----

# name: (code, title, what belongs here, how a term is computed, what a table row holds)
FAMILIES = {
    "linear-recurrences": (
        "LR", "Linear recurrences", "The OEIS gives a recurrence with constant coefficients that fits the published terms, "
        "with at least 5 to spare. Polynomials and periodic sequences are recurrences too.",
        "Jump to the n-th term in about log n steps, without the terms before it.",
        "coefficients, first terms, the n it holds from"),
    "recurrences": (
        "RC", "Other recurrences", "a(n) is given by earlier terms, but not as a fixed linear combination: sums over all "
        "earlier terms, coefficients that depend on n, products.",
        "Compute all terms up to n and keep them. Where the coefficients are polynomials in n, split the product.",
        "the rule, first terms"),
    "formulas": (
        "FM", "Formulas", "a(n) is a formula in n: powers, binomials, factorials, floors, sums and products.",
        "Evaluate the formula with big integers. Compute sums term by term from the last one.", "the formula"),
    "series": (
        "SR", "Power series", "Coefficients of a generating function: rational, algebraic, exponential, eta quotients, "
        "Euler transforms, theta series, reversions.",
        "Compute the series up to x^n with fast multiplication.", "the function, ordinary or exponential"),
    "multiplicative": (
        "MU", "Multiplicative functions", "a(mn) = a(m) a(n) for coprime m and n.",
        "Factor n and multiply the values at its prime powers.", "the value at p^e"),
    "factor-functions": (
        "FF", "Divisors and factors", "Other functions of the divisors or prime factors of n, and of gcds and residues.",
        "Factor n, then combine its primes, exponents or divisors.", "what to combine, and how"),
    "digit-functions": (
        "DF", "Digit functions", "Functions of the digits of n in some base.",
        "Convert n to the base and go through its digits.", "the base, and the rule for the digits"),
    "prime-search": (
        "PS", "Primes with a property", "The n-th prime that passes a test.",
        "Sieve in blocks and test each prime. Count without listing where possible.", "the test"),
    "number-search": (
        "NS", "Numbers with a property", "The n-th number that passes a test.",
        "Test the numbers in order, or build only those that can pass.", "the test, or how to build them"),
    "value-search": (
        "VS", "Least and largest", "a(n) is the least, largest or nearest number that fits a condition on n.",
        "Search from the end where the answer is.", "the condition, and where to start"),
    "greedy": (
        "GR", "Greedy and self-describing", "Each term depends on which numbers were used before, or the sequence describes "
        "itself.", "Simulate from the start, with a fast record of the numbers used.", "the rule, first terms"),
    "iterations": (
        "IT", "Iterations", "Repeat a step on n, such as 3x + 1: trajectories, steps until it stops, where it ends.",
        "Do the steps in 64 bits while the values fit, and remember results that come back.",
        "the step, when to stop, what to read"),
    "transforms": (
        "TF", "Transforms of other sequences", "Partial sums, differences, records, positions, and other operations on a "
        "sequence that has its own number.", "Compute the other sequence, then apply the operation.",
        "the operation, the A-numbers"),
    "triangles": (
        "TR", "Triangles and arrays", "Tables T(n,k) read by rows or antidiagonals.",
        "Find the row and column of the n-th entry, then compute that entry alone.", "T(n,k), how it is read"),
    "partitions": (
        "PT", "Partitions and compositions", "Ways to write n as a sum.",
        "Count with a table over the allowed parts, or use the product formula.", "the allowed parts, order, limits"),
    "permutations-words": (
        "PW", "Permutations and words", "Counts of permutations, words, strings and subsets with a property.",
        "A formula if there is one, otherwise a table over the states of a word.", "the property"),
    "grid-counting": (
        "GT", "Grids and tilings", "Counts of arrays, matrices, colorings and tilings of an n by k grid.",
        "Go through the grid row by row and count the states (transfer matrix).", "the size, and the local rule"),
    "lattice-walks": (
        "WL", "Walks and lattices", "Walks and paths on a lattice, and coordination sequences.",
        "Count the walks by position, step by step.", "the steps, the region, start and end"),
    "counting": (
        "CT", "Graphs, trees and other counts", "Counts of graphs, trees, necklaces, polyominoes, groups and other "
        "structures.", "Count up to symmetry (Polya, Burnside). Listing them all is the last resort.",
        "the structure, and its symmetries"),
    "cellular-automata": (
        "CA", "Cellular automata", "Cells, rows and totals of cellular automata.", "Simulate the automaton.",
        "the rule, the neighborhood, the start, what to read"),
    "constant-digits": (
        "CD", "Digits of constants", "Decimal and other expansions of a real number.",
        "Compute the number with an error bound, and more precisely until the digit is certain.",
        "an expression for the constant, the base"),
    "continued-fractions": (
        "CF", "Continued fractions", "Continued fractions of constants, and their convergents.",
        "Exact arithmetic for square roots. Otherwise use bounds on both sides, and keep the terms that agree.",
        "an expression for the constant, what to read"),
    "unsorted": (
        "UN", "Unsorted", "No rule recognized these from their name.",
        "Move each one to its family before working on it.", "none"),
}

CODES = {name: family[0] for name, family in FAMILIES.items()}


def parse_family(code):
    for name, known in CODES.items():
        if code.upper() == known:
            return name
    sys.exit(f"there is no family {code}. The families are: {', '.join(CODES.values())}")


def parse_batch(id):
    """("linear-recurrences", 12) for LR-12"""
    match = re.fullmatch(r"([A-Za-z]{2})-([1-9]\d*)", id)
    if not match:
        sys.exit(f"{id} is not the ID of a batch, such as LR-12")
    return parse_family(match[1]), int(match[2])


def batch_id(family, batch):
    return f"{CODES[family]}-{batch}" if batch else ""


# Not on the checklist: name: (title, why)
LEFT_OUT = {
    "x-dead": ("Dead entries", "The OEIS marks them as mistakes or duplicates."),
    "x-complete": ("Complete", "Finite, and the OEIS already lists every term."),
    "x-hard": ("Hard", "The OEIS marks them `hard` or `more`: even the listed terms were difficult to compute. Or no "
               "practical way to compute them is known: NOTES.md lists those."),
    "x-physical": ("Physical constants", "They come from experiments, such as the electron mass, or from the definitions of "
                   "units, such as the magnetic flux quantum, and not from mathematics."),
}


# ---- the rules ----

def name(pattern):
    compiled = re.compile(pattern, re.IGNORECASE)
    return lambda entry: compiled.search(entry["name"])


def keyword(*words):
    return lambda entry: any(word in entry["keywords"] for word in words)


def index(pattern):  # a link to a page of the OEIS index, as "Rec#order_02"
    compiled = re.compile(pattern)
    return lambda entry: any(compiled.match(link) for link in entry["index"])


def either(*rules):
    return lambda entry: any(rule(entry) for rule in rules)


def fits_signature(entry):
    """Does the linear recurrence in the entry give the published terms, at least the last 5?"""
    coefficients, terms = entry["signature"], entry["terms"]
    order = len(coefficients)
    if not order:
        return False
    matched = 0
    for i in range(len(terms) - 1, order - 1, -1):
        if terms[i] != sum(c * terms[i - 1 - k] for k, c in enumerate(coefficients)):
            break
        matched += 1
    return matched >= 5


# The first rule that applies decides, so the order matters. A method that needs no code of its own comes before the
# subject: a linear recurrence stays one, even if it counts tilings.
RULES = [
    ("x-dead", keyword("dead")),
    ("x-complete", keyword("full")),
    ("linear-recurrences", fits_signature),
    ("x-hard", keyword("hard", "more")),
    ("x-physical", name(
        r"^decimal expansion of (the )?(bohr radius|(reciprocal of )?fine-structure constant"
        r"|(electron|muon|proton|neutron|deuteron|triton|alpha particle)( magnetic moment|-to-\w+ mass ratio| mass\b(?! func)))")),
    ("cellular-automata", either(index("Ce#cell"), name(r'cellular automat|"Rule \d+'))),
    ("constant-digits", either(keyword("cons"), name(
        r"^(decimal|binary|base[- ]\d+|hexadecimal|octal|ternary|engel|pierce|egyptian fraction) expansion"))),
    ("continued-fractions", either(keyword("cofr"), name(
        r"^(?!numbers|primes|integers).*(continued fraction|convergents? to)"))),
    ("grid-counting", name(
        r"(number of|^T\(n,k\)).*\b\(?[\dnkm][\w+*-]*\)? ?X ?\(?[\dnkm].*(array|matri|grid|board|tiling|rectangle)"
        r"|^number of (ways|tilings).*(tile|tiling|grid|board)|^number of .*\barrays?\b")),
    ("triangles", keyword("tabl", "tabf")),
    ("lattice-walks", either(keyword("walk"), index("Coo#"), name(
        r"coordination sequence|\bwalks?\b|\bpaths?\b|dyck|motzkin|growth series"))),
    ("prime-search", either(index(r"Pri#(Pri_rep|PrimesWith|riesel)"), name(
        r"^(the )?(primes?|twin primes?|lesser of|greater of|semiprimes?|emirps?|prime[- ]\w+)\b"
        r"|^([a-z-]+ ){1,3}(semi)?primes\b(?! factor| divid| divis| signature)|^smallest of (three|four|five|six)"))),
    ("number-search", name(
        r"^(the )?(numbers|integers|(positive|nonnegative) (integers|numbers)|natural numbers|even|odd|composites?"
        r"|squares?|cubes|triangular numbers?|palindrom\w+|squarefree|nonprimes?|nonmultiples|values of|[a-z][\w-]+ numbers)\b"
        r"(?!.* of (ways|partitions))(?!:? a\(n\) ?=)"
        r".*(such that|that|which|whose|with|having|where|of the form|not|congruent|are|in|k,|when|representable|expressible)\b")),
    ("multiplicative", either(keyword("mult"), name(r"^(completely )?(additive|multiplicative)|completely mult"))),
    ("partitions", either(index("Par#part|Com#comp"), name(
        r"\bpartitions?\b|\bcompositions? of\b|ways (to|of) (writ|express|represent|partition)|ways .*(sum|change)"))),
    ("recurrences", name(
        r"\ba\(n ?\+ ?1\) ?=|\ba\(n\) ?=.*\ba\((n ?[-/]|k|d\b|i\b|j\b|\w+ ?- ?\w|floor|ceil|2\*)|^a\(2n|^a\(2\*n")),
    ("iterations", either(index("3#3x1|Al#ALIQUOT"), name(
        r"\b3x ?\+ ?1|collatz|trajector|number of (steps|iterations|applications)|iterat(e|ing|ion)|aliquot"))),
    ("transforms", name(
        r"^(partial (sums|products)|(first|second|third) differences|differences|complement|records?|positions?"
        r"|bisection|inverse m(oe|ö)bius transform|(inverse )?binomial transform|run lengths)\b.*\bA\d{6}\b")),
    ("value-search", name(
        r"^(a\(n\) (is|=) )?(the )?(least|smallest|largest|greatest|minimal|minimum|maximal|maximum)\b"
        r"(?!.*not (already|yet|previously)|.*> ?a\()")),
    ("series", either(index("Res#revert|Mat#McKay|Mo#Molien"), name(
        r"^(expansions?|mckay|series|coefficients?|fourier|logarithmic)\b|\bg\.f|generating function|power series"
        r"|theta series|molien|euler transform|expansion of|coefficient of|\[x\^n\]|satisfies A\(x\)|reversion"
        r"|[=+-] ?[\d/!*]*x\^\d.*\.\.\."))),
    ("counting", either(index("Ro#rooted|Tra#trees|Pol#poly|Gre#groups"), name(
        r"\b(graphs?|trees?|forests?|polyomino\w*|polyhex\w*|polyiamonds?|necklaces?|bracelets?|knots?|groups?|posets?"
        r"|digraphs?|matroids?|hypergraphs?|semigroups?|groupoids?|topologies|functions from|(un)?labell?ed"
        r"|colorings?|codes?)\b"))),
    ("permutations-words", name(
        r"\b(permutations? (of (?!(the )?(natural|positive|nonnegative|integers|numbers))|avoiding|on|in)|words?|strings?|involutions|derangements|subsets?"
        r"|sequences of length|binary sequences)\b")),
    ("digit-functions", either(keyword("base"), index(r"Bi#binary|Ar#|Pri#primorialbase|Fa#facbase"))),
    ("factor-functions", either(index(r"Si#SIGMAN|Di#div|Pri#prime_(indices|sig)|Eu#epf"), name(
        r"divisors?\b|\bsigma|totient|\b(phi|mu)\(|m(oe|ö)bius|prime factor|dirichlet|prime signature|\b(gcd|lcm)\b"
        r"|residues? mod|coprime|relatively prime|heinz|squarefree|omega"))),
    ("greedy", name(
        r"lexicographically (earliest|first)|not (already|yet|previously) |hasn't|has not|distinct (positive|terms)"
        r"|hofstadter|self-(referen|descri|generat)|describe|complementary|sieve|golomb|kolakoski|fixed point of"
        r"|morphism|\bekg\b|a\(n\) is the (smallest|least|next) .*(>|greater than|not) ?a\(")),
    ("formulas", name(r"round(ed)? to|nearest integer to|beatty|^nearest")),
    ("transforms", either(name(r"\bA\d{6}\b"), name(
        r"^(partial (sums|products)|(first|second|third|\d+(st|nd|rd|th)) differences|differences|binomial transform"
        r"|inverse|complement|records?|positions?|(self-)?convolution|bisection|m(oe|ö)bius transform|row sums"
        r"|(main |anti)?diagonal|row|column|characteristic|ind(ex|ices)|terms|union|intersection|interleav\w*"
        r"|run lengths|rank|number of (terms|times)|central|boustrophedon|hankel|stirling transform|numerators? of"
        r"|denominators? of|gaps?|where|middle|sorted|rearrange\w*|shifts?|alternating)\b"))),
    ("formulas", name(
        r"\ba\(n\) ?=|= ?(sum|product|floor|binomial)|^(sum|product|floor|ceiling|integer part|numerator|denominator"
        r"|quotient|remainder|concatenat\w*)\b|^[\d*(]*n\b|^\S+ mod |\bn[\^!]|binomial|floor\(|factorial|polynomial"
        r"|stirling|bernoulli|determinant|permanent|resultant|jacobi")),
    ("counting", name(r"number of|^(total|count)\b")),
    ("value-search", name(
        r"\b(least|smallest|largest|greatest|minimal|minimum|maximal|maximum|first|next|highest|lowest|closest|longest"
        r"|shortest)\b")),
]

# Topics are only labels to search by. A sequence can have several, or none.
TOPICS = {
    "core": keyword("core"),
    "primes": name(r"prime"),
    "divisors": either(keyword("mult"), name(r"divi[sd]|sigma|totient|phi\(|factori[sz]ation|prime factor")),
    "digits": keyword("base"),
    "binary": name(r"binary|base[- ]2\b"),
    "partitions": name(r"partition|composition"),
    "graphs": name(r"\b(di)?graph|\btrees?\b|\bforest"),
    "permutations": name(r"permutation|derangement|involution"),
    "grids": name(r"\d ?X ?\(?[nk\d]|\bn ?X ?\(?[nk\d]|tiling|polyomino"),
    "squares": name(r"\bsquares?\b"),
    "fibonacci": name(r"fibonacci|lucas"),
}


def classify(entry):
    return next((family for family, rule in RULES if rule(entry)), "unsorted")


def topics_of(entry):
    return [topic for topic, rule in TOPICS.items() if rule(entry)]


def read_entry(text):
    """What the rules need from an entry in the OEIS internal format."""
    fields = defaultdict(str)
    for line in text.splitlines():
        if line[:2] in ("%N", "%K", "%S", "%T", "%U"):
            fields[line[1]] += line[11:].strip()
    signature = re.search(r"signature\s*\(([-\d, ]+)\)", text)
    return {
        "name": fields["N"],
        "keywords": fields["K"].split(","),
        "index": {"#".join(link) for link in re.findall(r"/index/(\w+)#?([\w-]*)", text)},
        "signature": [int(c) for c in re.findall(r"-?\d+", signature[1])] if signature else [],
        "terms": [int(term) for term in re.findall(r"-?\d+", fields["S"] + fields["T"] + fields["U"])],
    }


# ---- the ledger ----

class Row:
    def __init__(self, family, batch=0, status="todo", topics=(), n="", ms=""):
        self.family, self.batch, self.status, self.topics = family, batch, status, list(topics)
        self.n, self.ms = n, ms  # text, because nothing here calculates with them


def read_ledger():
    ledger = {}
    if LEDGER.exists():
        with open(LEDGER, encoding="utf-8", newline="") as file:
            rows = csv.reader(file)
            if next(rows, None) != COLUMNS:
                sys.exit(f"{LEDGER} doesn't start with the columns {','.join(COLUMNS)}")
            for id, family, batch, status, topics, n, ms in rows:
                ledger[int(id[1:])] = Row(family, int(batch.partition("-")[2] or 0), status, topics.split(), n, ms)
    return ledger


def replace_file(new, old):
    """On Windows this is refused while another program reads the old file, so it tries again for 10 seconds."""
    for _ in range(50):
        try:
            new.replace(old)
            return
        except PermissionError:
            time.sleep(0.2)
    new.replace(old)


def write_ledger(ledger):
    LEDGER.parent.mkdir(parents=True, exist_ok=True)
    new = LEDGER.with_suffix(".new")  # replaces the old one when it is complete, so nobody reads half a ledger
    with open(new, "w", encoding="utf-8", newline="\n") as file:
        rows = csv.writer(file, lineterminator="\n")
        rows.writerow(COLUMNS)
        for id, row in sorted(ledger.items()):
            rows.writerow([f"A{id:06}", row.family, batch_id(row.family, row.batch), row.status, " ".join(row.topics),
                           row.n, row.ms])
    replace_file(new, LEDGER)


def fill_batches(ledger):
    """Gives a batch to every sequence without one. A batch that is full or was started is never changed."""
    last, size, started = Counter(), Counter(), set()
    waiting = defaultdict(list)
    for id, row in sorted(ledger.items()):
        if row.family in LEFT_OUT:
            row.batch = 0
        elif row.batch:
            last[row.family] = max(last[row.family], row.batch)
            size[row.family, row.batch] += 1
            if row.status == "native":
                started.add((row.family, row.batch))
        else:
            waiting[row.family].append(id)
    for family, ids in waiting.items():
        batch = last[family]
        for id in ids:
            if batch == 0 or size[family, batch] >= BATCH_SIZE or (family, batch) in started:
                batch += 1
            ledger[id].batch = batch
            size[family, batch] += 1


def assign(folder):
    from import_oeis import entries_at_head

    ledger, added = read_ledger(), 0
    for id, text in entries_at_head(Path(folder)):
        if id not in ledger:
            entry = read_entry(text)
            ledger[id] = Row(classify(entry), topics=topics_of(entry))
            added += 1
    fill_batches(ledger)
    write_ledger(ledger)
    print(f"{added} new sequences, {len(ledger)} in total")


def move(ids, family):
    if family not in LEFT_OUT:
        family = parse_family(family)
    ledger = read_ledger()
    for id in ids:
        row = ledger[int(id[1:])]
        row.family, row.batch = family, 0
    fill_batches(ledger)
    write_ledger(ledger)


def measure(tool, ledger, ids):
    for start in range(0, len(ids), 1000):  # Windows limits the length of a command
        only = ",".join(f"A{id:06}" for id in ids[start:start + 1000])
        output = subprocess.run([tool, "--time", only], cwd=ROOT, check=True, capture_output=True, text=True).stdout
        for line in output.splitlines():
            id, n, ms = line.split(" ")
            ledger[int(id[1:])].n, ledger[int(id[1:])].ms = ("", "") if n == "-" else (n, ms)


def check(tool, which=None):
    """Marks the sequences that pass every check of check_native. If anything fails, the ledger isn't changed."""
    tool, ledger = str(Path(tool).resolve()), read_ledger()
    if which is None:
        ids = list(ledger)
    elif re.fullmatch(r"A\d{6}(,A\d{6})*", which):
        ids = [int(id[1:]) for id in which.split(",")]
    else:
        ids = [id for id, row in ledger.items() if (row.family, row.batch) == parse_batch(which)]
    if not ids or not set(ids) <= set(ledger):
        sys.exit(f"the ledger doesn't have {which}")
    only = ["--only", ",".join(f"A{id:06}" for id in ids)] if which else []
    result = subprocess.run([tool, *only], cwd=ROOT, capture_output=True, text=True)
    if result.returncode:
        sys.exit(f"check_native failed, so nothing was recorded:\n{result.stdout}{result.stderr}")
    passed = {int(id) for id in re.findall(r"^A(\d{6}): .* 0 wrong$", result.stdout, flags=re.M)}
    for id in ids:
        ledger[id].status = "native" if id in passed else "todo"
        if id not in passed:
            ledger[id].n = ledger[id].ms = ""
    measure(tool, ledger, [id for id in ids if id in passed and (which or not ledger[id].ms)])
    write_ledger(ledger)
    print(f"{len(passed)} of {len(ids)} are native")
    print(result.stdout.splitlines()[-1])


# ---- the pages ----

MADE_BY = "<!-- Made by scripts/families.py from docs/ledger/ledger.csv. Don't edit it by hand. -->\n\n"


def batch_row(name, batch):
    """The line of a batch, [(id, is it native)]. It only lists sequences if some are native, but not all."""
    native = [f"A{id:06}" for id, is_native in batch if is_native]
    finished = len(native) == len(batch)
    return (f"| [{'x' if finished else ' '}] {name} | A{batch[0][0]:06} to A{batch[-1][0]:06} | {len(native)}/{len(batch)} "
            f"| {'all' if finished else ' '.join(native)} |\n")


def render(ledger):
    """{file name: text} for all pages."""
    batches = {family: defaultdict(list) for family in FAMILIES}
    left_out = Counter()
    for id, row in sorted(ledger.items()):
        if row.family in LEFT_OUT:
            left_out[row.family] += 1
        else:
            batches[row.family][row.batch].append((id, row.status == "native"))

    pages, table, definitions = {}, [], []
    total = total_native = 0
    for number, (family, (code, title, belongs, method, parameters)) in enumerate(FAMILIES.items(), 1):
        numbers = sorted(batches[family])
        count = sum(len(batch) for batch in batches[family].values())
        native = sum(done for batch in batches[family].values() for _, done in batch)
        total, total_native = total + count, total_native + native
        file = f"{number:02}-{family}.md"
        table.append(f"| [{code}]({file}) | {title} | {native:,} | {count:,} | {len(numbers):,} |\n")
        definitions.append(f"### {code}: {title}\n\n{belongs}\n\n- **Method:** {method}\n- **A table row holds:** "
                           f"{parameters}\n- **Name in the ledger:** `{family}`\n\n")
        pages[file] = (f"{MADE_BY}# {code}: {title}\n\n{belongs}\n\n{native:,} of {count:,} are native. "
                       "[All families](README.md)\n\n"
                       "| Batch | Sequences | Done | Native so far |\n|---|---|---|---|\n" +
                       "".join(batch_row(f"{code}-{i}", batches[family][i]) for i in numbers))

    pages["README.md"] = (
        f"{MADE_BY}# Families\n\nEvery OEIS sequence is in one family, by **how a term is computed**. One family is one "
        "code file in `src/native/`, one table of parameters and one set of tests.\n\n"
        f"**{total_native:,} of {total:,} sequences are native.** Each family is split into batches of "
        f"{BATCH_SIZE}, in A-number order: LR-12 is batch 12 of the family LR. A batch is the unit of work. It is marked [x] when "
        "all of its sequences have passed the checks of `check_native`. To see the sequences of a batch, with their "
        "names, run `python scripts/families.py list LR-12`. They are also in `docs/ledger/ledger.csv`.\n\n"
        "| ID | Family | Native | Sequences | Batches |\n|---|---|---|---|---|\n" + "".join(table) +
        "\nNot on the checklist:\n\n| Group | Sequences | Why |\n|---|---|---|\n" +
        "".join(f"| {title} | {left_out[group]:,} | {why} |\n" for group, (title, why) in LEFT_OUT.items()) +
        "\n## How a sequence gets its family\n\nThe rules are in `scripts/families.py`. They look at the keywords, index "
        "links, recurrence and name of the OEIS entry, and the first rule that applies decides. Many sequences would fit "
        "several families, so the order matters: a method that works from a table alone comes first.\n\nThe rules mostly "
        "read names, so some sequences are in the wrong family. Correct one when you come across it:\n\n```powershell\n"
        "python scripts/families.py move A000123 PT\npython scripts/families.py pages\n```\n\n"
        "Topics, such as primes or digits, are labels in the ledger, to search by.\n\n## Definitions\n\n" +
        "".join(definitions).rstrip() + "\n")
    return pages


def write_pages(ledger):
    PAGES.mkdir(parents=True, exist_ok=True)
    pages = render(ledger)
    for old in PAGES.glob("*.md"):
        if old.name not in pages:
            old.unlink()
    for file, text in pages.items():
        (PAGES / file).write_text(text, encoding="utf-8", newline="\n")
    print(f"{len(pages)} pages in {PAGES}")


def waiting(family):
    """[(branch, new native sequences)] of what was merged since the last full check, from the records of finish.py"""
    records = [(file.stem, json.loads(file.read_text(encoding="utf-8"))) for file in sorted(TO_FINISH.glob("*.json"))]
    counts = [(branch, record.get("new", {}).get(CODES[family], 0)) for branch, record in records]
    return [(branch, count) for branch, count in counts if count]


def print_list(family, batch):
    for branch, count in waiting(family):  # not in the output itself, so that it stays a list
        print(f"Not up to date: {count:,} more sequences of {CODES[family]} are native with the branch {branch}. The next "
              "full check marks them. See docs/notes/ for which ones.", file=sys.stderr, flush=True)
    names = {}
    for line in (REFERENCE / "names.txt").read_text(encoding="utf-8").splitlines():
        names[int(line[1:7])] = line[8:]
    for id, row in sorted(read_ledger().items()):
        if row.family == family and batch in (None, row.batch):
            print(f"A{id:06} {row.status:6} {','.join(row.topics) or '-'}  {names.get(id, '')}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    match sys.argv[1:]:
        case ["assign", folder]:
            assign(folder)
        case ["check", tool]:
            check(tool)
        case ["check", tool, which]:
            check(tool, which)
        case ["move", which, family]:
            move(which.split(","), family)
        case ["list", id]:
            return print_list(*(parse_batch(id) if "-" in id else (parse_family(id), None)))
        case ["pages"]:
            pass
        case _:
            sys.exit(__doc__)
    write_pages(read_ledger())


if __name__ == "__main__":
    main()
