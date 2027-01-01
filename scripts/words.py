"""Makes the lines of web/data/tables for words and strings with a condition, from the names of OEIS entries.

usage: python scripts/words.py path/to/oeisdata path/to/seqcalc path/to/check_native [output folder]

It reads the entries of the family PW from the current commit of a local clone, except those that are in the C++ code. Names
such as "Number of binary strings of length n with equal numbers of 000 and 001 substrings" say everything, so each function
below turns one kind of them into a rule. src/native/words.cpp, number_strings.cpp, word_collections.cpp and substitutions.cpp
explain the languages.

A line is only written if it gives every published term, in the entry and in the b-file (check_native decides that), so get the
b-files first, with the command in docs/notes/PW.md. Lines of other kinds stay as they are. If power_series.py or formulas.py have
a row for a sequence, that one stays too, unless this one gets further.

It leaves out TOO_SLOW and OTHER_DEFINITIONS below.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  164.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A164137,0,word,,500,,"letters=0..1;length=n;where=count(000)=count(001)"
The number is the largest n: see LARGEST, or the last published term where that is further.
"""

import re
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import families
from digits import compiled_native
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_better, write_table
from search_tables import check
from walks import last_published

NUMBERS = {word: value for value, word in enumerate(
    "zero one two three four five six seven eight nine ten eleven twelve".split())}
ALPHABETS = {word: value for value, word in enumerate(
    "binary ternary quaternary quinary senary septenary octonary nonary denary".split(), 2)}
ORDINALS = {word: value for value, word in enumerate(
    "first second third fourth fifth sixth seventh eighth ninth tenth".split(), 1)}
# The rules are right for these as far as they get, but their b-files go too far for them
TOO_SLOW = set("""
    A164147 A184060 A184295 A184296 A184298 A184309 A184852 A188278 A188279 A188280 A188281 A188282 A213291 A213293
    A213863 A213873 A213874 A213875 A225588 A240609 A240610 A240617 A241871 A241874 A241875 A241876 A241877 A241878
    A241879 A241880 A243228 A243474 A303430 A307795 A321838 A321839 A328501 A371682 A391270 A392274
""".split())
# Their names don't say everything that matters
OTHER_DEFINITIONS = {"A106702", "A131803"}
LIMITS = {"A080764": "0->1, 1->1 1 0;start=1;limit=1"}  # a word that has no row of its own, as the limit of a rule
TOTAL = r"with a total of (2?n|4n) letters"
IN_ORDER = {"word": "sorted", "prefix of a word": "prefix"}


def number(text):
    """7 for "7" or "seven", or None"""
    return int(text) if text.isdigit() else NUMBERS.get(text.lower())


def alphabet(text):
    """5 for "5-ary" or "quinary", and "n" for "n-ary\""""
    text = text.removesuffix("-ary")
    return ALPHABETS.get(text) or (int(text) if text.isdigit() else text if text == "n" else None)


def read(pattern, name):
    return re.fullmatch(pattern, name, re.IGNORECASE)


# ---- how often blocks are in a word ----

def equal_blocks(name):
    """As many 001 as 010 in binary words, or [1, 1] as [1, 2] over 1, 2, 3"""
    if match := read(r"Number of binary strings of length n (?:with equal numbers|which have the same number) of ([01]+) and ([01]+) "
                     r"(?:sub)?strings", name):
        return f"letters=0..1;length=n;where=count({match[1]})=count({match[2]})", 1000
    if match := read(r"Number of binary strings of length n (?:with|which have) more ([01]+) than ([01]+) substrings", name):
        return f"letters=0..1;length=n;where=count({match[1]})>count({match[2]})", 1000
    if match := read(r"a\(n\)(?: =| is the) number of n-lettered words in the alphabet \{([\d, ]+)\} with as many occurrences of the "
                     r"substring \(consecutive subword\) \[([\d, ]+)\] as of \[([\d, ]+)\]", name):
        letters, *blocks = (re.findall(r"\d", part) for part in match.groups())
        return f"letters={letters[0]}..{letters[-1]};length=n;where=count({''.join(blocks[0])})=count({''.join(blocks[1])})", 1000
    if match := read(r"a\[n\] = number of bit strings of length n which have exactly as many substrings ([01]+) as substrings ([01]+)", name):
        return f"letters=0..1;length=n;where=count({match[1]})=count({match[2]})", 1000
    times = {"twice": 2, "three times": 3, "four times": 4}
    if match := read(r"Number of binary words of length n with (?:exactly )?(\w+(?: times)?) as many occurrences of subword ([01]+) as "
                     r"occurrences of subword ([01]+)", name):
        if match[1] in times:
            return f"letters=0..1;length=n;where=count({match[2]})={times[match[1]]}*count({match[3]})", 1000
    if match := read(r"Number of binary words of length n such that for every prefix the number of occurrences of subword ([01]+) is larger than "
                     r"or equal to the number of occurrences of subword ([01]+)", name):
        return f"letters=0..1;length=n;each=count({match[1]})>=count({match[2]})", 1000
    if match := read(r"Number of binary words w of length n with equal numbers of ([01]+) and ([01]+) subwords such that for every prefix of w the "
                     r"number of occurrences of subword ([01]+) is larger than or equal to the number of occurrences of subword ([01]+)", name):
        a, b, more, less = match.groups()
        return f"letters=0..1;length=n;where=count({a})=count({b});each=count({more})>=count({less})", 1000
    return None


def avoided_blocks(name):
    """Words without some blocks, or with one"""
    if match := read(r"Number of (?:\(0,1\)-strings|binary (?:strings|words)) of length n (?:with no occurrences of|avoiding) the substrings? "
                     r"([01]+)(?: and ([01]+))?", name):
        return "letters=0..1;length=n;where=" + " & ".join(f"count({block})=0" for block in match.groups() if block), 1000
    if match := read(r"Number of binary strings (?:of length n )?containing the substring ([01]+)", name):
        return f"letters=0..1;length=n;where=count({match[1]})>0", 1000
    if match := read(r"Number of binary strings with n zeros and n ones avoiding the substrings ([01]+) and ([01]+)|"
                     r"Number of binary strings with n 1's and n 0's avoiding zigzags, that is avoiding the substrings ([01]+) and ([01]+)", name):
        a, b = (block for block in match.groups() if block)
        return f"letters=0..1;length=2n;where=count(0)=count(1) & count({a})=0 & count({b})=0", 400
    if match := read(r"Number of binary strings of length n having at least one run of length at least (\d+)", name):
        count = int(match[1])
        return f"letters=0..1;length=n;where=count({'0' * count})>0 | count({'1' * count})>0", 1000
    if match := read(r"Number of n-length words w over an? (\d)-ary alphabet \{a_1,.*\} such that w contains never more than j consecutive letters "
                     r"a_j \(for 1<=j<=\d\)", name):
        return f"letters=1..{match[1]};length=n;where=" + " & ".join(f"count({str(j) * (j + 1)})=0" for j in range(1, int(match[1]) + 1)), 1000
    return None


def counted_letters(name):
    """Conditions on how often the letters are in each beginning"""
    if match := read(r"Number of length n words over the alphabet \[(\d)\] such that any prefix satisfies (.*), where c\(i\) is the number of "
                     r"occurrences of the letter i", name):
        conditions = re.split(r",? and |, ", match[2])
        if all(re.fullmatch(r"c\(\d\) >= c\(\d\)", condition) for condition in conditions):
            each = " & ".join(re.sub(r"c\((\d)\)", r"count(\1)", condition).replace(" ", "") for condition in conditions)
            return f"letters=1..{match[1]};length=n;each={each}", 100
    return None


# ---- sums ----

def sums_of_strings(name):
    """Such as the sum of i^2*x(i) equal to n^2*2"""
    if match := read(r"Number of strings of numbers x\(i=1\.\.(n|\d+)\) in 0\.\.(n|\d+) with sum(?:_\{i=1\.\.(?:n|\d+)\})? i(\^\d)?\*x\(i\)(\^\d)? "
                     r"(?:equal to|=) ([n\d^*]+)", name):
        length, high, place, power, total = match.groups()
        factor, exponent = 1, 0
        for part in total.split("*"):
            if part.isdigit():
                factor *= int(part)
            elif found := re.fullmatch(r"n(?:\^(\d))?", part):
                exponent += int(found[1] or 1)
            else:
                return None
        if (place, power, exponent) == (None, "^2", 1) and length != "n" and factor == int(length) ** 2:
            factor, exponent = int(length), 2  # A184442 to A184447 say n*9 for 3*n^2, which their terms and examples have
        return (f"numbers=0..{high};length={length};sum=i{place or ''}*x{power or ''};total={factor}" +
                (f"*n^{exponent}" if exponent > 1 else "*n" if exponent else "")), 30
    if match := read(r"Number of nondecreasing strings of numbers x\(i=1\.\.(n|\d)\) in -(n|\d)\.\.(n|\d) with sum x\(i\)\^3 equal to 0", name):
        return f"numbers=-{match[2]}..{match[3]};length={match[1]};sum=x^3;total=0;sorted=yes", 60
    if match := read(r"Number of nondecreasing integer sequences of length (\d+) with sum zero and sum of absolute values 2n", name):
        return f"numbers=any;length={match[1]};absolute=2n;sorted=yes", 1000
    if match := read(r"Number of integer sequences of length n\+1 with sum zero and sum of absolute values (\d+)", name):
        return f"numbers=any;length=n+1;absolute={match[1]}", 10000
    if match := read(r"Number of strings of n numbers x\(i\) in -(\d)\.\.(\d) with sums of x\(i\) and of x\(i\)\*x\(i\+1\) both zero", name):
        return f"numbers=-{match[1]}..{match[2]};length=n;neighbors=zero", 10
    if match := read(r"Number of strings of n\+2 numbers x\(i\) in -(\d)\.\.(\d) with the sum of x\(i\) equal to zero and the sums of "
                     r"x\(i\)\*x\(i\+1\) and x\(i\)\*x\(i\+2\) equal to each other", name):
        return f"numbers=-{match[1]}..{match[2]};length=n+2;neighbors=equal", 8
    return None


def traces(name):
    """Words or Lyndon words with a given trace and subtrace"""
    if match := read(r"Number of strings (?:of length n over|over) (Z_\d|GF\(4\)) (?:of length n )?with trace (\w) and subtrace (\w)(?:\. Same.*)?", name):
        ring, trace, subtrace = match.groups()
        kind = "all"
    elif match := read(r"S\(n; (\d),(\d)\)(?: = S\(n; \d,\d\))? where S\(n; t,s\) is the number of length n (\d)-ary strings whose digits sum to t mod "
                       r"\3 and whose sum of products of all pairs of digits sum to s mod \3", name):
        trace, subtrace, letters = match.groups()
        ring, kind = f"Z{letters}", "all"
    elif match := read(r"Number of (\d)-ary Lyndon words whose trace and subtrace are both 0 mod \1", name):
        ring, trace, subtrace, kind = f"Z{match[1]}", "0", "0", "lyndon"
    elif match := read(r"(?:Let x = RootOf\(z\^2 ?\+ ?z ?\+ ?1\) and y = 1 ?\+ ?x\. )?Number of (\S+) Lyndon words of length n (?:over (?:GF\(4\)|Z_\d) )?with "
                       r"trace (\w) and subtrace (\w)(?: over (Z_\d|GF\(\d\)))?(?:\. Same.*)?", name):
        trace, subtrace = match[2], match[3]
        ring, kind = match[4] or ("GF(4)" if "GF(4)" in name else f"Z_{alphabet(match[1])}"), "lyndon"
    elif match := read(r"Number of (\S+) Lyndon words(?: of length n)? with trace (\d) mod (\d)", name):
        return f"ring=Z{match[3]};length=n;trace={match[2]};count=lyndon", 1000
    else:
        return None
    ring = ring.replace("Z_", "Z").replace("GF(4)", "GF4")
    ring = re.sub(r"GF\(([2357])\)", r"Z\1", ring)
    names = {"x": "2", "y": "3"}
    return f"ring={ring};length=n;trace={names.get(trace, trace)};subtrace={names.get(subtrace, subtrace)};count={kind}", 1000


# ---- growth ----

PATTERNS = [(a, b, c) for a in range(3) for b in range(3) for c in range(3) if {a, b, c} == set(range(max(a, b, c) + 1))]
COMPARE = {">": lambda a, b: a > b, "<": lambda a, b: a < b, ">=": lambda a, b: a >= b, "<=": lambda a, b: a <= b}


def growing(name):
    """Restricted growth strings, inversion sequences and ascent sequences"""
    if match := read(r"Number of length-n restricted growth strings \(RGS\) with growth <= (\w+) and (?:(fixed) first element|first element in \[(\w+)\])", name):
        growth = "n" if match[1] == "n" else number(match[1])
        if growth and (match[2] or match[3] == str(growth)):
            return f"growth={growth};first={'1' if match[2] else 'growth'};length=n", 250
    if match := read(r"Number of length-n restricted growth strings \(RGS\) \[s\(0\),s\(1\),\.\.\.,s\(n-1\)\] where s\(0\)=0 and s\(k\)<=(\d)\+max\(prefix\) "
                     r"for k>=1", name):
        return f"growth={match[1]};first=1;length=n", 250
    if match := read(r"Number of inversion sequences of length n avoiding the consecutive patterns? ([\d, and]+)", name):
        return f"inversions={','.join(re.findall(r'[012]{3}', match[1]))};length=n", 200
    if match := read(r"Number of inversion sequences of length n where all consecutive subsequences i,j,k satisfy i ([<>]=?) j ([<>]=?) k or "
                     r"i ([<>]=?) j ([<>]=?) k", name):
        one, two, three, four = (COMPARE[sign] for sign in match.groups())
        avoided = [f"{a}{b}{c}" for a, b, c in PATTERNS if not (one(a, b) and two(b, c) or three(a, b) and four(b, c))]
        return f"inversions={','.join(avoided)};length=n", 200
    return bounded(name)


def bounded(name):
    match = read(r"Number of (\d+-)?(descent|ascent|isoscent) sequences of length (n|2n)(?:,? (.+))?", name)
    if not match:
        return None
    bound = {"ascent": "ascents", "descent": "descents", "isoscent": "flats"}[match[2]]
    rule = f"bounded={bound};extra={match[1][:-1] if match[1] else 1};length={match[3]}"
    rest = match[4]
    if not rest:
        return rule, 200
    if re.match(r"(with no|without two) consecutive (repeated letters|identical elements)", rest):
        return rule + ";flats=0", 200
    if found := re.fullmatch(r"(?:with|having) exactly (\w+) (ascent|descent|flat step)s?", rest):
        count = "n" if found[1] == "n" else number(found[1])
        if count is not None:
            return f"{rule};{found[2].replace(' step', '')}s={count}", 100
    return None


# ---- collections ----

def collections(name):
    """Sets and multisets of words"""
    if match := read(rf"Number of (sets|multisets) of (?:exactly (\w+) )?nonempty (binary )?words {TOTAL}(?: over (\S+) alphabet)?(.*)", name):
        kind, exactly, binary, total, letters, rest = match.groups()
        letters = 2 if binary else alphabet(letters or "")
        if exactly and not (exactly := number(exactly)) or not letters:
            return None
        rule = f"letters={letters};collection={kind};total={total}" + (f";exactly={exactly}" if exactly else "")
        if binary:
            if rest.strip() != "such that no word has a majority of 0's":
                return None
            return "words=majority;" + rule.removeprefix("letters=2;"), 1000
        last = ""
        if contains := re.match(r" containing the ([\w-]+) letter", rest):
            if contains[1] != "n-th" and ORDINALS.get(contains[1]) != letters:
                return None
            last, rest = ";use=last", rest[contains.end():]
        if not rest:
            return "words=any;" + rule + last, 1000 if letters != "n" else 200
        if re.fullmatch(rf" such that (?:all|all n) letters occur at least once in the {kind[:-1]}", rest):
            return "words=any;" + rule + ";use=all", 1000 if letters != "n" else 200
        if re.fullmatch(rf" such that if a letter occurs in the {kind[:-1]} all predecessors occur at least once", rest):
            return "words=any;" + rule + ";use=first", 200
        if found := re.fullmatch(r" such that within each (word|prefix of a word) every letter of the alphabet is at least as frequent as the "
                                 r"subsequent alphabet letter", rest):
            return f"words={IN_ORDER[found[1]]};" + rule + last, 1000 if letters != "n" else 500
    return None


def ordered_counts(name):
    """Words where the letters have to come in this order, or as often"""
    if match := read(r"Number of (n|2n)-length (binary )?words w(?: over (?:an? )?(\S+) alphabet \{.*\})? such that #\(w,\w+\) >= .* >= ([01]), where "
                     r"#\(w,x\) (?:counts|gives).*", name):
        letters = 2 if match[2] else alphabet(match[3] or "")
        return letters and (f"words=sorted;letters={letters};total={match[1]}" + (";use=all" if match[4] == "1" else ""), 1000 if letters != "n" else 200)
    seen = r"for every prefix z of w we have #\(z,a_i\) = 0 or #\(z,a_i\) >= #\(z,a_j\) for all j>i and #\(z,a_i\) counts.*"
    if match := read(rf"Number of n-length words w over (\S+) alphabet such that {seen}", name):
        return f"words=seen;letters={alphabet(match[1])};total=n", 60
    if match := read(rf"Number of words w of length n such that each letter of the (\S+) alphabet is used at least once and {seen}", name):
        return f"words=seen;letters={alphabet(match[1])};total=n;use=all", 60
    if match := read(rf"Number of words w where each letter of the (\S+) alphabet occurs (\w+) times and {seen}", name):
        times = "n" if match[2] == "n" else number(match[2])
        return times and (f"words=seen;letters={alphabet(match[1])};each={times}", 1)
    if match := read(r"Number of n-length words w over an? (\S+) alphabet such that w is empty or a prefix z concatenated with letter a_i and i=1 or "
                     r"0 < #\(z,a_\{i-1\}\) >= #\(z,a_i\), where #\(z,a_i\) counts.*", name):
        return f"words=chain;letters={alphabet(match[1])};total=n", 40
    return None


# ---- infinite words ----

def letters_of(text):
    """"0 1 1" for "011", "{0, 1, 1}" and "0,1,1", or None"""
    text = text.strip().strip("{}").strip()
    if text == "null":
        return ""
    if re.fullmatch(r"\d+(, ?\d+)+,?", text):
        return " ".join(re.findall(r"\d+", text))
    return " ".join(text) if text.isdigit() else None


def replacements(text):
    """"0->1, 1->0 1 1 1" for "0->1, 1-> 0111", or None. Also for 1->{2, 5}; 2->{1, 3}"""
    if re.search(r"(?<!\w)-\d", text):  # -1 as a letter
        return None
    found = re.findall(r"(\d+) ?-> ?(\{[\d, ]+\}|\d+(?:,\d+(?!\d* ?->))*|null)", text)
    if len(found) != text.count("->") or not found:
        return None
    return ", ".join(f"{one if re.search('[{]', text) and int(one) > 9 else ' '.join(one)}->{letters_of(many)}" for one, many in found)


def first_letters(terms, rules):
    """What a limit begins with. The words of some block rules get to several limits by turns, so these need more letters."""
    blocks = any(len(rule.split("->")[0].split()) > 1 for rule in (rules or "").split(","))
    return " ".join(terms.split(",")[:12 if blocks else 1])


def words_from_letters(name, terms):
    """Limits of words where letters or blocks are replaced, and words where that is done once"""
    begin = terms.split(",")[0]
    if match := read(r"\{(.*)\}-transform of the .*\b(A\d{6})", name):
        rules = replacements(match[1])
        source = LIMITS.get(match[2], match[2])
        return rules and (f"word={source};replace={rules}", 10000)
    if match := read(r"(?:\d+-)?(?:Limiting|Limit) (?:\d-)?word (?:of|under)(?: the)? (?:morphism|mapping|substitution) (.*?)"
                     r"(?:,? (?:starting |started |with |using )+(?:from|by|with|initial term|axiom)?:? ?(\d+))?", name):
        rules = replacements(match[1])
        start = match[2] or (rules or " ").split("->")[0].replace(" ", "")
        return rules and (f"word={rules};start={' '.join(start)};limit={first_letters(terms, rules)}", 100000)
    if match := read(r"(?:Word obtained from axiom (\d) using|Infinite word generated by) the morphism (.*?)(?: starting from (\d+))?", name):
        rules, start = replacements(match[2]), match[1] or match[3]
        return rules and start and (f"word={rules};start={' '.join(start)};limit={begin}", 100000)
    if match := read(r".*[Ff]ixed point of (?:the )?morphism (.*?)(?:,? starting (?:from|with) (?:a\(\d\) ?= ?)?(\d))?", name):
        rules = replacements(match[1])
        return rules and (f"word={rules};start={match[2] or begin};limit={begin}", 100000)
    if match := read(r"Apply the (?:\w+ )?morphism (.*?) n times to 1, and concatenate the resulting string", name):
        rules = replacements(match[1].replace(":", ""))
        return rules and (f"word={rules};start=1;digits=yes", 20)
    if match := read(r"Infinite palindromic word \(a\(1\),a\(2\),a\(3\),\.\.\.\) with initial word w\(1\) = \(([0-3,]+)\) and midword sequence \(a\(n\)\); "
                     r"see (?:Comments|A260390)", name):
        return f"word={letters_of(match[1])};mirror=yes", 100000
    if match := read(r"Christoffel word of slope (\d+)/(\d+)", name):
        return f"word=slope {match[1]}/{match[2]}", 10**18
    return None


READERS = (equal_blocks, avoided_blocks, counted_letters, sums_of_strings, traces, growing, collections, ordered_counts)


def word_rule(name, terms="0"):
    """(the rule, the largest n) for a name, or None. The terms only say with which letter a word begins."""
    name = name.strip().rstrip(".")
    for reader in READERS:
        if found := reader(name):
            return found
    return words_from_letters(name, terms) or None


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = Path(sys.argv[1]), *(str(Path(name).resolve()) for name in sys.argv[2:4])
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    ids = {id for id, row in families.read_ledger().items() if row.family == "permutations-words"} - compiled_native(seqcalc)
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    lines = {}
    for id, text in entries_at_head(oeisdata, folders):
        entry = read_entry(text)
        if f"A{id:06}" in TOO_SLOW | OTHER_DEFINITIONS:
            continue
        if id not in ids or "terms" not in entry or not (found := word_rule(entry["name"], entry["terms"])):
            continue
        rule, largest = found
        largest = max(largest, last_published(entry, families.ROOT / "reference" / "bfiles" / f"b{id:06}.txt"))
        lines[id] = csv_line([f"A{id:06}", entry["offset"], "word", "", largest, "", rule])

    with tempfile.TemporaryDirectory() as folder:
        tables = Path(folder) / "tables"
        shutil.copytree(OUTPUT, tables)  # for words made from another sequence
        write_table(tables, sorted(lines.items()), stays=lambda row: int(row["sequence"][1:]) not in lines)
        passed, wrong = check(check_native, folder, sorted(lines))
    written = write_better(output, [(id, line) for id, line in sorted(lines.items()) if id in passed], ids, "word")
    print(f"{len(passed):,} of the {len(ids):,} sequences, {sum(len(lines[id]) for id in passed):,} bytes")
    print(f"{len(passed) - len(written):,} of them get further with another row")
    reasons = defaultdict(list)
    for id in sorted(lines.keys() - passed):
        reasons[wrong.get(id, "check_native gave no result")].append(f"A{id:06}")
    print(f"{len(lines) - len(passed):,} have a rule, but not the published terms:")
    for why, names in reasons.items():
        print(f"  {why}: {' '.join(names)}")


if __name__ == "__main__":
    main()
