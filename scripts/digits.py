"""Makes the lines of web/data/tables for table-driven digit functions, from OEIS entries.

usage: python scripts/digits.py path/to/oeisdata path/to/seqcalc path/to/check_native [output folder]

It reads the entries of the family DF from the current commit of a local clone, except those that are already in the C++
code or in another table kind. Each recognized entry produces one or more candidate specs supported by
src/native/digit_table.cpp:
  circular <base> <diff>
  map <src> <op> <base> [p1] [p2]
  iter <start> <op> <base> <k>
  pal <base> <first_digit> <add> <div>
  pow_first <base> <digit> <min_exp>
  concat <mode> <base> <to_base> [param]
  filter <src> <cond> <base> <p1> [p2]
  comp <id1> <id2>

Every candidate row is checked with check_native against all published terms in the entry and its b-file (so run
fetch_bfiles.py for DF first). Only rows that match every published term are written. Lines of other kinds stay as they
are.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given. src/native/tables.cpp reads it:
  124.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A124714,0,digit,,circular 21 1,,
"""

import csv
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import families
from import_oeis import entries_at_head, read_entry
from recurrences import OUTPUT, csv_line, write_table

ROOT = Path(__file__).parent.parent
AT_ONCE = 1000  # sequences per check_native call

NAMED_BASES = {
    "binary": 2,
    "base-2": 2,
    "base 2": 2,
    "ternary": 3,
    "base-3": 3,
    "base 3": 3,
    "quaternary": 4,
    "base-4": 4,
    "base 4": 4,
    "quinary": 5,
    "base-5": 5,
    "base 5": 5,
    "senary": 6,
    "base-6": 6,
    "base 6": 6,
    "septenary": 7,
    "base-7": 7,
    "base 7": 7,
    "octal": 8,
    "base-8": 8,
    "base 8": 8,
    "nonary": 9,
    "base-9": 9,
    "base 9": 9,
    "decimal": 10,
    "base-10": 10,
    "base 10": 10,
    "duodecimal": 12,
    "base-12": 12,
    "base 12": 12,
    "hexadecimal": 16,
    "hex": 16,
    "base-16": 16,
    "base 16": 16,
}

WORD_NUMBERS = {
    "zero": 0,
    "one": 1,
    "two": 2,
    "three": 3,
    "four": 4,
    "five": 5,
    "six": 6,
    "seven": 7,
    "eight": 8,
    "nine": 9,
    "ten": 10,
}

POWER_WORDS = {
    "squares": 2,
    "square": 2,
    "cubes": 3,
    "cube": 3,
    "fourth powers": 4,
    "4th powers": 4,
    "fifth powers": 5,
    "5th powers": 5,
    "sixth powers": 6,
    "6th powers": 6,
}


def extract_base(text, default=10):
    """Extracts a radix mentioned in text (e.g. 'base 7', 'base-3', 'binary'), or returns default."""
    m = re.search(r"\b(?:in |to )?base[- ](\d+)\b", text, re.I)
    if m:
        b = int(m[1])
        if 2 <= b <= 1000:
            return b
    low = text.lower()
    for word, b in NAMED_BASES.items():
        if re.search(rf"\b{re.escape(word)}\b", low):
            return b
    return default


def parse_digit_token(tok):
    tok = tok.strip().strip("'\"`")
    if tok.isdigit():
        return int(tok)
    return WORD_NUMBERS.get(tok.lower())


def parse_digit_list(text, base):
    """Parses a list of digits like '0, 1 and 2' or '{1, 2, 3}' into a bitmask, or None."""
    cleaned = text.strip().strip("{}[]()")
    if re.fullmatch(r"all odd(?: digits)?|odd(?: digits)?", cleaned, re.I):
        mask = 0
        for d in range(1, min(base, 64), 2):
            mask |= 1 << d
        return mask
    if re.fullmatch(r"all even(?: digits)?|even(?: digits)?", cleaned, re.I):
        mask = 0
        for d in range(0, min(base, 64), 2):
            mask |= 1 << d
        return mask
    if re.fullmatch(r"nonzero(?: digits)?|non-zero(?: digits)?", cleaned, re.I):
        mask = 0
        for d in range(1, min(base, 64)):
            mask |= 1 << d
        return mask

    # Split on commas, 'and', 'or', whitespace.
    parts = [p for p in re.split(r"[,;\s]+|\band\b|\bor\b", cleaned) if p]
    if not parts:
        return None
    mask = 0
    for p in parts:
        d = parse_digit_token(p)
        if d is None or not (0 <= d < min(base, 64)):
            return None
        mask |= 1 << d
    return mask if mask else None


def parse_circular(name):
    m = re.search(
        r"^Number of base (\d+) circular n-digit numbers with adjacent digits differing by (\d+) or less\b",
        name,
        re.I,
    )
    if not m:
        return []
    base, diff = int(m[1]), int(m[2])
    if 2 <= base <= 64 and 0 <= diff < base:
        return [f"circular {base} {diff}"]
    return []


def parse_comp(name, native_ids):
    m = re.search(
        r"^(?:Permutation of nonnegative integers:\s*)?a\(n\)\s*=\s*A(\d{6})\(A(\d{6})\(n\)\)\s*\.?$",
        name.strip(),
    )
    if not m:
        return []
    id1, id2 = int(m[1]), int(m[2])
    if id1 in native_ids and id2 in native_ids:
        return [f"comp {id1} {id2}"]
    return []


def parse_pow_first(name):
    m = re.search(
        r"^Powers of (\d+) (?:with (?:initial|leading|first) digit|beginning with(?: the digit)?|"
        r"starting with(?: the digit)?) (\d+)\b",
        name,
        re.I,
    )
    if not m:
        return []
    base, digit = int(m[1]), int(m[2])
    if 2 <= base <= 1000 and 1 <= digit <= 9:
        return [f"pow_first {base} {digit} 0", f"pow_first {base} {digit} 1"]
    return []


def parse_pal(name, terms):
    specs = []
    # a(n) = (s(n) + c) / k, where s(n) = n-th base b palindrome that starts with d.
    m = re.search(
        r"a\(n\)\s*=\s*\(\s*s\(n\)\s*([+-])\s*(\d+)\s*\)\s*/\s*(\d+),\s*where\s+s\(n\)\s*=\s*"
        r"(?:the )?n-th base[- ](\d+) palindrome (?:that |which )?(?:starts|begins) with (\d+)",
        name,
        re.I,
    )
    if m:
        sign = 1 if m[1] == "+" else -1
        add = sign * int(m[2])
        div = int(m[3])
        base = int(m[4])
        d = int(m[5])
        if 2 <= base <= 100 and 1 <= d < base and div > 0:
            specs.append(f"pal {base} {d} {add} {div}")
            return specs

    # Base-b palindromes starting with digit d.
    m = re.search(
        r"^(?:Base[- ](\d+) palindromes|Palindromes in base[- ](\d+)) "
        r"(?:that |which )?(?:start|begin)(?:ning|ing)? with(?: the digit)? (\d+)\b",
        name,
        re.I,
    )
    if m:
        base = int(m[1] or m[2])
        d = int(m[3])
        if 2 <= base <= 100 and 1 <= d < base:
            specs.append(f"pal {base} {d} 0 1")
            return specs

    # Decimal palindromes starting with digit d.
    m = re.search(
        r"^(?:Decimal )?[Pp]alindromes (?:that |which )?(?:start|begin)(?:ning|ing)? with(?: the digit)? (\d+)\b",
        name,
    )
    if m:
        d = int(m[1])
        if 1 <= d <= 9:
            specs.append(f"pal 10 {d} 0 1")
            return specs

    # Palindromes in base b.
    m = re.match(r"^(?:Palindromes in base[- ](\d+)|Base[- ](\d+) palindromes)\.?$", name.strip(), re.I)
    if m:
        base = int(m[1] or m[2])
        if 2 <= base <= 100:
            first = 0 if (terms and terms[0] == 0) else -1
            specs.append(f"pal {base} {first} 0 1")
            specs.append(f"pal {base} {-1 if first == 0 else 0} 0 1")
            return specs

    # Linear transform of base-10 palindromes A002113: a(n) = (A002113(n) + c) / k.
    m = re.search(
        r"a\(n\)\s*=\s*\(\s*A002113\(n\)\s*([+-])\s*(\d+)\s*\)\s*/\s*(\d+)",
        name,
    )
    if m:
        sign = 1 if m[1] == "+" else -1
        add = sign * int(m[2])
        div = int(m[3])
        if div > 0:
            specs.append(f"pal 10 0 {add} {div}")
            specs.append(f"pal 10 -1 {add} {div}")
    return specs


def parse_iter(name, terms):
    if not terms:
        return []
    start = terms[0]
    if start < 0:
        return []
    base = extract_base(name, 10)
    specs = []

    # Start with X and repeatedly reverse the digits and add Y to get the next term.
    m = re.search(
        r"Start with (\d+) and repeatedly reverse (?:the )?digits and add (\d+)",
        name,
        re.I,
    )
    if m:
        s0, k = int(m[1]), int(m[2])
        specs.append(f"iter {s0} rev_add {base} {k}")
        return specs

    # Reverse and Add!
    if re.search(r"Reverse and Add", name, re.I) and not re.search(
        r"steps|number of|palindrome|trajectory|seed|Lychrel|length|digits in|terms of", name, re.I
    ):
        specs.append(f"iter {start} rev_add {base} 0")
        return specs

    # RATS: Reverse Add Then Sort.
    if re.search(r"\bRATS\b", name) and re.search(r"starting with|a\([01]\)\s*=", name, re.I):
        specs.append(f"iter {start} rats {base} 0")
        return specs

    # Sort then Add.
    if re.search(r"Sort[- ]then[- ]Add", name, re.I) and not re.search(r"reached|steps|number of|palindrome", name, re.I):
        specs.append(f"iter {start} sort_add {base} 0")
        return specs

    # Reverse and add k: a(n) = R(a(n-1)) + k.
    m = re.search(r"a\(n\)\s*=\s*R\(a\(n-1\)\)\s*\+\s*(\d+)", name)
    if m:
        k = int(m[1])
        specs.append(f"iter {start} rev_add {base} {k}")
        return specs

    # Add k and reverse: a(n) = R(a(n-1) + k).
    m = re.search(r"a\(n\)\s*=\s*R\(a\(n-1\)\s*\+\s*(\d+)\)", name)
    if m:
        k = int(m[1])
        specs.append(f"iter {start} add_rev {base} {k}")
        return specs

    # Incrementing each digit of a(n-1) by k / Add k to each of the preceding digits.
    m = re.search(
        r"(?:incrementing|increase|add (\d+) to) each (?:(?:decimal )?digit|of the preceding digits)"
        r"(?: of (?:the )?(?:previous term|a\(n-1\)))?(?: by (\d+))?",
        name,
        re.I,
    )
    if m and re.search(r"start|beginning|previous term|preceding|a\([01]\)", name, re.I):
        k = int(m[1] or m[2] or 1)
        if 1 <= k <= 9:
            specs.append(f"iter {start} inc_digits {base} {k}")
    return specs


def parse_concat(name, offset):
    specs = []
    # n concatenated with n + k.
    m = re.search(r"\bn concatenated with n\s*\+\s*(\d+)\b", name, re.I)
    if m:
        base = extract_base(name, 10)
        k = int(m[1])
        if 2 <= base <= 100:
            specs.append(f"concat n_nk {base} {base} {k}")
            if base < 10:
                specs.append(f"concat n_nk {base} 10 {k}")
            return specs

    if "concatenat" not in name.lower():
        return []

    base = extract_base(name, 10)
    if not (2 <= base <= 100):
        return []

    # 1, 2, ..., n, n-1, ..., 1
    if re.search(r"1,\s*2,.*n,\s*n-1,.*1|1\.\.n\.\.1", name, re.I):
        specs.append(f"concat 1_to_n_to_1 {base} {base}")
        if base < 10:
            specs.append(f"concat 1_to_n_to_1 {base} 10")
        return specs

    # n down to 1
    if re.search(r"(?:from )?n down to 1|n,\s*n-1,.*1", name, re.I):
        specs.append(f"concat n_to_1 {base} {base}")
        if base < 10:
            specs.append(f"concat n_to_1 {base} 10")
        return specs

    # 1 to n or 0 to n
    if re.search(r"(?:from )?[01] to n|1,\s*2,\s*3,\s*\.\.\.,?\s*n|first n (?:positive )?(?:integers|numbers)", name, re.I):
        mode = "0_to_n" if offset == 0 else "1_to_n"
        specs.append(f"concat {mode} {base} {base}")
        if base < 10:
            specs.append(f"concat {mode} {base} 10")
        if mode == "0_to_n":
            specs.append(f"concat 1_to_n {base} {base}")
    return specs


def parse_source(phrase, native_ids):
    """Parses a target expression phrase into a list of candidate source strings for 'map'."""
    p = phrase.strip().rstrip(".")
    p = re.sub(r"^(?:the )+", "", p, flags=re.I)

    # Exact A-number reference.
    m = re.match(r"^(?:n-th term of )?A(\d{6})(?:\(n(?:\s*([+-])\s*(\d+))?\))?$", p)
    if m:
        aid = int(m[1])
        if aid in native_ids:
            if m[2]:
                shift = int(m[3]) * (1 if m[2] == "+" else -1)
                return [f"seq {aid} {shift}"]
            return [f"seq {aid} 0", f"seq {aid} 1", f"seq {aid} -1"]
        return []

    if re.fullmatch(r"n|nonnegative integers?|natural numbers?|positive integers?|integers?", p, re.I):
        return ["n"]

    # Linear: a*n + b, a*n - b, a*n, even/odd numbers.
    if re.fullmatch(r"even numbers?|2\*?n", p, re.I):
        return ["lin 2 0"]
    if re.fullmatch(r"odd numbers?|2\*?n\s*\+\s*1", p, re.I):
        return ["lin 2 1", "lin 2 -1"]
    m = re.fullmatch(r"(\d+)\s*\*?\s*n(?:\s*([+-])\s*(\d+))?", p)
    if m:
        a = int(m[1])
        b = int(m[3]) * (1 if m[2] == "+" else -1) if m[2] else 0
        if a > 0:
            return [f"lin {a} {b}"]

    # Powers of n: n^e, squares, cubes.
    m = re.fullmatch(r"n\^(\d+)", p)
    if m:
        e = int(m[1])
        if 1 <= e <= 100:
            return [f"pow {e}"]
    low = p.lower()
    if low in POWER_WORDS:
        return [f"pow {POWER_WORDS[low]}"]

    # Exponentials: b^n, powers of b.
    m = re.fullmatch(r"(\d+)\^n|powers of (\d+)", p, re.I)
    if m:
        b = int(m[1] or m[2])
        if 2 <= b <= 1000:
            return [f"exp {b}"]
    m = re.fullmatch(r"powers of (two|three|four|five|six|seven|eight|nine|ten)", p, re.I)
    if m:
        b = WORD_NUMBERS[m[1].lower()]
        return [f"exp {b}"]

    # Factorials.
    if re.fullmatch(r"n!|factorials?|n-th factorial", p, re.I):
        return ["fact"]

    # Primes.
    if re.fullmatch(r"prime\(n\)|p\(n\)|p_n|n-th prime|primes?", p, re.I):
        return ["prime"]

    # Fibonacci.
    if re.fullmatch(r"Fibonacci\(n\)|F\(n\)|F_n|n-th Fibonacci number|Fibonacci numbers?", p, re.I):
        return ["fib"]

    # Triangular numbers.
    if re.fullmatch(r"triangular numbers?|n-th triangular number|n\*\(n\+1\)/2|T\(n\)", p, re.I):
        return ["tri"]

    return []


def parse_map(name, native_ids):
    specs = []
    # Strip trailing parentheticals or period for cleaner matching.
    clean = name.strip().rstrip(".")
    base = extract_base(clean, 10)

    def add_src_op(src_phrase, op_str):
        for src in parse_source(src_phrase, native_ids):
            specs.append(f"map {src} {op_str}")

    # 1. Written in base b / Base-b representation of ... / Sequence Axxxxxx in binary.
    m = re.match(
        r"^(?:Sequence )?(.+?)\s+(?:written )?in (?:base[- ](\d+)|binary|ternary|quaternary|quinary|senary|septenary|octal|nonary)$",
        clean,
        re.I,
    )
    if m:
        b = int(m[2]) if m[2] else extract_base(clean, 10)
        if 2 <= b <= 10:
            add_src_op(m[1], f"repr {b}")
            if specs:
                return specs

    m = re.match(r"^(?:Base[- ](\d+)|Binary|Ternary|Quaternary|Quinary|Senary|Septenary|Octal|Nonary) representation of (.+)$", clean, re.I)
    if m:
        b = int(m[1]) if m[1] else extract_base(clean, 10)
        if 2 <= b <= 10:
            add_src_op(m[2], f"repr {b}")
            if specs:
                return specs

    # 2. Sum of (k-th powers of) digits of ...
    m = re.match(
        r"^Sum of (?:the )?(?:(?:base[- ](\d+)|binary|ternary|octal|decimal|hexadecimal) )?"
        r"(?:(squares|cubes|fourth powers|4th powers|fifth powers|5th powers) of (?:the )?)?digits "
        r"(?:of|in) (?:(?:base[- ](\d+)|binary|ternary|octal|decimal) (?:representation|expansion) of )?(.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        b = int(m[1] or m[3] or m[5] or base)
        pw = POWER_WORDS.get(m[2].lower(), 1) if m[2] else 1
        if 2 <= b <= 1000:
            add_src_op(m[4], f"sum {b} {pw}")
            if specs:
                return specs

    # 3. Product of (nonzero) digits of ...
    m = re.match(
        r"^Product of (?:the )?(nonzero |non-zero )?(?:(?:base[- ](\d+)|decimal|binary|ternary|octal) )?digits "
        r"(?:of|in) (?:(?:base[- ](\d+)|binary|ternary|octal|decimal) (?:representation|expansion) of )?(.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        op = "prod_nz" if m[1] else "prod"
        b = int(m[2] or m[3] or m[5] or base)
        if 2 <= b <= 1000:
            add_src_op(m[4], f"{op} {b}")
            if specs:
                return specs

    # 4. Number of d's in ...
    m = re.match(
        r"^Number of (\d+)'?s in (?:the )?(?:(?:base[- ](\d+)|binary|ternary|quaternary|quinary|octal|decimal|hexadecimal) "
        r"(?:representation|expansion) of )?(.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        d = int(m[1])
        b = int(m[2] or m[4] or base)
        if 2 <= b <= 1000 and 0 <= d < b:
            add_src_op(m[3], f"count {b} {d}")
            if specs:
                return specs

    # 5. Number of (distinct) digits in/of ...
    m = re.match(
        r"^Number of (distinct |different )?(?:(?:base[- ](\d+)|binary|ternary|quaternary|quinary|octal|decimal|hexadecimal) )?"
        r"digits (?:in|of) (?:the )?(?:(?:base[- ](\d+)|binary|ternary|quaternary|quinary|octal|decimal|hexadecimal) "
        r"(?:representation|expansion) of )?(.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        op = "distinct" if m[1] else "len"
        b = int(m[2] or m[3] or m[5] or base)
        if 2 <= b <= 1000:
            add_src_op(m[4], f"{op} {b}")
            if specs:
                return specs

    # 6. Number of (distinct) runs in ...
    m = re.match(
        r"^Number of (distinct )?runs in (?:the )?(?:(?:base[- ](\d+)|binary|ternary|quaternary|octal|decimal) )?"
        r"(?:representation|expansion|digits) of (.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        op = "druns" if m[1] else "runs"
        b = int(m[2] or m[4] or base)
        if 2 <= b <= 1000:
            add_src_op(m[3], f"{op} {b}")
            if specs:
                return specs

    # 7. First/Leading/Last/Final/Largest/Smallest digit of ...
    m = re.match(
        r"^(First|Leading|Last|Final|Largest|Max(?:imal|imum)?|Smallest|Min(?:imal|imum)?|Last nonzero|Final nonzero) "
        r"(?:(?:base[- ](\d+)|decimal|binary|ternary|octal) )?digit (?:of|in) (.+?)(?: in base[- ](\d+))?$",
        clean,
        re.I,
    )
    if m:
        kind = m[1].lower()
        if kind in ("first", "leading"):
            op = "first"
        elif kind in ("last", "final"):
            op = "last"
        elif "nonzero" in kind:
            op = "last_nz"
        elif kind.startswith(("larg", "max")):
            op = "max"
        else:
            op = "min"
        b = int(m[2] or m[4] or base)
        if 2 <= b <= 1000:
            add_src_op(m[3], f"{op} {b}")
            if specs:
                return specs

    # 8. Digital root of ...
    m = re.match(r"^Digital root of (.+?)(?: in base[- ](\d+))?$", clean, re.I)
    if m:
        b = int(m[2]) if m[2] else base
        if 2 <= b <= 1000:
            add_src_op(m[1], f"droot {b}")
            if specs:
                return specs

    # 9. Reverse / Digit reversal of ...
    m = re.match(
        r"^(?:Digit )?[Rr]evers(?:e|al) of (?:the )?(?:(?:base[- ](\d+)|decimal|binary|ternary|octal) )?"
        r"(?:digits of |representation of )?(.+?)(?: in base[- ](\d+))?$",
        clean,
    )
    if m:
        b = int(m[1] or m[3] or base)
        if 2 <= b <= 1000:
            add_src_op(m[2], f"rev {b}")
            if specs:
                return specs

    # 10. Sort digits of ...
    m = re.match(
        r"^(?:Sort|Arrange) (?:the )?(?:(?:base[- ](\d+)|decimal|binary) )?digits of (.+?) "
        r"(?:in |into )?(increasing|ascending|nondecreasing|decreasing|descending|nonincreasing) order",
        clean,
        re.I,
    )
    if m:
        b = int(m[1]) if m[1] else base
        op = "sort_asc" if m[3].lower() in ("increasing", "ascending", "nondecreasing") else "sort_desc"
        if 2 <= b <= 1000:
            add_src_op(m[2], f"{op} {b}")
            if specs:
                return specs

    # 11. Swap digits d1 and d2 / Replace d1 with d2 and vice versa.
    m = re.search(
        r"^In (?:the (?:sequence of )?)?(prime numbers|number n),\s*"
        r"replace all (?:the )?(?:\(decimal\) )?(?:digits? )?'?(\d+)'?(?: digits?)? with '?(\d+)'? and vice versa",
        clean,
        re.I,
    )
    if m:
        target = "primes" if "prime" in m[1].lower() else "n"
        d1, d2 = int(m[2]), int(m[3])
        if 2 <= base <= 1000 and 0 <= d1 < base and 0 <= d2 < base:
            add_src_op(target, f"swap {base} {d1} {d2}")
            if specs:
                return specs

    m = re.search(
        r"Replace (?:any )?(?:(?:base[- ](\d+)|decimal|binary|ternary) )?digit '?(\d+)'? with '?(\d+)'? and vice versa"
        r"(?: in (.+))?",
        clean,
        re.I,
    )
    if m:
        b = int(m[1]) if m[1] else base
        d1, d2 = int(m[2]), int(m[3])
        target = m[4] or "n"
        if 2 <= b <= 1000 and 0 <= d1 < b and 0 <= d2 < b:
            add_src_op(target, f"swap {b} {d1} {d2}")
            if specs:
                return specs

    m = re.search(
        r"Swap (?:the )?(?:(?:base[- ](\d+)|decimal|binary|ternary) )?digits '?(\d+)'? and '?(\d+)'? in (.+)",
        clean,
        re.I,
    )
    if m:
        b = int(m[1]) if m[1] else base
        d1, d2 = int(m[2]), int(m[3])
        if 2 <= b <= 1000 and 0 <= d1 < b and 0 <= d2 < b:
            add_src_op(m[4], f"swap {b} {d1} {d2}")
            if specs:
                return specs

    # 12. Delete/Remove/Omit digit(s) from ...
    m = re.match(
        r"^(?:Delete|Remove|Omit) (?:all )?(?:the )?(?:digits? )?(.+?) from (?:the (?:terms of the )?(?:sequence of )?)?(.+)$",
        clean,
        re.I,
    )
    if m:
        mask = parse_digit_list(m[1], base)
        if mask is not None:
            # Single digit -> omit, multi-digit -> omit_mask.
            if mask & (mask - 1) == 0:
                d = (mask.bit_length() - 1)
                add_src_op(m[2], f"omit {base} {d}")
            else:
                add_src_op(m[2], f"omit_mask {base} {mask}")
            if specs:
                return specs

    return specs


def parse_filter(name):
    clean = name.strip().rstrip(".")
    base = extract_base(clean, 10)
    if not (2 <= base <= 64):
        return []
    specs = []

    # Direct form: "Number of runs in the base b representation of n is congruent to r mod m."
    m = re.match(
        r"^Number of runs in (?:the )?(?:base[- ](\d+)|binary|ternary|quaternary|octal|decimal) "
        r"(?:representation|expansion) of n is congruent to (\d+)\s*\(?\s*mod\s*(\d+)\s*\)?$",
        clean,
        re.I,
    )
    if m:
        b = int(m[1]) if m[1] else base
        r, mod = int(m[2]), int(m[3])
        if 2 <= b <= 64 and mod > 0 and 0 <= r < mod:
            return [f"filter n runs_mod {b} {mod} {r}", f"filter pos runs_mod {b} {mod} {r}"]

    # Determine filter source.
    src_list = []
    rest = clean
    m = re.match(r"^(?:Positive )?[Mm]ultiples of (\d+)\s+(.+)$", clean)
    if m:
        k = int(m[1])
        if k > 0:
            src_list = [f"lin {k} 0"]
            rest = m[2]
    elif re.match(r"^Triangular numbers\s+(.+)$", clean, re.I):
        src_list = ["tri"]
        rest = re.match(r"^Triangular numbers\s+(.+)$", clean, re.I)[1]
    elif re.match(r"^Squares\s+(.+)$", clean, re.I):
        src_list = ["sq"]
        rest = re.match(r"^Squares\s+(.+)$", clean, re.I)[1]
    elif re.match(r"^(?:Nonnegative |Positive )?(?:integers|numbers)\s+(.+)$", clean, re.I):
        is_pos = clean.lower().startswith("positive")
        src_list = ["pos", "n"] if is_pos else ["n", "pos"]
        rest = re.match(r"^(?:Nonnegative |Positive )?(?:integers|numbers)\s+(.+)$", clean, re.I)[1]
    else:
        return []

    # Condition 1: only digits from set.
    m = re.search(
        r"(?:composed of|using only|containing only|with only|whose (?:(?:base[- ]\d+|decimal|binary|ternary|octal) )?digits "
        r"(?:are|belong to|come from)(?: only)?|with) "
        r"(?:(?:the )?(?:base[- ]\d+|decimal|binary|ternary|octal) )?"
        r"(?:digits? )?(?:in |from )?(\{[^}]+\}|(?:all )?(?:odd|even|nonzero|non-zero) digits?|[\d,\s]+(?:and [\d]+)?)$",
        rest,
        re.I,
    )
    if m:
        mask = parse_digit_list(m[1], base)
        if mask is not None:
            for src in src_list:
                specs.append(f"filter {src} only_mask {base} {mask}")
            return specs

    # Condition 2: without / containing no digit d.
    m = re.search(
        r"(?:without|containing no|not containing|with no) (?:the |a )?(?:base[- ]\d+ )?(?:digit )?'?(\d+)'?"
        r"(?: in their (?:decimal|base[- ]\d+) representation)?$",
        rest,
        re.I,
    )
    if m:
        d = int(m[1])
        if 0 <= d < base:
            for src in src_list:
                specs.append(f"filter {src} no_digit {base} {d}")
            return specs

    # Condition 3: containing digit d.
    m = re.search(
        r"(?:containing|with at least one) (?:the |a )?(?:base[- ]\d+ )?(?:digit )?'?(\d+)'?"
        r"(?: in their (?:decimal|base[- ]\d+) representation)?$",
        rest,
        re.I,
    )
    if m:
        d = int(m[1])
        if 0 <= d < base:
            for src in src_list:
                specs.append(f"filter {src} has_digit {base} {d}")
            return specs

    # Condition 4: runs congruent to r mod m / odd or even number of runs.
    m = re.search(r"runs.*?(odd|even)|(?:odd|even) number of runs", rest, re.I)
    if m:
        rem = 1 if "odd" in rest.lower() else 0
        for src in src_list:
            specs.append(f"filter {src} runs_mod {base} 2 {rem}")
        return specs

    m = re.search(r"runs.*?congruent to (\d+)\s*\(?\s*mod\s*(\d+)\s*\)?", rest, re.I)
    if m:
        r, mod = int(m[1]), int(m[2])
        if mod > 0 and 0 <= r < mod:
            for src in src_list:
                specs.append(f"filter {src} runs_mod {base} {mod} {r}")
            return specs

    return specs


def parse_frac_base(name):
    clean = name.strip().rstrip(".")
    m = re.match(r"^n written in fractional base (\d+)/(\d+)$", clean, re.I)
    if m:
        p, q = int(m[1]), int(m[2])
        if 2 <= q < p <= 10:
            return [f"frac_base {p} {q} repr"]
    m = re.match(r"^Sum of digits of n written in fractional base (\d+)/(\d+)$", clean, re.I)
    if m:
        p, q = int(m[1]), int(m[2])
        if 2 <= q < p <= 100:
            return [f"frac_base {p} {q} sum"]
    return []


def parse_digitwise(name):
    clean = name.strip().rstrip(".")
    m = re.match(r"^Tersum n \+ (\d+)$", clean, re.I)
    if m:
        return [f"digitwise add 3 {int(m[1])}"]
    return []


def parse_entry(name, offset, terms, native_ids):
    """Returns a deduplicated list of candidate spec strings for an entry."""
    candidates = []
    for fn in (
        lambda: parse_circular(name),
        lambda: parse_comp(name, native_ids),
        lambda: parse_pow_first(name),
        lambda: parse_pal(name, terms),
        lambda: parse_iter(name, terms),
        lambda: parse_concat(name, offset),
        lambda: parse_frac_base(name),
        lambda: parse_digitwise(name),
        lambda: parse_map(name, native_ids),
        lambda: parse_filter(name),
    ):
        for spec in fn():
            if spec not in candidates:
                candidates.append(spec)
    return candidates


def beside(tool, name):
    """The program with this name in the folder of another one, which ends with .exe on Windows"""
    return Path(tool).with_name(name + Path(tool).suffix)


def compiled_native(seqcalc):
    """The A-numbers implemented directly in C++ (ignoring web/data/tables)."""
    with tempfile.TemporaryDirectory() as empty:
        result = subprocess.run(
            [str(Path(seqcalc).resolve()), "--list", "--data", empty],
            check=True,
            capture_output=True,
            text=True,
            encoding="utf-8",
        )
        return {int(line[1:]) for line in result.stdout.split()}


def other_table_ids(folder):
    """A-numbers already present in folder under a table kind other than 'digit'."""
    ids = set()
    if not folder.exists():
        return ids
    for path in folder.glob("*.csv"):
        with path.open(encoding="utf-8", newline="") as file:
            for row in csv.DictReader(file):
                if row["kind"] != "digit":
                    ids.add(int(row["sequence"][1:]))
    return ids


def verify_candidates(check_native, candidates):
    """Runs check_native on {id: (offset, spec)} in a temporary folder. Returns (passed_ids, failed_reasons)."""
    if not candidates:
        return set(), {}
    passed, failed = set(), {}
    with tempfile.TemporaryDirectory() as temp:
        tables = Path(temp) / "tables"
        lines = [
            (id, csv_line([f"A{id:06}", offset, "digit", "", spec, "", ""]))
            for id, (offset, spec) in sorted(candidates.items())
        ]
        write_table(tables, lines, stays=lambda row: False)
        ids = sorted(candidates)
        for start in range(0, len(ids), AT_ONCE):
            chunk = ids[start:start + AT_ONCE]
            arg = ",".join(f"A{id:06}" for id in chunk)
            result = subprocess.run(
                [
                    str(Path(check_native).resolve()),
                    "--tables",
                    temp,
                    "--reference",
                    str(ROOT / "reference"),
                    "--wrong-bfiles",
                    str(ROOT / "tools" / "wrong_bfiles.csv"),
                    "--wrong-terms",
                    str(ROOT / "tools" / "wrong_terms.csv"),
                    "--only",
                    arg,
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
            for line in result.stdout.splitlines():
                if not re.match(r"^A\d{6}: ", line):
                    continue
                id = int(line[1:7])
                if line.endswith(" 0 wrong"):
                    passed.add(id)
                else:
                    failed[id] = line[9:]
            for id in chunk:
                if id not in passed and id not in failed:
                    failed[id] = result.stderr.strip() or "check_native gave no result"
    return passed, failed


def rows_for(seqcalc, check_native, entries, skip_ids=()):
    """Returns (table lines, {id: reason}) for entries [(id, text)]."""
    native = compiled_native(seqcalc)
    skip = native | set(skip_ids)
    parsed = {}
    info = {}
    for id, text in entries:
        if id in skip:
            continue
        entry = read_entry(text)
        if "offset" not in entry or "terms" not in entry:
            continue
        terms = [int(t) for t in entry["terms"].split(",")[:3]]
        info[id] = (entry["offset"], entry["name"])
        specs = parse_entry(entry["name"], entry["offset"], terms, native)
        if specs:
            parsed[id] = specs

    accepted = {}
    last_failed = {}
    max_rounds = max((len(v) for v in parsed.values()), default=0)
    for rnd in range(max_rounds):
        batch = {
            id: (info[id][0], specs[rnd])
            for id, specs in parsed.items()
            if id not in accepted and rnd < len(specs)
        }
        if not batch:
            break
        passed, failed = verify_candidates(check_native, batch)
        for id in passed:
            accepted[id] = batch[id][1]
        for id, why in failed.items():
            last_failed[id] = (batch[id][1], why)

    lines = [
        (id, csv_line([f"A{id:06}", info[id][0], "digit", "", accepted[id], "", ""]))
        for id in sorted(accepted)
    ]
    left_out = {}
    for id in info:
        if id in accepted:
            continue
        if id in last_failed:
            spec, why = last_failed[id]
            left_out[id] = f"doesn't fit ({spec}): {why}"
        else:
            left_out[id] = "not a table digit function"
    return lines, left_out


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    oeisdata, seqcalc, check_native = sys.argv[1], sys.argv[2], sys.argv[3]
    output = Path(sys.argv[4]) if len(sys.argv) == 5 else OUTPUT
    ids = {id for id, row in families.read_ledger().items() if row.family == "digit-functions"}
    folders = sorted({f"seq/A{id // 1000:03}" for id in ids})
    entries = sorted((id, text) for id, text in entries_at_head(Path(oeisdata), folders) if id in ids)

    lines, left_out = rows_for(seqcalc, check_native, entries, skip_ids=other_table_ids(OUTPUT))
    write_table(output, lines, stays=lambda row: row["kind"] != "digit")
    print(f"{len(lines):,} sequences, {sum(len(line) for _, line in lines):,} bytes. {len(left_out):,} are left out:")
    by_kind = defaultdict(int)
    for _, line in lines:
        spec = line.split(",")[4]
        by_kind[spec.split()[0]] += 1
    for kind, count in sorted(by_kind.items(), key=lambda item: -item[1]):
        print(f"  {kind}: {count:,}")
    reasons = defaultdict(list)
    for id, why in sorted(left_out.items()):
        reasons[why].append(f"A{id:06}")
    for why, found in sorted(reasons.items(), key=lambda item: -len(item[1]))[:15]:
        sample = " ".join(found[:8]) + (f" ... ({len(found)})" if len(found) > 8 else "")
        print(f"  {why}: {sample}")


if __name__ == "__main__":
    main()
