"""Reads how a sequence is made from others in its OEIS entry, and writes that as src/native/transforms.cpp wants it.

suggestions(text) gives what an entry states as a fact: transforms in words, such as sums(A000203) for "Partial sums of
A000203", and formulas with terms of others, such as "a(n) = A000203(n) - n". The program fit_formula then checks which of
them gives the terms.

The entries are data, and never run as code: each pattern below stands for one transform, and only numbers and A-numbers
are copied.
"""

import re

import oeis_closed_forms
from oeis_formulas import split_lines

WORDS = {"first": 1, "second": 2, "third": 3, "fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8, "1st": 1,
         "2nd": 2, "3rd": 3, "4th": 4, "5th": 5, "6th": 6, "7th": 7, "8th": 8, "bi": 2, "tri": 3, "quadri": 4, "penta": 5}
ORDER = r"(first|second|third|fourth|fifth|sixth|seventh|eighth|[1-8](?:st|nd|rd|th))"
OF = r" (?:of|for) (?:the )?(?:terms of |sequence )?"
A = r"(A\d{6})"


def number(word):
    return WORDS.get(word.lower()) or int(word)


def sections(text, k):
    return [f"every({text},{k},{start})" for start in range(k)]


# (what the line says, what that means). A line has to match as a whole, except for a remark after it.
PATTERNS = [(re.compile(pattern, re.IGNORECASE), meaning) for pattern, meaning in [
    (rf"(?:sequence of )?partial sums{OF}{A}", lambda m: [f"sums({m[1]})"]),
    (rf"partial products{OF}{A}", lambda m: [f"products({m[1]})"]),
    (rf"(?:sequence of )?differences{OF}{A}", lambda m: [f"differences({m[1]},1)"]),
    (rf"{ORDER} differences?{OF}{A}", lambda m: [f"differences({m[2]},{number(m[1])})"]),
    (rf"(?:convolution|convolve)(?: of)? {A} with itself", lambda m: [f"convolution({m[1]},{m[1]})"]),
    (rf"self-convolution{OF}{A}", lambda m: [f"convolution({m[1]},{m[1]})"]),
    (rf"convolution of (?:sequences )?{A} (?:and|with) {A}", lambda m: [f"convolution({m[1]},{m[2]})"]),
    (rf"convolution inverse{OF}{A}", lambda m: [f"inverse_convolution({m[1]})"]),
    (rf"(bi|tri|quadri|penta)section{OF}{A}", lambda m: sections(m[2], number(m[1]))),
    (rf"boustrophedon transform{OF}{A}", lambda m: [f"boustrophedon({m[1]})"]),
    (rf"binomial transform{OF}{A}", lambda m: [f"binomial_transform({m[1]})"]),
    (rf"inverse binomial transform{OF}{A}", lambda m: [f"inverse_binomial_transform({m[1]})"]),
    (rf"second binomial transform{OF}{A}", lambda m: [f"binomial_transform(binomial_transform({m[1]}))"]),
    (rf"positions of (-?\d+)(?:'?s)? in {A}", lambda m: [f"positions({m[2]},{m[1]})"]),
    (rf"(?:numbers|integers) (\w)(?: such that| for which|:) {A}\((\w)\) = (-?\d+)",
     lambda m: [f"positions({m[2]},{m[4]})"] * (m[1] == m[3])),
    (rf"positions of zeros in {A}", lambda m: [f"positions({m[1]},0)"]),
    (rf"positions of ones in {A}", lambda m: [f"positions({m[1]},1)"]),
    (rf"record(?:s|s transform| values)? (?:in|of) {A}", lambda m: [f"records({m[1]})"]),
    (rf"(?:positions of records in|where records occur in|indices of records? (?:values )?(?:in|of)) {A}",
     lambda m: [f"record_positions({m[1]})"]),
    (rf"complement{OF}{A}", lambda m: [f"missing_from({m[1]},{first})" for first in (1, 0)]),
    (rf"inverse (?:permutation )?(?:of|to) (?:the )?(?:permutation )?{A}", lambda m: [f"inverse({m[1]})"]),
]]
REMARK = re.compile(r"(?:\s*[.;,:]|\s+\(|\s+-\s+_|\s*$)")  # where what the line says can end
START = re.compile(r"^(?:a\(n\) (?:=|is|are) (?:the )?)?", re.IGNORECASE)


def is_number(text):
    return re.fullmatch(r"-?\d+", text) is not None


def transforms_in(line):
    line = START.sub("", line.strip(), count=1)
    for pattern, meaning in PATTERNS:
        match = pattern.match(line)
        if match and REMARK.match(line, match.end()):
            return meaning(match)
    return []


def suggestions(text):
    """All transforms and formulas for the sequence that an entry states as a fact. text: the entry in the OEIS format."""
    facts, _, _ = split_lines(text)
    found = {}
    for line in facts:
        found.update(dict.fromkeys(transforms_in(line)))
    formulas = oeis_closed_forms.suggestions(text)
    found.update(dict.fromkeys(formula for formula in formulas if not is_number(formula)))
    return list(found)
