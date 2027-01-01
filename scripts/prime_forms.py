"""Reads names such as "Primes of the form p^2 + q^3 where p and q are primes" and turns them into searches in the language of
src/native/prime_table.cpp, for primes.py. oeis_primes.py reads the simpler names, with one variable or a homogeneous form.

  Primes of the form k!3 + 3^5, where k!3 is ...        values 1 product(j=0,floor((k-1)/3),k-3*j)+3^5
  Primes of the form p^2 + q^3 where p, q are primes    grid p:prime q:prime p^2+q^3
  Primes of the form -x^2 + 3*x*y + 3*y^2               primes; represented -1 3 3
  Primes not of the form p + 2^k, p prime and k >= 0    primes; nogrid p:prime k:0 p+2^k
  Primes of the form floor((7/6)^k)                     different 1 floor((7/6)^k)
  Primes formed by concatenating k with k+1             values 1 concat(k,k+1)

As in oeis_primes.py, a name can give several searches if it leaves something open, and the published terms decide.
"""

import re
from itertools import product

import oeis_numbers
import oeis_primes

LETTERS = r"[a-z](?:(?:, ?and |, ?| and | & | or )[a-z]\b)*"
COUNTS = {**oeis_numbers.SMALL_NUMBERS, **{str(i): i for i in range(1, 13)}}
FUNCTIONS = {**oeis_numbers.FUNCTIONS, "prime": "A000040(", "Prime": "A000040(", "ceiling": "ceiling(", "log": "log(", "round": "round(",
             "abs": "abs(", "exp": "exp(", "binomial": "binomial(", "Fibonacci": "A000045(", "nonprime": "A018252(",
             "composite": "A002808(", "primepi": "A000720(", "totient": "A000010(", "max": "max(", "min": "min("}
LETTER_FUNCTIONS = [  # a letter that the name has to explain
    (r"\bF\(", "A000045(", r"Fibonacci"), (r"\bL\(", "A000032(", r"Lucas"), (r"\bP\(", "A000041(", r"partition"),
    (r"\b[pP]\(", "A000040(", r"\b(?:prime|k-th|n-th|p\(.\) ?=)"), (r"\bT\(", "A000217(", r"triangular"), (r"\bq\(", "A000009(", r"strict|distinct"),
    (r"\bc\(", "A002808(", r"composite"), (r"\br\(", "A018252(", r"nonprime"), (r"\bCatalan\(", "A000108(", ""),
]


def multifactorial(variable, step):
    return f"product(j=0,floor(({variable}-1)/{step}),{variable}-{step}*j)" if step > 1 else f"{variable}!"


def one_variable(text, variable, whole_name):
    """The formula with k in the way that formulas.cpp reads it, or None"""
    constants = {"PI": "pi"}

    def named(value):
        name = "X" + "ABCDEFGH"[len(constants)]
        constants[name] = value
        return f" {name} "
    if re.search(r"[=<>]", text) or len(re.findall(r"!|_", text)) > 6:
        return None
    text = re.sub(r"\bPi\b", " PI ", text)
    if re.search(r"(?<![a-z])e\^|\^e\b", text) and variable != "e":
        text = re.sub(r"(?<![A-Za-z])e(?![A-Za-z])", lambda _: named("exp(1)"), text, count=1)
    text = re.sub(rf"(?<![A-Za-z]){variable}(!+)(\d*)(?![\w!])",
                  lambda m: named(multifactorial("k", int(m[2]) if m[2] else len(m[1]))) if not (m[2] and len(m[1]) > 1) else "?", text)
    text = re.sub(rf"\bR\({variable}\)", lambda _: named("((10^k-1)/9)") if "repunit" in whole_name else "?", text)
    text = re.sub(rf"(?<!\w)!{variable}\b", lambda _: named("A000166(k)") if re.search("subfact|derange|rencontres", whole_name, re.I) else "?", text)
    text = re.sub(rf"\b(?:{variable}-th|{variable}th) prime\b", f"prime({variable})", text)
    for pattern, function, needs in LETTER_FUNCTIONS:
        if re.search(needs, whole_name):
            text = re.sub(pattern, function, text)
    text = re.sub(rf"(?<![A-Za-z]){variable} ?\^ *PI\b", lambda _: named("exp(pi*log(k))"), text)
    return oeis_numbers.formula(text, variable, FUNCTIONS, constants)


# ---- what the rest of a name says about the variables ----

def letters(text):
    return re.findall(r"\b[a-z]\b", re.sub(r"\b(?:and|or)\b|&", " ", text))


def primes_in(rest, used):
    """The variables that are primes"""
    found = set()
    for pattern in (rf"\b({LETTERS}) (?:is |are |being |= |both |all |each |also |any |some |not necessarily |necessarily |a |an |odd |distinct |different |positive )*primes?\b",
                    rf"\bprimes? (?:numbers? )?({LETTERS})\b"):
        for match in re.finditer(pattern, rest):
            found.update(letters(match[1]))
    return {letter for letter in found if letter in used}


def starts(rest, used):
    """{variable: first number}, as far as it is clear"""
    found = {}
    for match in re.finditer(rf"\b({LETTERS})(?: are| is)?(?: both| all)? ?(>=|>) ?(\d+)", rest):
        for letter in letters(match[1]):
            found[letter] = int(match[3]) + (match[2] == ">")
    for match in re.finditer(rf"\b({LETTERS}) ?((?:[<>]=? ?[a-z] ?)*)(>=|>) ?(\d+)", rest):
        found.setdefault(letters(match[2] or match[1])[-1], int(match[4]) + (match[3] == ">"))
    for match in re.finditer(rf"\b(\d+) ?(<=|<) ?([a-z])\b", rest):
        found.setdefault(match[3], int(match[1]) + (match[2] == "<"))
    everywhere = 0 if re.search(r"non-?negative|natural|>= 0", rest) else 1 if re.search(r"positive", rest) else None
    for letter in used:
        if letter not in found and everywhere is not None:
            found[letter] = everywhere
    return found


def relations(rest):
    """{(smaller, larger): strictly} for "p < q" and "i > j >= 0" """
    found = {}
    for match in re.finditer(r"\b[a-z](?: ?[<>]=? ?[a-z]\b)+", rest):
        parts = re.split(r" ?([<>]=?) ?", match[0])
        for a, sign, b in zip(parts[::2], parts[1::2], parts[2::2]):
            found[(a, b) if sign[0] == "<" else (b, a)] = len(sign) == 1
    return found


SEQUENCES = [  # how a variable can only occur in a formula, what its values are then, and what the name has to say
    (r"\bF\({0}\)", "A000045@1", "Fibonacci"), (r"\bprime\({0}\)", "prime", ""), (r"\bT\({0}\)", "A000217@1", "triangular"),
    (r"(?<![\w!]){0}!(?![!\d])", "A000142@1", ""), (r"\bL\({0}\)", "A000032", "Lucas"),
]


def grids(text, rest, name):
    """The parts "p:prime k:1 p+k^2" of a grid"""
    used, sources = sorted(set(re.findall(r"(?<![a-zA-Z])[a-z](?![a-zA-Z])", text))), {}
    if not 1 <= len(used) <= 6:
        return
    for letter in used:
        for pattern, source, needs in SEQUENCES:
            changed = re.sub(pattern.format(letter), letter, text)
            if changed != text and needs in name and len(re.findall(rf"\b{letter}\b", text)) == len(re.findall(pattern.format(letter), text)):
                text, sources[letter] = changed, source
    if re.search(r"(?<![a-zA-Z])[a-z]\(", text):  # a function that isn't known
        return
    formula = oeis_primes.formula(text, used)
    if not formula or re.search(r"/(?!\d+$)", formula) or "/" in formula and not re.fullmatch(r"\(.*\)/\d+", formula):
        return
    known, order, are_prime = starts(rest, used), relations(rest), primes_in(rest, used)
    distinct = bool(re.search(r"(?<!necessarily )(?<!necessarily)\b(?:distinct|different)\b", rest)) and "not necessarily" not in rest
    line = []
    while len(line) < len(used):
        ready = [x for x in used if x not in line and all(a in line or a not in used for a, b in order if b == x)]
        if not ready:
            return
        line.append(ready[0])
    choices = []
    for i, x in enumerate(line):
        before = next((a for a, b in order if b == x and a in used), None)
        after = ("" if before is None else (">" if order[before, x] else ">=") + before)
        if x in sources or x in are_prime:
            first = [sources.get(x, "prime")]
            if x in are_prime and re.search(r"\bodd\b(?: distinct)? primes?", rest):
                first = ["oddprime"]
        elif x in known:
            first = [str(known[x])]
        else:
            first = ["0", "1", "2"]
        choices.append([f"{x}:{one}{after}" for one in first])
    if distinct and not order and len(set(re.sub("[a-z]", "x", "".join(c[0]) ) for c in choices)) == 1:
        choices = [[c + (f">{line[i - 1]}" if i else "") for c in choice] for i, choice in enumerate(choices)]  # only if it is symmetric
        swapped = formula.translate(str.maketrans({line[0]: line[1], line[1]: line[0]})) if len(line) > 1 else formula
        values = dict(zip(used, (3, 5, 11, 7, 13, 17)))
        if oeis_primes.value(swapped, values) != oeis_primes.value(formula, values):
            return
    same = [i for i, choice in enumerate(choices) if len(choice) == 3]
    for picked in product(*choices):
        starts_picked = {picked[i].split(":")[1].split(">")[0] for i in same}
        if len(starts_picked) > 1 and len(same) > 2:
            continue
        yield " ".join(picked) + " " + formula


# ---- kinds of names ----

OF_FORM = re.compile(r"(?:.*: )?(?:Primes|Prime numbers) (?:p |q |n )?(not )?(?:of (?:the )?form|(?:that|which) can be (?:written|expressed|represented) (?:in the form|as)) ?:? ?(?:[a-zA-Z] ?= ?)?(.+)", re.I)


def split_form(text):
    """("x^2 + y^3", " x > 0") for "x^2 + y^3, where x > 0" """
    depth = 0
    for i, letter in enumerate(text):
        depth += (letter in "({[") - (letter in ")}]")
        if depth == 0 and (match := re.match(r",| (?:with|where|for|in which|when|if|such that|and|arising|listed|sorted|in order|generated|\((?:with |where |for |[a-z](?:,| and|>| >|=)|p |i\.e|as well|A\d{6}|or |corr|cf|see))", text[i:])):
            return text[:i], text[i:].lstrip(",").strip()
    return text, ""


def of_form(name):
    match = OF_FORM.fullmatch(name)
    if not match:
        return
    negated = bool(match[1])
    text, rest = split_form(match[2])
    signs = oeis_primes.both_signs(text)
    if len(signs) > 1:
        return
    condition = None
    if found := re.search(r"such that (.+?) (?:is|are)(?: all| both)?(?: also)?(?: a)? primes?\b(?: too)?$", rest):
        condition, rest = found[1], rest[:found.start()]
    elif "such that" in rest or re.search(r"\bwhose\b|\bbut\b|\bexcept\b|\balso\b(?! (?:a )?prime)", rest):
        return
    text = re.sub(r"\bR_([a-z])\b", r"R(\1)", text.replace("[", "(").replace("]", ")")).strip()
    used = sorted(set(re.findall(r"(?<![a-zA-Z_])[a-z](?![a-zA-Z])", text)))
    if "such that" in rest:
        return
    if condition:
        if negated or len(used) != 1:
            return
        parts = [one_variable(part, used[0], name) for part in re.split(r",? and |, ", condition)]
        if not all(parts):
            return
        more = "".join(f"; prime {part}" for part in parts)
    else:
        more = ""
    if len(used) == 2 and not negated and not more and (plain := oeis_primes.formula(text, used)) and (shape := oeis_primes.form(plain, *used)):
        divisor, (a, b, c) = shape if len(shape[1]) == 3 else (0, (0, 0, 0))
        if divisor == 1 and not primes_in(rest, used):
            limited = rest and not rest.startswith("(as well")
            if b * b > 4 * a * c and not limited:
                yield f"primes; represented {a} {b} {c}"
            if min(a, b, c) >= 0:
                for where in (["pos", "nonneg"] if "positive" in rest or "> 0" in rest else ["nonneg", "pos"]):
                    yield f"form {where} 1 {a} {b} {c}"
    if len(used) == 1:
        x = used[0]
        if "consecutive" in rest or "twin" in rest or negated and "prime" in rest:
            return
        if inside := one_variable(text, x, name):
            if negated:
                yield from (f"primes; nogrid {grid}" for grid in grids(text, rest, name))
            elif x in primes_in(rest, used):
                in_p = re.sub(r"(?<![A-Za-z])k(?![A-Za-z(])", "p", inside)
                yield f"primes; prime {in_p}{re.sub(r'(?<![A-Za-z])k(?![A-Za-z(])', 'p', more)}; give {in_p}"
            else:
                known = starts(rest, used).get(x)
                source = "different" if re.search(r"floor|round|ceiling", text) else "values"
                for start in dict.fromkeys([known] if known is not None else [1, 0, 2, 3]):
                    yield f"{source} {start} {inside}{more}"
        return
    if more:
        return
    if match_consecutive := re.search(rf"\b({LETTERS})\b.*?consecutive(?: odd)? primes?", rest):
        order = letters(match_consecutive[1])
        if set(order) == set(used) and not negated:
            replaced = text
            for i, letter in enumerate(order):
                replaced = re.sub(rf"(?<![A-Za-z]){letter}(?![A-Za-z])", f"prime(@{f'+{i}' if i else ''})", replaced)
            if inside := one_variable(replaced.replace("@", "n"), "n", "prime"):
                yield f"values 1 {inside}"
                yield f"values 2 {inside}"
        return
    if "twin prime" in rest:
        if len(used) == 2 and not negated and (inside := oeis_primes.formula(re.sub(rf"\b{used[1]}\b", f"({used[0]}+2)", text), used[:1])):
            in_p = inside.replace(used[0], "p")
            yield f"primes; prime p+2; prime {in_p}; give {in_p}"
        return
    if re.search(r"consecutive|semiprime|composite|palindrom|coprime|squarefree|digit", rest):
        return
    if not negated and primes_in(rest, used) == set(used) and (power := re.fullmatch(r"[a-z]\^2 ?\+ ?[a-z]\^(\d+)", text)) and int(power[1]) % 2:
        # One of the primes is 2, and p^2 + 2^e is only prime for p = 3, because otherwise 3 divides it
        yield f"values 1 if(k=1,{9 + 2 ** int(power[1])},A000040(k)^{power[1]}+4)"
        return
    for grid in grids(text, rest, name):
        yield f"primes; nogrid {grid}" if negated else f"grid {grid}"


NUMBERS = {"triangular": "#*(#+1)/2", "square": "#^2", "odd": "2*#-1", "even": "2*#", "natural": "#", "prime": "A000040(#)",
           "Fibonacci": "A000045(#)", "composite": "A002808(#)", "cube": "#^3", "semiprime": "A001358(#)", "": "#",
           "palindrome": "A002113(#)", "nonprime": "A018252(#)", "positive": "#", "power": None}


def joined(items):
    result = items[0]
    for item in items[1:]:
        result = f"concat({result},{item})"
    return result


def concatenated(name):
    """Primes formed by concatenating k, k and 1 for k >= 1. / Primes formed by concatenation of 3 consecutive triangular numbers."""
    if match := re.fullmatch(r"Primes (?:formed|obtained|which are|that are|from|resulting)(?: by| from)?(?: the| a)? (reverse )?concatenation of (?:exactly )?(\w+) consecutive ?(\w*?)(?: numbers| integers|s)?", name):
        count, pattern = COUNTS.get(match[2], 0), NUMBERS.get(match[3])
        if count < 2 or not pattern:
            return
        places = [f"(k+{i})" if i else "k" for i in range(count)]
        items = [pattern.replace("#", place) for place in (reversed(places) if match[1] else places)]
        for start in (1, 0, 2):
            yield f"values {start} {joined(items)}"
        return
    match = re.fullmatch(r"Primes (?:formed|obtained|which are|that are|from|of the form)(?: by| from)?(?: the| a)? ?(?:concatenating|concatenations? of|concatenation) (.+?)(?:,? (?:for|where) .*)?", name) \
        or re.fullmatch(r"Primes of the form ([^ ]+ followed by .+)", name)
    if not match:
        return
    parts = [part.strip() for part in re.split(r", and |, | and | with | followed by (?:a |an )?", match[1]) if part.strip()]
    used = set(re.findall(r"(?<![A-Za-z])[a-z](?![A-Za-z])", match[1]))
    if len(used) != 1 or len(parts) < 2:
        return
    items = [one_variable(part, next(iter(used)), name) for part in parts]
    if all(items) and not any("prime" in part and "(" not in part for part in parts):
        for start in (1, 0, 2, 3):
            yield f"values {start} {joined(items)}"


POWERS = {**oeis_numbers.POWERS, "4th powers": 4, "5th powers": 5, "6th powers": 6, "7th powers": 7, "8th powers": 8, "9th powers": 9}
SUM = re.compile(r"(?:(?:Primes|Prime numbers) (?:that|which) (?:are|can be (?:written|expressed|represented) as)(?: the| a)? sums? of|Prime sums of|"
                 r"(?:Primes|Prime numbers) (not) the sums? of) (?:exactly )?(\w+) ((?:\w+ )*?)(" + "|".join([*POWERS, "primes"]) + ")", re.I)


CONSECUTIVE_PRIMES = re.compile(r"(?:Primes|Prime numbers) (?:(?:that|which) (?:are|can be (?:written|expressed|represented) as)|equal to|expressible as)"
                                r"(?: the| a)? sums? of (?:exactly )?(\w+) consecutive primes", re.I)
ORDINALS = {"squares": 2, "cubes": 3, "third powers": 3, "fourth powers": 4, "fifth powers": 5, "sixth powers": 6,
            "seventh powers": 7, "eighth powers": 8, "ninth powers": 9, "tenth powers": 10}
POWERS_OF_PRIMES = re.compile(r"(?:Primes|Prime numbers) (?:that|which) (?:are|can be (?:written|expressed|represented) as)(?: the| a)? sums? of (?:the )?"
                              rf"({'|'.join(ORDINALS)}) of (\w+) ?(distinct|different|)(?: \w*)?? primes(?:, not necessarily distinct)?", re.I)


def sums(name):
    """Prime sums of 11 positive 5th powers. / Primes that are the sum of 3 consecutive primes."""
    if match := CONSECUTIVE_PRIMES.fullmatch(name):
        count = int(match[1]) if match[1].isdigit() else COUNTS.get(match[1].lower(), 0)
        if count > 1:  # a difference of sums of the first primes
            yield f"values 1 A007504(k+{count - 1})-if(k=1,0,A007504(k-1))"
        return
    if match := POWERS_OF_PRIMES.fullmatch(name):
        count, sign = COUNTS.get(match[2].lower(), 0), ">" if match[3] else ">="
        if 2 <= count <= 12:
            names = "abcdefghijklm"[:count]
            yield "grid " + " ".join(f"{x}:prime" + (sign + names[i - 1] if i else "") for i, x in enumerate(names)) + " " \
                + "+".join(f"{x}^{ORDINALS[match[1].lower()]}" for x in names)
        return
    match = SUM.fullmatch(name)
    if not match:
        return
    count, words, kind = COUNTS.get(match[2].lower(), 0), match[3].split(), match[4].lower()
    if count < 2 or set(words) - {"positive", "nonzero", "distinct", "consecutive", "different", "nonnegative", "prime", "odd"}:
        return
    power = POWERS.get(kind, 1)
    if "consecutive" in words:
        base = "A000040(k+{0})" if kind == "primes" or "prime" in words else "(k+{0})"
        if "odd" not in words:
            for start in (1, 0, 2):
                yield f"values {start} " + "+".join(base.format(i) + (f"^{power}" if power > 1 else "") for i in range(count))
        return
    if count > 12 or kind == "primes" or "odd" in words:
        return
    distinct = "distinct" in words or "different" in words
    names = "abcdefghijklm"[:count]
    formula = "+".join(f"{x}^{power}" for x in names)
    for first in ["prime"] if "prime" in words else ["0"] if "nonnegative" in words else ["1"] if {"positive", "nonzero"} & set(words) else ["1", "0"]:
        line = " ".join(f"{x}:{first}" + ((">" if distinct else ">=") + names[i - 1] if i else "") for i, x in enumerate(names))
        yield f"primes; nogrid {line} {formula}" if match[1] else f"grid {line} {formula}"


def searches(name):
    name = re.sub(r"\s+", " ", name).strip().rstrip(".").replace("**", "^").replace("==", "=")
    name = re.sub(r" ?\((?:A\d{6})\)| ?\(Cf\. A\d{6}\)|, listed (?:by|in order of) increasing.*| in order of increasing.*| sorted$", "", name)
    return list(dict.fromkeys(search for kind in (of_form, concatenated, sums) for search in kind(name)))
