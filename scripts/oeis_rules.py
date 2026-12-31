"""Reads rules for a(n) in words from OEIS entries, such as "a(n) = a(n-1)/2 if a(n-1) is even, otherwise a(n) = 3*a(n-1)+1"
or "a(n) = smallest prime not yet in the sequence such that ...", and writes them as src/native/formulas.cpp wants them.

suggestions(text) gives all that an entry states as a fact, with the recurrences of oeis_closed_forms.py. English leaves
room for misunderstanding, so where a rule can mean several things, there are several suggestions. The program
fit_formula then keeps only one that gives every known term.

The entries are data, and never run as code: this only knows the words below, and anything else is an Unreadable error.

Trees have a few more kinds than in formula_trees.py:
  ("compare", "<=", a, b)              a condition
  ("least" or "greatest", index, start, condition)
  ("nth", index, start, rank, condition)
  ("ways", tree, [indices], [relations], tree)       see formulas.cpp
  ("max" or "min", index, first, last, tree)
  ("digits", "sum" or "product", index, number, base, tree)
  ("call", "if" or "and" or "or" or "not" or "used" or "count" ..., [trees]), functions of the language
  ("name", "@n")      the n of the term that the rule gives, where the rule itself says n+1, for example
  ("name", "@first")  the offset of the sequence
"""

import re
from fractions import Fraction

import formula_trees
import oeis_closed_forms
from formula_trees import Unreadable, constant, names_in, parts_of, polynomial, replaced, tree_of, value_at, with_parts
from oeis_closed_forms import CONSTANTS, SEQUENCES, TOO_MUCH, definitions_in, in_order, ways_to_read
from oeis_formulas import split_lines

MOST_SUGGESTIONS = 60  # for one sequence
N, THIS_N, FIRST = ("name", "n"), ("name", "@n"), ("name", "@first")
THAT_GCD = ("name", "@gcd")  # "this gcd": the one in that value
THAT = ("name", "@that")  # "that number" in a condition: the value that the condition is about


def number(value):
    return "number", value


def call(name, *arguments):
    return "call", name, list(arguments)


def compare(sign, a, b):
    return "compare", sign, a, b


def both(a, b):
    return b if a is None else a if b is None else call("and", a, b)


def opposite(condition):
    return condition[2][0] if condition[:2] == ("call", "not") else call("not", condition)


def term(index):
    return call("a", index)


def before(tree):
    return "-", tree, number(1)


def after(tree):
    return "+", tree, number(1)


# ---- words for functions and properties ----

# "sum of the digits of" and what comes after it, as the function of a number
NOUNS = [(re.compile(rf"\s*(?:the )?(?:{pattern})\s+(?=\S)", re.IGNORECASE), function) for pattern, function in [
    (r"(?:sum of (?:the |all )?(?:decimal |base[- ]10 )?digits|digit(?:al)?[- ]sum) (?:of|in)", lambda x: call("digitsum", x, number(10))),
    (r"product of (?:the |all )?(?:decimal )?digits (?:of|in)", lambda x: digits("product", x, lambda d: d)),
    (r"product of (?:the |all )?non-?zero (?:decimal )?digits (?:of|in)", lambda x: digits("product", x, lambda d: call("max", d, number(1)))),
    (r"sum of (?:the )?squares of (?:the |its )?(?:decimal )?digits (?:of|in)", lambda x: digits("sum", x, lambda d: ("^", d, number(2)))),
    (r"sum of (?:the )?cubes of (?:the |its )?(?:decimal )?digits (?:of|in)", lambda x: digits("sum", x, lambda d: ("^", d, number(3)))),
    (r"(?:last|final|least significant|rightmost|units?) (?:decimal )?digit (?:of|in)|last decimal digit of", lambda x: ("%", x, number(10))),
    (r"(?:first|leading|initial|most significant|leftmost) (?:decimal )?digit (?:of|in)", lambda x: first_digit(x)),
    (r"(?:largest|greatest|maximum|maximal|highest|biggest) (?:decimal )?digit (?:of|in)", lambda x: extreme_digit(x, "greatest", 9)),
    (r"(?:smallest|least|minimum|minimal|lowest) (?:decimal )?digit (?:of|in)", lambda x: extreme_digit(x, "least", 0)),
    (r"number of (?:distinct|different) (?:decimal )?digits (?:of|in)",
     lambda x: ("sum", "@e", number(0), number(9), has_digit(x, ("name", "@e")))),
    (r"number of (?:decimal )?digits (?:of|in)", lambda x: digits("sum", x, lambda d: number(1))),
    (r"number of (?:1'?s|ones|1[- ]bits|1-digits) in (?:the )?(?:binary|base[- ]2) (?:expansion|representation|form) of|(?:binary|hamming) weight of",
     lambda x: call("digitsum", x, number(2))),
    (r"(?:largest|greatest|highest|biggest) prime (?:factor|divisor) of|(?:largest|greatest) prime (?:that divides|which divides|dividing)", lambda x: call("A006530", x)),
    (r"(?:smallest|least|lowest) prime (?:factor|divisor) of|(?:smallest|least) prime (?:that divides|which divides|dividing)", lambda x: call("A020639", x)),
    (r"number of (?:positive )?divisors of|number of positive integers? (?:that |which )?divid(?:e|es|ing)", lambda x: call("A000005", x)),
    (r"sum of (?:the |all )?(?:positive )?divisors of", lambda x: call("A000203", x)),
    (r"sum of (?:the )?(?:proper divisors|aliquot parts) of", lambda x: ("-", call("A000203", x), x)),
    (r"number of (?:distinct|different) (?:prime (?:factors|divisors) of|primes (?:dividing|that divide|which divide))|number of primes (?:dividing|that divide)",
     lambda x: call("A001221", x)),
    (r"number of prime (?:factors|divisors) \(?(?:counted )?with multiplicity\)? of|number of prime factors of", lambda x: call("A001222", x)),
    (r"sum of (?:the |all )?(?:distinct|different) (?:prime (?:factors|divisors) of|primes (?:dividing|that divide))", lambda x: call("A008472", x)),
    (r"sum of (?:the |all )?prime (?:factors|divisors) of", lambda x: call("A001414", x)),
    (r"(?:reversal|reverse|digit reversal|digits? reversed) of", lambda x: call("A004086", x)),
    (r"number of primes (?:<=|less than or equal to|not exceeding|up to|not greater than)", lambda x: call("A000720", x)),
    (r"number of primes (?:<|less than|below)", lambda x: call("A000720", before(x))),
    (r"(?:next|smallest|least|first) prime (?:number )?(?:after|>|greater than|larger than|exceeding|bigger than|above|that is greater than|which is greater than|following)",
     lambda x: next_with(x, lambda k: call("isprime", k))),
    (r"(?:next|smallest|least|first) prime (?:number )?(?:>=|not less than|greater than or equal to)", lambda x: next_with(x, lambda k: call("isprime", k), 0)),
    (r"(?:previous|largest|greatest) prime (?:number )?(?:before|<|less than|smaller than|below|preceding)", lambda x: next_with(x, lambda k: call("isprime", k), -1)),
    (r"(?:largest|greatest) prime (?:number )?(?:<=|not exceeding|not greater than|less than or equal to|at most)",
     lambda x: ("greatest", "@c", x, call("isprime", ("name", "@c")))),
    (r"(?:largest|greatest) proper divisor of", lambda x: ("/", x, call("A020639", x))),
    (r"remainder (?:of|when dividing)", lambda x: remainder(x)),
    (r"square of", lambda x: ("^", x, number(2))),
    (r"(?:absolute value|absolute difference) of", lambda x: call("abs", x)),
    (r"(?:squarefree kernel|radical|squarefree kernel \(or radical\)) of", lambda x: call("A007947", x)),
    (r"(?:integer part|floor) of", lambda x: call("floor", x)),
    (r"(?:nearest integer to|integer nearest(?: to)?)", lambda x: call("round", x)),
]]


def digits(kind, x, of):
    return "digits", kind, "@d", x, number(10), of(("name", "@d"))


def is_whole(tree):
    """Is it certainly a whole number, for whole numbers in it? Not with a fraction or a root"""
    if tree[0] in ("/", "number") and constant(tree) is not None:
        return constant(tree).denominator == 1
    if tree[0] == "call" and tree[1] in ("floor", "Floor", "ceiling", "round", "a", "gcd"):
        return True
    if tree[0] == "/" or tree[:2] in (("call", "sqrt"), ("call", "log"), ("name", "Pi"), ("name", "e")):
        return False
    return all(map(is_whole, parts_of(tree)))


def rounded(tree, up=False):
    return tree if is_whole(tree) else call("ceiling" if up else "floor", tree)


def has_digit(x, digit):
    return compare(">", digits("sum", x, lambda d: compare("=", d, digit)), number(0))


def extreme_digit(x, kind, start):
    return kind, "@c", number(start), has_digit(x, ("name", "@c"))


def first_digit(x):
    return call("floor", ("/", x, ("^", number(10), before(digits("sum", x, lambda d: number(1))))))


def next_with(x, condition, step=1):
    start = rounded(x, up=step == 0) if step >= 0 else x
    start = start if step == 0 else after(start) if step == 1 else before(start)
    return "greatest" if step < 0 else "least", "@c", start, condition(("name", "@c"))


def remainder(x):
    if x[0] != "/":
        raise Unreadable("the remainder of something else")
    return "%", x[1], x[2]


def is_square(x):
    return compare("=", ("^", call("floor", call("sqrt", x)), number(2)), x)


# What a number can be, after "is" and "a"
PROPERTIES = [(re.compile(rf"\s*(?:{pattern})(?![\w-])", re.IGNORECASE), condition) for pattern, condition in [
    (r"odd (?:prime|and prime)(?: number)?", lambda x: call("and", call("isprime", x), compare(">", x, number(2)))),
    (r"primes?(?: numbers?)?", lambda x: call("isprime", x)),
    (r"composites?(?: numbers?)?", lambda x: call("and", compare(">", x, number(1)), call("not", call("isprime", x)))),
    (r"non-?primes?(?: numbers?)?", lambda x: call("not", call("isprime", x))),
    (r"even(?: numbers?| integers?)?", lambda x: compare("=", ("%", x, number(2)), number(0))),
    (r"odd(?: numbers?| integers?)?", lambda x: compare("=", ("%", x, number(2)), number(1))),
    (r"(?:strictly )?positive(?: integers?| numbers?)?", lambda x: compare(">", x, number(0))),
    (r"non-?negative(?: integers?| numbers?)?", lambda x: compare(">=", x, number(0))),
    (r"negative(?: integers?| numbers?)?", lambda x: compare("<", x, number(0))),
    (r"non-?zero", lambda x: compare("<>", x, number(0))),
    (r"zero", lambda x: compare("=", x, number(0))),
    (r"integers?|integral|whole(?: numbers?)?", lambda x: compare("=", call("floor", x), x)),
    (r"(?:perfect )?squares?(?: numbers?)?", is_square),
    (r"(?:perfect )?cubes?", lambda x: compare("=", ("^", call("floor", call("root", x, number(3))), number(3)), x)),
    (r"square-?free(?: numbers?)?", lambda x: compare("<>", call("A008683", x), number(0))),
    (r"non-?squarefree(?: numbers?)?", lambda x: compare("=", call("A008683", x), number(0))),
    (r"(?:twice|double) (?:a|an odd) primes?", lambda x: call("and", compare("=", ("%", x, number(2)), number(0)), call("isprime", call("floor", ("/", x, number(2)))))),
    (r"(?:the )?product of two (?:distinct|different) primes", lambda x: call("and", compare("=", call("A001222", x), number(2)), compare("=", call("A001221", x), number(2)))),
    (r"semi-?primes?", lambda x: compare("=", call("A001222", x), number(2))),
    (r"prime powers?|powers? of (?:a )?primes?", lambda x: compare("=", call("A001221", x), number(1))),
    (r"palindromes?|palindromic(?: numbers?)?", lambda x: compare("=", call("A004086", x), x)),
    (r"triangular(?: numbers?)?", lambda x: is_square(("+", ("*", number(8), x), number(1)))),
    (r"(?:a )?powers? of (?:2|two)", lambda x: compare("=", call("digitsum", x, number(2)), number(1))),
    (r"Fibonacci(?: numbers?)?", lambda x: call("or", is_square(("+", ("*", number(5), ("^", x, number(2))), number(4))),
                                            is_square(("-", ("*", number(5), ("^", x, number(2))), number(4))))),
]] + [(re.compile(rf"\s*(?:the )?product of (?:exactly )?{word} primes(?! numbers| and)", re.IGNORECASE),
         lambda x, count=count: compare("=", call("A001222", x), number(count)))
        for count, word in enumerate("two three four five six seven eight nine ten".split(), 2)]

EARLIER = r"(?:already|yet|previously|earlier|before(?:hand)?|so far|thus far|until now|elsewhere|again)"
SEEN = (r"(?:present|used|included|occurring|occurred|occurs?|appearing|appeared|appears?|contained|seen|found|listed|"
        r"encountered|visited|chosen|taken|assigned|obtained|there|represented|missing)")
TERMS = (r"(?:(?:the |this |our |any |all |an? |one of the |any of the |previous |earlier |preceding |prior |existing |other "
         r"|first n(?:-1)? )*(?:sequence|list|set|terms?(?: of (?:the |this )?sequence)?|terms? a\([01]\)(?:,.*?a\(n(?:-1)?\))?))")
USED = re.compile(rf"\s*(?:(?:{EARLIER} |been |as )*{SEEN}(?: {EARLIER})*(?: (?:in|among|as|amongst|within) {TERMS})?(?: {EARLIER})*"
                  rf"|(?:{EARLIER} )*(?:in|among|amongst|a member of|an element of|equal to|a term of|a term in|one of) {TERMS}(?: {EARLIER})*"
                  rf"|(?:an? |any )?(?:earlier|previous|prior|preceding) terms?"
                  rf"|(?:{EARLIER} )*a term"
                  rf"|(?:{EARLIER} )*(?:in |among |one of |equal to |a member of )?(?:the (?:terms|numbers|set|values) |set )?(?:in |of )?\(?\{{? *(?:0 *, *)?a\([01]\) *,[^;=]*?a\(n *(?:- *[12])?\) *\}}?\)?"
                  rf")(?![\w-])", re.IGNORECASE)
NEW = re.compile(r"\s*(?:an? )?(?:new(?: term| number)?|novel(?: term| value| number)?|unused|distinct(?: from (?:all |the )?(?:previous|earlier|preceding|prior) terms)?|missing(?: from the sequence)?)(?![\w-])", re.IGNORECASE)
RELATIONS = [(re.compile(rf"\s*(?:{pattern})", re.IGNORECASE), sign) for pattern, sign in [
    (r"(?:is |are )?(?:greater|larger|more|bigger|higher) than or equal to\b|(?:is |are )?(?:at least|not less than|not smaller than)\b", ">="),
    (r"(?:is |are )?(?:less|smaller|fewer|lower) than or equal to\b|(?:is |are )?(?:at most|not more than|not greater than|not larger than|not exceeding)\b|does not exceed\b", "<="),
    (r"(?:is |are )?(?:strictly )?(?:greater|larger|more|bigger|higher) than\b|exceed(?:s|ing)?\b|(?:is )?(?:above|after)\b", ">"),
    (r"(?:is |are )?(?:strictly )?(?:less|smaller|fewer|lower) than\b|(?:is )?below\b", "<"),
    (r"(?:is |are )?(?:not equal to|different from|unequal to)\b|(?:does not|doesn't) equal\b", "<>"),
    (r"(?:is |are )?equal to\b|equals\b", "="),
    (r"<>|/=|!=", "<>"), (r"<=|=<", "<="), (r">=|=>", ">="), (r"<", "<"), (r">", ">"), (r"=", "="),
]]
# After these, no factor of a product can start, even if there is a bracket
STOP = {"if", "then", "else", "otherwise", "and", "or", "when", "where", "with", "for", "is", "are", "in", "that", "such",
        "not", "has", "have", "does", "mod", "xor", "to", "at", "of", "by", "from", "but", "so", "which", "as", "unless",
        "whenever", "iff", "given", "starting", "until", "while", "converted", "written", "read", "exceeds", "divides", "be",
        "whose", "plus", "minus", "times", "equals", "already", "only", "also", "having", "added", "using", "here", "since"}


# ---- expressions ----

class Reader(oeis_closed_forms.Reader):
    """Expressions with words in them, and sums with "+ ... +". It also keeps the names that stand for a number that is
    being looked for, such as k in "least k > a(n-1) such that k+n is prime"."""

    def __init__(self, text):
        super().__init__(text)
        self.candidates = {}  # names that stand for something else
        self.subject = THAT
        self.counter = 0

    def phrase(self, pattern):
        match = re.compile(rf"\s*(?:{pattern})", re.IGNORECASE).match(self.text, self.at)
        if match:
            self.at = match.end()
        return match

    def attempt(self, read, *arguments):
        """What it reads, or None, and then nothing is read"""
        at = self.at
        try:
            found = read(*arguments)
        except (Unreadable, RecursionError):
            found = None
        if found is None:
            self.at = at
        return found

    def new_index(self):
        self.counter += 1
        return f"@{self.counter}"

    def starts_value(self):
        token = self.peek()
        if token.lower() in STOP or (token in ("a", "A", "b", "c") and not self.is_call(token)):
            return False
        return super().starts_value()

    # sums, and what binds even less

    def expression(self):
        signs, terms = ["+"], [self.product()]
        while True:
            token = self.peek()
            if token in ("+", "-"):
                before_sign = self.at
                sign = self.take()
                if self.peek() in ("...", "..") and len(terms) > 1:
                    signs, terms = self.sum_with_dots(signs, terms)
                    continue
                try:
                    value = self.product()
                except Unreadable:
                    self.at = before_sign
                    raise
                signs.append(sign)
                terms.append(value)
            elif self.phrase(r"plus(?: the)?\b"):
                signs.append("+")
                terms.append(self.product())
            elif self.phrase(r"minus(?: the)?\b"):
                signs.append("-")
                terms.append(self.product())
            elif self.tight_mod and self.phrase(r"mod(?:ulo)?\b"):
                terms[-1] = "%", terms[-1], self.product()
            else:
                break
        tree = terms[0] if signs[0] == "+" else ("negative", terms[0])
        for sign, value in zip(signs[1:], terms[1:]):
            tree = sign, tree, value
        while True:
            if self.accept("mod") or self.phrase(r"modulo\b"):
                tree = "%", tree, self.product()
            elif match := re.compile(r"\s*(?:bitwise[- ]|binary )?(X?OR|AND|xor)\b").match(self.text, self.at):
                self.at = match.end()
                tree = call({"XOR": "xor", "xor": "xor", "OR": "bitor", "AND": "bitand"}[match[1]], tree, self.expression_after_bits())
            elif match := self.phrase(r"(?:converted|written|expressed)? ?(?:to|in) base (\w+) (?:from|and read in) base (\w+)"):
                tree = self.in_bases(tree, match[1], match[2], "from" in match[0])
            elif self.phrase(r"\(written in base 10\)"):
                pass
            else:
                return tree

    def expression_after_bits(self):
        tree = self.product()
        while self.peek() in ("+", "-"):
            tree = self.take(), tree, self.product()
        return tree

    @staticmethod
    def in_bases(tree, to, source, is_from):
        source, to = (number(int(name)) if name.isdigit() else ("name", name) for name in (source, to))
        # "a(n) converted to base 6 from base 2": the digits in base 6, read in base 2, or the other way around
        return call("rebase", tree, to, source) if not is_from else call("rebase", tree, source, to)

    def sum_with_dots(self, signs, terms):
        """After f(1) + f(2) +, with ... + f(n) or without an end"""
        self.take()
        last = None
        if self.peek() in ("+", "-"):
            sign = self.take()
            last = self.product()
        else:
            sign = signs[-1]
        given = [t for t in terms]
        for start in range(max(0, len(given) - 4), len(given) - 1):
            alternating = signs[start + 1] != signs[start]
            if any((a != b) != alternating for a, b in zip(signs[start:], signs[start + 1:])):
                continue
            index = self.new_index()
            if (general := series_from(given[start:], index)) is None:
                continue
            count = count_until(general, last, index, given[start])
            if count is None:
                continue
            if alternating:
                general = "*", ("^", ("negative", number(1)), ("name", index)), general
            return signs[:start + 1], terms[:start] + [("sum", index, number(0), count, general)]
        raise Unreadable("a sum with ...")

    def dots(self, tree):
        """The same for a product"""
        at = self.at
        self.take()
        self.accept("*")
        factors = formula_trees.factors_of(tree)
        last = self.attempt(self.power)
        for start in range(max(0, len(factors) - 3), len(factors) - 1):
            index = self.new_index()
            general = series_from(factors[start:], index)
            count = general and count_until(general, last, index, factors[start])
            if count:
                result = "product", index, number(0), count, general
                for factor in reversed(factors[:start]):
                    result = "*", factor, result
                return result
        self.at = at
        raise Unreadable("a product with ...")

    # numbers

    def single(self):
        for pattern, function in NOUNS:
            if match := pattern.match(self.text, self.at):
                at, self.at = self.at, match.end()
                try:
                    in_base = self.phrase(r"(?:the )?base[- ](\d+|n) (?:representation|expansion|digits)? ?(?:of )?(?=\S)")
                    argument = self.argument_in_words()
                    self.phrase(r"(?:when )?(?:written |expressed )?in (?:its )?decimal(?: representation| expansion| notation)?\b|in base 10\b")
                    in_base = in_base or self.phrase(r"(?:when )?(?:written |expressed |represented )?in base (\d+|n)\b")
                    tree = function(argument)
                    if in_base:
                        base = number(int(in_base[1])) if in_base[1].isdigit() else N
                        tree = replaced(tree, number(10), base)
                    return tree
                except Unreadable:
                    self.at = at
        if self.phrase(r"(?:the )?concatenation(?: of)?(?: the)?\b"):
            return self.concatenation()
        if match := self.phrase(r"the (?:(n)-th|n'th) prime\b|the nth prime\b"):
            return call("prime", N)
        if match := self.phrase(r"(?:the )?(?:(n)(?:-?th|'th)|(first|second|third|fourth|fifth))(?= (?:positive |smallest |natural |prime|composite|number|integer|term|missing|unused|positive)[a-z]*)"):
            rank = N if match[1] else number("first second third fourth fifth".split().index(match[2].lower()) + 1)
            return self.ranked(rank)
        if match := self.phrase(r"(?:the )?(?:number|count) of (?:(?:the )?(?:numbers?|integers?|indices|indexes|k's|values?(?: of)?|k values|solutions) )?\(?(?=([ijkm])\b(?! *\())"):
            return self.count_of(match[1])
        if self.phrase(r"(?:the )?number of (?:positive )?(?:integers|numbers) (?=(?:which are |that are )?(?:<|less than|not exceeding|up to))"):
            return self.count_up_to()
        if (found := self.attempt(self.kind_among_terms)) is not None:
            return found
        if match := self.phrase(r"(?:the )?number of times (?:that )?(?=\S)"):
            return self.times_seen()
        if self.phrase(r"(?:the )?(?:total )?number of (?:(?:earlier|previous|preceding|prior|existing) )?(?:occurrences|appearances) of\b"):
            value = self.argument_in_words()
            self.phrase(rf"(?:{EARLIER} |in |among |{TERMS})*")
            return call("count", value)
        if match := self.phrase(r"(?:the )?(number|sum|product|largest|greatest|smallest|maximum|minimum) of (?:all |the |those )*(?:(?:earlier|previous|preceding|prior|existing) )?"
                                r"(?:terms?|elements|values?|a\(([a-z])\)'?s?(?=[ ,]))"):
            return self.over_terms(match[1].lower(), match[2])
        if self.phrase(r"(?:that|this|the) (?:gcd|GCD|greatest common divisor)\b(?! ?\(| of)"):
            return THAT_GCD
        if self.phrase(r"(?:that|this|the|such a?) (?:number|value|result|sum|difference|term|quotient)\b|that\b|this\b"):
            return self.subject
        if self.phrase(r"the (?=[a-z(]\S)"):
            return self.single()
        if self.peek() in ("max", "min", "Max", "Min", "MAX", "MIN", "maximum", "minimum"):
            return self.extreme(self.take()[:3].lower())
        if self.peek() in ("gcd", "GCD", "lcm", "LCM", "hcf") and re.match(r"\s*\{", self.text[TOKEN_END(self):]):
            name = self.take().lower()
            self.take()
            arguments = [self.expression()]
            while self.accept(","):
                arguments.append(self.expression())
            self.expect("}")
            return call(name, *arguments)
        token = self.peek()
        if token in self.candidates and not self.is_call(token):
            self.take()
            return self.candidates[token]
        if token.isalpha() and len(token) > 1 and not self.is_call(token) and token not in CONSTANTS and token.lower() in STOP | {"the", "a"}:
            raise Unreadable(f"the word {token}")
        if len(token) > 2 and token.isalpha() and token.islower() and not self.is_call(token) and token not in KNOWN_WORDS:
            raise Unreadable(f"the word {token}")
        tree = super().single()
        if tree[0] == "number" and (match := re.compile(r"(?:-th|th|st|nd|rd)\b").match(self.text, self.at)):
            raise Unreadable("an ordinal number")
        if (match := self.phrase(r"-?(?:st|nd|rd|th|'th) (prime|composite(?: number)?|nonprime|triangular number|Fibonacci number|square|squarefree number)\b")):
            name = match[1].lower().split()[0]
            return call({"prime": "A000040", "composite": "A002808", "nonprime": "A018252", "triangular": "A000217",
                         "fibonacci": "Fibonacci", "square": "A000290", "squarefree": "A005117"}[name], tree)
        return tree

    def count_up_to(self):
        """number of positive integers <= n that are coprime to a(n-1)"""
        self.phrase(r"(?:which|that) are\b")
        sign = self.relation() if not self.phrase(r"up to\b") else "<="
        last = self.expression()
        index = self.new_index()
        subject, self.subject = self.subject, ("name", index)
        condition = self.conditions_after()
        self.subject = subject
        if sign not in ("<", "<=") or condition is None:
            raise Unreadable("the number of what?")
        return "sum", index, number(1), last if sign == "<=" else before(last), condition

    def kind_among_terms(self):
        """number of primes among the terms a(1), ..., a(n-1), or in the sequence so far"""
        if not self.phrase(r"(?:the )?(?:total )?number of (?:the )?"):
            raise Unreadable("no number")
        index = self.new_index()
        value = term(("name", index))
        condition = None
        while (more := self.attempt(self.property_in_words, value)) is not None:
            condition = both(condition, more)
        if condition is None:
            raise Unreadable("no property")
        self.phrase(r"(?:terms?|values?|numbers?|elements?)\b")
        if not self.phrase(rf"(?:{EARLIER} |,)*(?:(?:among|in|of|from among|to occur in|occurring in|appearing in) {TERMS}[ ,]*(?:\{{?a\([01]\)[^a]*(?:a\([23]\)[^a]*)*(?:\.\.\.?,? ?|through |to )a\(n(?: ?- ?1)?\)\}}?)?(?: {EARLIER})*|{EARLIER})"):
            raise Unreadable("among what?")
        return "sum", index, FIRST, before(THIS_N), condition

    def count_of(self, letter):
        """number of k with 1 <= k <= n-1 such that a(k) = a(n-k)"""
        index = self.new_index()
        kept, subject = dict(self.candidates), self.subject
        self.candidates[letter] = self.subject = "name", index
        try:
            self.phrase(letter)
            at = self.at
            self.at -= 1
            condition = self.attempt(self.condition)  # k < n
            if condition is None:
                self.at = at
            condition = both(condition, self.conditions_after())
        finally:
            self.candidates, self.subject = kept, subject
        if condition is None:
            raise Unreadable("the number of what?")
        return "sum", index, FIRST, before(THIS_N), condition

    def ranked(self, rank):
        """The n-th integer from among those positive integers which are coprime to a(n-1)"""
        tree = self.searched(rank)
        if tree[0] != "nth":
            raise Unreadable("a rank")
        return tree

    def argument_in_words(self):
        """(x), a(n-1), or a sum such as n + a(n-1), if nothing else can be meant"""
        tree = self.product()
        at = self.at
        if tree[0] in ("name", "number", "call", "*", "/", "^") and self.peek() in ("+", "-") and self.both_ways:
            return self.attempt(lambda: self.more_of_a_sum(tree)) or tree
        self.at = at
        return tree

    tight_mod = False  # is 7 - n mod 8 the same as 7 - (n mod 8)?
    both_ways = False  # does "sum of digits of n + 1" mean that of n + 1?

    def more_of_a_sum(self, tree):
        while self.peek() in ("+", "-"):
            tree = self.take(), tree, self.product()
        return tree

    def concatenation(self):
        parts = [self.in_concatenation()]
        while self.phrase(r",? *(?:and|with|,)(?: the| of)?\b|,"):
            parts.append(self.in_concatenation())
        if len(parts) < 2:
            raise Unreadable("a concatenation of one thing")
        tree = parts[0]
        for part in parts[1:]:
            tree = call("concat", tree, part)
        return tree

    def in_concatenation(self):
        return self.product()

    def times_seen(self):
        value = self.product()
        if not self.phrase(r"(?:has |have |had )?(?:already |previously |so far |been )*(?:appears?|appeared|occurs?|occurred|seen|appearing|occurring|been used|used)\b"
                           rf"(?: {EARLIER}| in {TERMS}| among {TERMS})*"):
            raise Unreadable("the number of times")
        return call("count", value)

    def over_terms(self, what, letter):
        """The number or sum of the earlier terms with a property"""
        index = self.new_index()
        value = term(("name", index))
        self.phrase(r"(?:,? *(?:from )?among (?:the )?(?:first \(?n(?: *- *1)?\)? )?(?:terms)?(?: a\([01]\) (?:through|to) a\(n(?: *- *1)?\))?(?: of (?:the |this )?sequence)?,?)")
        if letter is None and (match := self.phrase(r",? *a\(([a-z])\),?")):
            letter = match[1]
        kept, subject = dict(self.candidates), self.subject
        if letter:
            self.candidates[letter] = ("name", index)
        self.subject = value
        self.phrase(r"(?:in|of) (?:the|this) sequence\b(?: so far)?")
        condition = self.conditions_after()
        self.candidates, self.subject = kept, subject
        if condition is None and what == "number":
            return "-", THIS_N, FIRST
        if what in ("largest", "greatest", "maximum", "smallest", "minimum"):
            if condition is not None:
                raise Unreadable("the largest of some terms")
            return "max" if what[0] in "lgm" and what != "minimum" else "min", index, FIRST, before(THIS_N), value
        if what == "number":
            return "sum", index, FIRST, before(THIS_N), condition
        neutral = number(0 if what == "sum" else 1)
        return what, index, FIRST, before(THIS_N), value if condition is None else call("if", condition, value, neutral)

    def extreme(self, what):
        if self.accept("_"):
            self.at -= 1
            tree = self.large_operator("sum")  # with the same bounds as a sum
            if tree[2] is None or tree[3] in (None, "divisors", "primes"):
                raise Unreadable("the largest of infinitely many numbers")
            return what, *tree[1:]
        close = {"(": ")", "{": "}"}.get(self.take())
        if not close:
            raise Unreadable("the largest of what?")
        arguments = [self.expression()]
        while self.accept(","):
            arguments.append(self.expression())
        if self.accept("|") or self.accept(":") or self.accept(";"):
            # max{ 5*a(k) + a(n-k) | 1 <= k <= n/2 }
            first = self.expression()
            signs = [self.relation()]
            letter = self.take()
            signs.append(self.relation())
            last = self.expression()
            self.expect(close)
            if signs[0] not in ("<", "<=") or signs[1] not in ("<", "<=") or not letter.isalpha():
                raise Unreadable("bounds of max")
            first = after(first) if signs[0] == "<" else first
            last = before(last) if signs[1] == "<" else call("floor", last)
            return what, letter, first, last, arguments[0]
        self.expect(close)
        tree = arguments[0]
        for argument in arguments[1:]:
            tree = call(what, tree, argument)
        return tree

    def large_operator(self, kind, long=False):
        """Also a condition for the index, as in Sum_{k=1..n-1, gcd(n,k)=1} or Sum_{d|n, d<n}, and sum(f(k), k=0..n)"""
        at = self.at
        if match := re.compile(r"\s*_?\{([^{}]*)\}").match(self.text, at):
            order = self.inside(match[1])
            if (bounds := order.attempt(order.bounds_as_order)) is not None:
                index, first, last = bounds
                condition = None
                if order.phrase(","):
                    order.candidates.pop(index, None)
                    condition = order.condition()
                if order.text[order.at:].strip():
                    raise Unreadable("bounds of a sum")
                self.at = match.end()
                kept = dict(self.candidates)
                self.candidates.pop(index, None)
                tree = self.term()
                self.candidates = kept
                if condition:
                    tree = call("if", condition, tree, number(0 if kind == "sum" else 1))
                return kind, index, first, last, tree
        if match := re.compile(r"\s*_?\{\s*([a-z])\s*(=|\|)([^{}]*?),\s*([^{}]*?[<>=|][^{}]*)\}").match(self.text, at):
            before_condition = f"_{{{match[1]}{match[2]}{match[3]}}}"
            if match[4][:1] != match[1] or not re.match(r"[a-z]\s*=", match[4]):
                inner = self.inside(f"{before_condition} 1")
                kept = dict(self.candidates)
                self.candidates.pop(match[1], None)
                condition = self.inside_condition(match[4])
                self.at = match.end()
                tree = self.term()
                self.candidates = kept
                bounds = inner.large_operator(kind)
                return (*bounds[:-1], call("if", condition, tree, number(0 if kind == "sum" else 1)))
        return super().large_operator(kind, long)

    def bounds_as_order(self):
        """0 <= k < n, or k < n: the index, the first and the last"""
        chain, signs = [self.expression()], []
        while (sign := self.attempt(self.relation)) is not None:
            signs.append(sign)
            chain.append(self.expression())
        if not signs or not set(signs) <= {"<", "<="}:
            raise Unreadable("no order")
        if len(chain) > 3:
            raise Unreadable("two indices")
        if len(chain) == 2:
            chain, signs = [FIRST, *chain], ["<=", *signs]
        first, index, last = chain
        if index[0] != "name" or len(index[1]) != 1 or index == N:
            raise Unreadable("no order")
        return index[1], after(first) if signs[0] == "<" else first, before(last) if signs[1] == "<" else last

    def inside(self, text):
        reader = type(self)(text)
        reader.candidates, reader.subject, reader.counter = dict(self.candidates), self.subject, self.counter + 50
        return reader

    def inside_condition(self, text):
        reader = self.inside(text)
        condition = reader.condition()
        if reader.text[reader.at:].strip():
            raise Unreadable("a condition of a sum")
        return condition

    # ---- conditions ----

    def relation(self):
        self.phrase(r"(?:is|are|be)\b(?=\s*[<>=/!])")
        for pattern, sign in RELATIONS:
            if match := pattern.match(self.text, self.at):
                self.at = match.end()
                return sign
        raise Unreadable("no relation")

    def condition(self):
        """c or d, where "and" binds more tightly"""
        tree = self.conditions_with_and()
        while self.phrase(r",? *(?:or|and/or)\b(?: else| if| when)?"):
            tree = call("or", tree, self.conditions_with_and())
        return tree

    def conditions_with_and(self):
        tree = self.one_condition()
        while True:
            at = self.at
            if not self.phrase(r",? *(?:and|but|while)(?: also| if| when| is| that| such that| which| so that| yet)*\b|,(?= *(?:not|nor|is|and) )"):
                return tree
            if self.phrase(r"(?:in that case|then|a\( *n *(?:[-+] *\d+ *)?\) *=)"):
                self.at = at
                return tree
            more = None if self.phrase(r"a\( *\d+ *\) *=") else self.attempt(self.one_condition)
            if more is None:
                self.at = at
                return tree
            tree = both(tree, more)

    def one_condition(self):
        if self.peek() == "(":  # a condition in brackets, if it isn't an expression
            def in_brackets():
                self.take()
                found = self.condition()
                self.expect(")")
                if self.peek() in ("+", "-", "*", "/", "^", "=", "<", ">", "<=", ">=", "is", "mod"):
                    raise Unreadable("an expression")
                return found
            if (found := self.attempt(in_brackets)) is not None:
                return found
        for read in (self.about_both, self.about_one, self.about_the_subject):
            if (found := self.attempt(read)) is not None:
                return found
        raise Unreadable("a condition")

    def about_both(self):  # "both n and a(n-1) are prime", "n and a(n-1) are coprime", "gcd" without the word
        word = self.phrase(r"(both|neither|either)\b")
        first = self.expression()
        joined = self.phrase(r"(and|or|nor)\b")
        if not joined:
            raise Unreadable("only one thing")
        second = self.expression()
        if self.phrase(r"(?:are|is) (?:relatively prime|coprime|co-prime)(?: to each other)?\b"):
            return compare("=", call("gcd", first, second), number(1))
        if self.phrase(r"(?:are not|aren't) (?:relatively prime|coprime|co-prime)\b"):
            return compare(">", call("gcd", first, second), number(1))
        if self.phrase(r"(?:are of|have) (?:the )?(same|opposite|different) parity\b"):
            raise Unreadable("parity")
        at = self.at
        one = self.predicate(first)
        self.at = at
        two = self.predicate(second)
        kind = word[1].lower() if word else ""
        if kind == "neither":
            return call("and", opposite(one), opposite(two))
        return call("or" if joined[1].lower() == "or" else "and", one, two)

    def about_one(self):
        value = self.expression()
        found = self.predicate(value)
        self.subject_of_last = value
        return found

    subject_of_last = None

    def about_the_subject(self):  # "if positive and not already in the sequence"
        self.phrase(r"(?:it|which|that)\b(?! number| value)")
        subject = self.subject_of_last if self.subject == THAT and self.subject_of_last is not None else self.subject
        return self.predicate(subject)

    def predicate(self, value):
        """What is said about a value"""
        negative = bool(self.phrase(r"(?:has|have|had|is|are|was|were|does|do|did|be|will|would|must|can)?(?: (?:itself|also|already|yet|still|now))* *(?:not|n't|never)\b|(?:isn't|aren't|hasn't|haven't|doesn't|wasn't)\b"))
        found = self.positive_predicate(value)
        return opposite(found) if negative else found

    def positive_predicate(self, value):
        at = self.at
        if (found := self.attempt(self.in_ways, value)) is not None:
            return found
        self.at = at
        if (sign := self.attempt(self.relation)) is not None:
            found = self.attempt(self.relation_after, value, sign)
            if found is not None:
                return found
            self.at = at
        self.phrase(r"(?:is|are|was|were|be|being|has|have|had|will be|must be|does|do)\b")
        negative = bool(self.phrase(r"(?:not|never)\b"))
        found = self.property_of(value)
        return opposite(found) if negative else found

    def in_ways(self, value):
        """equal to a(i)*a(j) for 1 <= i < j <= n, or "of the form a(i)*a(j) + 1" """
        self.phrase(r"(?:is |be |are )?(?:(?:not )?(?:equal to|of the form|expressible as|representable as|a sum|a product|=)|equals)?(?: the)?(?= |a|\()")
        kept = dict(self.candidates)
        values = [self.expression()]
        while self.phrase(r",? *or\b|,(?= *a\()"):
            values.append(self.expression())
        indices, relations = self.order_of_indices()
        if len(indices) < 2 and not any(uses(tree, name) for tree in values for name in indices):
            raise Unreadable("no indices")
        self.candidates = kept
        found = None
        for tree in values:
            more = compare(">", ("ways", value, indices, relations, tree), number(0))
            found = more if found is None else call("or", found, more)
        return found

    def order_of_indices(self):
        """After a formula with i and j: "for any 1 <= i < j <= n", as (["i", "j"], ["<"])"""
        if not self.phrase(r",? *\(?(?:for|with|where)(?: (?:all|any|some|every|each))?\b"):
            raise Unreadable("no order")
        indices, relations = [], []
        while True:
            chain = [self.sum_only()]
            signs = []
            while (sign := self.attempt(self.relation)) is not None:
                signs.append(sign)
                chain.append(self.sum_only())
            if len(chain) < 2 or not set(signs) <= {"<", "<="}:
                raise Unreadable("no order")
            names = [(i, tree[1]) for i, tree in enumerate(chain) if tree[0] == "name" and tree[1] in "ijkmpqrs"]
            if not names or [i for i, _ in names] != list(range(names[0][0], names[-1][0] + 1)):
                raise Unreadable("no order")
            for position, (i, name) in enumerate(names):
                if indices:
                    relations.append(signs[i - 1] if position else ":")
                indices.append(name)
            if not self.phrase(r",? *(?:and )?(?=(?:\d *<=? *)?[ijkmpqrs] *<)"):
                self.phrase(r"\)")
                return indices, relations

    def sum_only(self):
        """A bound, such as n-1 or an index with that name in the entry"""
        return self.expression()

    def relation_after(self, value, sign):
        if sign in ("=", "<>") and (found := self.attempt(self.property_in_words, value)) is not None:
            return found if sign == "=" else opposite(found)
        right = self.expression()
        found = compare(sign, value, right)
        while (sign := self.attempt(self.relation)) is not None:  # 0 < k <= n
            more = self.expression()
            found = both(found, compare(sign, right, more))
            right = more
        return found

    def property_in_words(self, value):  # "= prime", "= a semiprime"
        self.phrase(r"(?:an? |the )+")
        for pattern, condition in PROPERTIES:
            if match := pattern.match(self.text, self.at):
                self.at = match.end()
                return condition(value)
        raise Unreadable("no property")

    def property_of(self, value):
        if match := USED.match(self.text, self.at):
            self.at = match.end()
            found = call("used", value)
            return opposite(found) if "missing" in match[0].lower() else found
        if match := NEW.match(self.text, self.at):
            self.at = match.end()
            return opposite(call("used", value))
        self.phrase(r"(?:itself |also |both |already |always |either |an? |the |some )+")
        if match := NEW.match(self.text, self.at):
            self.at = match.end()
            return opposite(call("used", value))
        if self.phrase(r"(?:relatively prime|coprime|co-prime) (?:to|with)\b"):
            return self.for_each(lambda other: compare("=", call("gcd", value, other), number(1)))
        if self.phrase(r"(?:not |non-?)?(?:shar(?:es?|ing)|ha(?:s|ve|ving)|with)? ?(?:an?|at least one|any|some)? ?(?:common |non-?trivial |prime )*(?:factors?|divisors?) (?:in common )?(?:>|greater than|larger than)? ?1? ?(?:with|to)\b"):
            return self.for_each(lambda other: compare(">", call("gcd", value, other), number(1)))
        if self.phrase(r"(?:a )?(?:non-?trivial |proper )?(?:(?:multiple|multiples) of|divisible by)\b"):
            return self.for_each(lambda other: compare("=", ("%", value, other), number(0)))
        if self.phrase(r"(?:a )?(?:proper |non-?trivial )?(?:divisors?|factors?) of\b|divides?\b|dividing\b"):
            return self.for_each(lambda other: compare("=", ("%", other, value), number(0)))
        if self.phrase(r"congruent to\b"):
            rest = self.expression()
            if rest[0] == "%":  # 3 mod 4, read as one
                return compare("=", ("%", ("-", value, rest[1]), rest[2]), number(0))
            self.phrase(r"\(")
            if not self.phrase(r"mod(?:ulo)?\b"):
                raise Unreadable("congruent to what?")
            modulus = self.product()
            self.phrase(r"\)")
            return compare("=", ("%", ("-", value, rest), modulus), number(0))
        for pattern, condition in PROPERTIES:
            if match := pattern.match(self.text, self.at):
                self.at = match.end()
                return condition(value)
        raise Unreadable("a property")

    def for_each(self, condition):
        """For one number, or for each of the earlier terms"""
        if self.phrase(rf"(?:(?:any|all|each|every)(?: of)? )?(?:the )?(?:(?:earlier|previous|preceding|prior|existing|other) )+(?:terms?|members?|elements?)(?: of the sequence)?(?: {EARLIER})?"):
            index = self.new_index()
            bad = opposite(condition(term(("name", index))))
            return compare("=", ("sum", index, FIRST, before(THIS_N), bad), number(0))
        self.phrase(r"(?:both|either)\b")
        found = condition(self.expression())
        while (more := self.attempt(self.one_more, condition)) is not None:
            found = both(found, more)
        return found

    def one_more(self, condition):  # "coprime to n and a(n-1)"
        if not self.phrase(r",? *(?:and|to|by)(?: to| by| with)*\b"):
            raise Unreadable("no more")
        value = self.expression()
        if self.phrase(r"(?:is|are|has|does|=|<|>)"):
            raise Unreadable("a new condition")
        return condition(value)

    def conditions_after(self):
        """Conditions such as "that are prime" or "such that ...", one after the other. None if there are none."""
        found = None
        while True:
            at = self.at
            opened = self.phrase(r"[,;]?\s*(\(?)(?:(?:and|but|which|that|who|whose|such that|so that|for which|so|such|with|having|where(?!\s+[a-zA-Z]\w*(?:\( ?\w ?\))?\s*(?:=|(?:is|denotes|are)\b))|with the property that|satisfying|subject to|it|in such a way that)(?![\w'(])[,\s]*)*")
            more = None if self.phrase(r"a\( *\d+ *\) *=") else self.attempt(self.condition)
            if more is None:
                self.at = at
                return found
            if opened and opened[1]:
                self.phrase(r"\)(?=[\s,.;)]|$)")
            found = both(found, more)

    # ---- the smallest number such that ... ----

    def searched(self, rank=None):
        """After "smallest" or "largest": the tree, for a value on its own. With a rank, after "n-th" instead"""
        match = re.match("(first)", "first") if rank else self.phrase(r"(?:is |to be )?(?:the |an? )?(least|smallest|minimal|minimum|lowest|next|first|earliest|largest|greatest|biggest|highest|maximal|closest)(?: possible)?\b")
        if not match:
            raise Unreadable("no search")
        up = match[1].lower() not in ("largest", "greatest", "biggest", "highest", "maximal")
        index = self.new_index()
        candidate = "name", index
        conditions, start, factor = None, None, None
        while True:
            if self.phrase(r"(?:possible|such|suitable|available|remaining|value|k-value|index|nontrivial|non-trivial|natural|decimal|whole|legal)\b"):
                continue
            if match := NEW.match(self.text, self.at):
                self.at = match.end()
                conditions = both(conditions, opposite(call("used", candidate)))
                continue
            if self.phrase(r"non-?negative\b"):
                start = number(0)
                continue
            if self.phrase(r"positive\b"):
                continue
            if self.phrase(rf"(?:un(?:used|visited)|not (?:already |yet )?used)\b"):
                conditions = both(conditions, opposite(call("used", candidate)))
                continue
            break
        named = False
        while True:
            if rank and named and self.phrase(r"(?:from )?(?:among|amongst|of) (?:the |those |all )*"):
                continue
            if self.phrase(r"(?:positive |natural |whole )?(?:integers?|numbers?|terms?|values?)(?: of)?\b"):
                named = True
                continue
            if match := self.phrase(r"(?:multiples?) of\b"):
                factor, named = self.product(), True
                continue
            if self.phrase(r"(?:proper )?divisor of\b"):
                conditions, named = both(conditions, compare("=", ("%", self.argument_in_words(), candidate), number(0))), True
                continue
            before_property = self.at
            for pattern, condition in PROPERTIES:
                if match := pattern.match(self.text, self.at):
                    self.at, named = match.end(), True
                    conditions = both(conditions, condition(candidate))
                    break
            if self.at == before_property:
                break
        kept, subject = dict(self.candidates), self.subject
        if match := self.phrase(r"([b-zA-Z])(?=\s*[,;><=]|\s+[a-z]{2}|\s*\(|\s*$|\s+a\()(?! *\()"):
            self.candidates[match[1]] = candidate
            named = True
        if not named and conditions is None:
            raise Unreadable("the smallest what?")
        self.candidates["@term"] = candidate
        self.subject = candidate
        more = self.conditions_after()
        self.candidates, self.subject = kept, subject
        value = candidate if factor is None else ("*", factor, candidate)
        conditions = both(conditions, more)
        if conditions is None:
            raise Unreadable("a search without a condition")
        if factor is not None:
            conditions = replaced(conditions, candidate, value)
        return self.search_from(up, index, start, conditions, factor, rank)

    @staticmethod
    def search_from(up, index, start, conditions, factor, rank=None):
        """Takes a bound such as k > a(n-1) out of the conditions, because the search can start there"""
        candidate = "name", index
        parts = conjunction(conditions)
        for part in parts:
            if start is not None and start != number(0) or factor is not None:
                break
            if part[0] == "compare" and candidate in part[2:] and not uses(part[3] if part[2] == candidate else part[2], index):
                sign, other = (part[1], part[3]) if part[2] == candidate else ({"<": ">", ">": "<", "<=": ">=", ">=": "<="}.get(part[1], part[1]), part[2])
                if up and sign in (">", ">="):
                    start = after(rounded(other)) if sign == ">" else rounded(other, up=True)
                elif not up and sign in ("<", "<="):
                    start = before(rounded(other, up=True)) if sign == "<" else rounded(other)
                else:
                    continue
                parts.remove(part)
                break
        if start is None and not up:  # the largest that divides x is at most x
            divided = [part[2][1] for part in parts if part[0] == "compare" and part[1] == "=" and part[2][0] == "%"
                       and part[2][2] == candidate and part[3] == number(0) and not uses(part[2][1], index)]
            start = divided[0] if divided else None
        if start is None:
            if not up:
                raise Unreadable("the largest without a bound")
            start = number(1)
        if not up and factor is not None:
            raise Unreadable("the largest multiple")
        condition = None
        # what is quick to find out comes first
        for part in sorted(parts, key=lambda part: (part != opposite(call("used", candidate)), size(part))):
            condition = both(condition, part) if condition is not None else part
        if condition is None:
            condition = compare("=", number(0), number(0))
        if rank:
            return "nth", index, start, rank, nested(condition)
        tree = "least" if up else "greatest", index, start, nested(condition)
        return tree if factor is None else ("*", factor, tree)

    # ---- rules ----

    def value(self):
        """After "a(n) =": an expression, or a number to look for"""
        self.phrase(r"(?:we have|let|set|take|define|the value of|to|simply|just)\b")
        if self.phrase(r"if\b"):
            condition = self.condition()
            self.phrase(r"[\s,]*(?:then)?\b")
            yes = self.value()
            if not self.phrase(r"[\s,;]*(?:else|otherwise)\b[\s,]*"):
                raise Unreadable("no else")
            return call("if", condition, yes, self.value())
        # "largest prime divisor of x + y" is a function, and "smallest prime > x such that ..." a search: the longer one
        start = self.at
        in_nouns = any(pattern.match(self.text, start) for pattern, _ in NOUNS)
        searched = self.attempt(self.searched)
        end = self.at
        if searched is None or not in_nouns:
            return searched or self.expression()
        self.at = start
        expression = self.attempt(self.expression)
        if expression is None or self.at < end:
            self.at = end
            return searched
        return expression

    def whole_value(self):
        """The same, if nothing follows that could change it"""
        found = self.value()
        if not HARMLESS_REST.match(self.text, self.at):
            raise Unreadable(f"what comes after it: {self.text[self.at:self.at + 20]}")
        return found

    def left_side(self):
        """a(n+1) = and so on: how much is added to n. None if there is no such thing here"""
        match = self.phrase(r"(?:(?:then|we have|let|set|define|by setting|and)\s+)*a\( *n *(?:([-+]) *(\d{1,3}) *)?\)\s*(?::=|=(?!=)|is(?: the| equal to)?(?= )|equals|to(?= ))")
        if not match:
            return None
        if self.shift is not None and self.shift != int((match[1] or "+") + (match[2] or "0")):
            raise Unreadable("two different left sides")
        self.shift = int((match[1] or "+") + (match[2] or "0"))
        return self.shift

    shift = None
    has_otherwise = False

    def rule(self):
        """All cases of a rule, as one tree"""
        cases = []
        while len(cases) < 6:
            at = self.at
            if cases:
                self.phrase(r",? *where\b[^.;]*[.;](?=\s*(?:otherwise|else|if)\b)")
                self.phrase(r"[\s,;.:)]*(?:(?:and|or|but|while|whereas|also)\b[\s,:]*)?")
            case = self.attempt(self.one_case, bool(cases))
            if case is None:
                self.at = at
                break
            if case != "nothing":
                cases.append(case)
            if case != "nothing" and case[0] is None:
                break
        if not cases:
            raise Unreadable("no rule")
        if not HARMLESS_REST.match(self.text, self.at):
            raise Unreadable(f"what comes after it: {self.text[self.at:self.at + 20]}")
        if len(cases) == 1 and self.has_otherwise:
            raise Unreadable("only the last case")
        condition, tree = cases[-1]
        if condition is not None and len(cases) == 1 and not is_about_place(condition):
            raise Unreadable("only one case")
        if condition is not None and len(cases) > 1 and not (len(cases) == 2 and are_opposite(cases[0][0], condition)):
            tree = call("if", condition, tree, NOTHING)  # if there are more cases, this is an error and not a wrong term
        for condition, value in reversed(cases[:-1]):
            if condition is None:
                raise Unreadable("two rules without conditions")
            tree = call("if", condition, value, tree)
        return tree

    def one_case(self, later):
        """(condition or None, value)"""
        if self.phrase(r"(?:otherwise|else(?! if)|or else|in all other cases|in any other case|if not|in the other case|if (?:this|that|it) is not (?:the case|possible|so)|if no such \w+ exists)\b[\s,:]*(?:then\b)?"):
            if self.phrase(r"(?=(?:if|when)\b)"):
                return self.one_case(later)
            self.left_side()
            self.has_otherwise = True
            return self.with_condition(self.value())
        self.phrase(r"else\b")
        if self.phrase(r"(?:if|when|for|whenever|in case|and if|provided)\b"):
            condition = self.condition()
            self.phrase(r"[\s,:;]*(?:then|let|set|we have|define)*\b[\s,:]*")
            if self.shift is None and self.left_side() is None:
                raise Unreadable("a condition without a rule")
            self.left_side()
            value = self.value()
            if self.phrase(r",? *(?:otherwise|else)\b(?=\s*[.;]|\s*$)"):
                self.has_otherwise = True
                return None, value
            return self.filled(condition, value), value
        if self.left_side() is None and not later:
            raise Unreadable("no left side")
        value = self.value()
        if self.phrase(r",? *(?:otherwise|else|in all other cases)(?=\s*(?:[.,;]|$|\(|where|with|starting))"):
            self.has_otherwise = True
            return None, value
        return self.with_condition(value)

    def with_condition(self, value):
        """(condition or None, value), after the value"""
        self.phrase(r"(?=\s*[,;:(]?\s*(?:if|when|for|unless|iff|whenever|provided)\b)[\s,;:(]*")
        if match := self.phrase(r"(if|when|for|unless|iff|whenever|provided(?: that)?)\b(?: and only if)?"):
            condition = self.attempt(self.condition)
            if condition is None:
                raise Unreadable("a condition that can't be read")
            condition = self.filled(condition, value)
            if match[1].lower() == "unless":
                condition = opposite(condition)
            self.phrase(r"\)")
            if self.phrase(r",? *(?:where|in which case)\b(?= a\(n)"):
                pass
            return condition, value
        return None, value

    def filled(self, condition, value):
        """The condition with the value in place of "that number", and of a(n) itself"""
        condition = replaced(condition, THAT, value)
        if (common := first_gcd(value)) is not None:
            condition = replaced(condition, THAT_GCD, common)
        return replaced_term(condition, self.shift or 0, value)


KNOWN_WORDS = {"sum", "product", "prod", "max", "min", "sin", "cos", "tan", "exp", "log", "sqrt", "infinity"}


def TOKEN_END(reader):
    return formula_trees.TOKEN.match(reader.text, reader.at).end()


# What can come after a rule without changing it: the end of the sentence, first terms, or what a name means
HARMLESS_REST = re.compile(r"""[\s)"']*(?:$|\.(?!\.)|[;:]
    |,?\s*\(?(?:and\ |with\ |where\ |given\ |start\w*\ |begin\w*\ |using\ |for\ |initial\w*\ |the\ |when\ |then\ |first\ |value\w*\ |term\w*\ |condition\w*\ |from\ |here\ |also\ |we\ have\ |set\ |let\ )*
     (?:a\(\s*-?\d+\s*\)|n\s*(?:>|=\s*\d)|\d+\s*(?:<|,|\.?$)|all\ n\b|every\ n\b|(?:offset|initial|sequence|recursion|seed)\b)
    |,?\s*\(?(?:where\ |with\ |and\ |here\ |both\ |all\ )+(?:the\ )*[\w^]+\s*(?:\([\w,\ ]*\))?\s*(?:=|(?:is|are|denotes?|means|stands|runs|refers)\b)
    |,?\s*(?:a\(\ ?\)\ increasing|u\(\d\)\ *=|(?:where\ )?nonprimes\ begin|(?:the\ )?sum\ is\ over|starting\ at\ a|case\ a\(|where\ first|\w+\ ?=\ ?A\d{6}|with\ a\b)
    |\s+(?:is|are)\ (?:an?\ |the\ |[A-Z])
    |\s*(?:=(?!=)|~)|\s*-\ _|\s*\((?:see|cf|A\d|or|i\.e|e\.g|written|this|that\ is|with|where|we|the)\b|,?\s*(?:see|cf|or\ equivalently|i\.e)\b)""", re.IGNORECASE | re.VERBOSE)
NOTHING = "/", number(1), number(0)
OPPOSITES = {"<": ">=", "<=": ">", ">": "<=", ">=": "<", "=": "<>", "<>": "="}


def is_about_place(condition):
    """Is it only about where the rule starts, such as n > 1?"""
    if condition[:2] == ("call", "and"):
        return all(map(is_about_place, condition[2]))
    return (condition[0] == "compare" and condition[1] in (">", ">=", "<>") and condition[2] == N and constant(condition[3]) is not None
            or condition[0] == "compare" and condition[1] in ("<", "<=") and condition[3] == N and constant(condition[2]) is not None)


def are_opposite(a, b):
    if opposite(a) == b or opposite(b) == a:
        return True
    if a[0] != "compare" or b[0] != "compare":
        return False
    if a[2:] == b[2:]:
        return OPPOSITES[a[1]] == b[1]
    # even and odd
    return a[1] == b[1] == "=" and a[2] == b[2] and a[2][0] == "%" and a[2][2] == number(2) and {a[3], b[3]} == {number(0), number(1)}


def first_gcd(tree):
    if tree[0] == "call" and tree[1].lower() == "gcd":
        return tree
    return next(filter(None, map(first_gcd, parts_of(tree))), None)


def size(tree):
    return 1 + sum(map(size, parts_of(tree)))


def nested(condition):
    """and(c, and(d, e)), so that the first one is found at once"""
    parts = conjunction(condition)
    tree = parts[-1]
    for part in reversed(parts[:-1]):
        tree = call("and", part, tree)
    return tree


def conjunction(condition):
    if condition[:2] == ("call", "and"):
        return conjunction(condition[2][0]) + conjunction(condition[2][1])
    return [condition]


def uses(tree, index):
    return tree == ("name", index) or any(uses(part, index) for part in parts_of(tree))


def replaced_term(tree, shift, value):
    """The tree with the value in place of a(n+shift)"""
    if tree[:2] == ("call", "a") and polynomial(tree[2][0], "n") == ([Fraction(shift), Fraction(1)]):
        return value
    return with_parts(tree, lambda part: replaced_term(part, shift, value))


# ---- sums with ... ----

def series_from(terms, index):
    """What the terms have in common: a tree with an index that is 0 for the first one, 1 for the next, and so on"""
    general = in_common(terms[0], terms[1], index)
    if general is None or not uses(general, index):
        return None
    for i, known in enumerate(terms):
        if not same(replaced(general, ("name", index), number(i)), known):
            return None
    return general


def in_common(a, b, index):
    if same(a, b):
        return a
    if a[0] == b[0] == "/" and same(a[1], b[1]):  # n/2 + n/3 + ...
        below = in_common(a[2], b[2], index)
        return below and ("/", a[1], below)
    first, second = polynomial(a, "n"), polynomial(b, "n")
    if first is not None and second is not None:
        length = max(len(first), len(second))
        first, second = (p + [Fraction(0)] * (length - len(p)) for p in (first, second))
        change = [y - x for x, y in zip(first, second)]
        step = "*", ("name", index), tree_of(change, "n")
        if change[1:] == [0] * (length - 1) and abs(change[0]) == 1:
            step = "name", index
            if change[0] == -1:
                return "-", tree_of(first, "n"), step
        if not any(first):
            return step
        return "+", tree_of(first, "n"), step
    if a[0] != b[0] or a[0] == "call" and (a[1] != b[1] or len(a[2]) != len(b[2])):
        return None
    if a[0] == "call":
        parts = [in_common(x, y, index) for x, y in zip(a[2], b[2])]
        return None if None in parts else ("call", a[1], parts)
    if a[0] in ("+", "-", "*", "/", "^", "%", "negative", "factorial"):
        parts = [in_common(x, y, index) for x, y in zip(a[1:], b[1:])]
        return None if None in parts else (a[0], *parts)
    return None


def same(a, b):
    first, second = polynomial(a, "n"), polynomial(b, "n")
    if first is not None or second is not None:
        return first == second
    if a[0] == b[0] == "call":
        return a[1] == b[1] and len(a[2]) == len(b[2]) and all(map(same, a[2], b[2]))
    if a[0] != b[0] or len(a) != len(b):
        return False
    return all(same(x, y) if isinstance(x, tuple) and isinstance(y, tuple) else x == y for x, y in zip(a[1:], b[1:]))


def count_until(general, last, index, first):
    """The index of the last term, as a tree. Without a last one, a sum goes on as long as the sequence has such terms."""
    if last is None:
        ends = []
        for place in places_in(general):
            down = polynomial(replaced(place, ("name", index), number(1)), "n")
            start = polynomial(replaced(place, ("name", index), number(0)), "n")
            if down is None or start is None:
                return None
            change = [y - x for x, y in zip(start, down)]
            if len(start) != len(down) or any(change[1:]) or change[0] >= 0:
                continue
            steps = "-", tree_of(start, "n"), FIRST
            ends.append(steps if change[0] == -1 else call("floor", ("/", steps, tree_of([-change[0]], "n"))))
        return ends[0] if len(ends) == 1 else None
    if same(last, first):
        return number(0)
    counts = []
    if not solve_index(general, last, index, counts) or not counts:
        return None
    if any(count != counts[0] for count in counts):
        return None
    if any(c.denominator != 1 for c in counts[0]):
        return call("floor", tree_of(counts[0], "n"))
    return tree_of(counts[0], "n")


def places_in(tree):
    """The x of every a(x)"""
    found = [tree[2][0]] if tree[:2] == ("call", "a") else []
    return found + [place for part in parts_of(tree) for place in places_in(part)]


def solve_index(general, last, index, counts):
    """Adds what the index has to be, as a polynomial in n, for the general term to be the last one"""
    if not uses(general, index):
        return same(general, last)
    zero, one = (polynomial(replaced(general, ("name", index), number(i)), "n") for i in (0, 1))
    end = polynomial(last, "n")
    if zero is not None and one is not None and end is not None:
        length = max(len(zero), len(one), len(end))
        zero, one, end = (p + [Fraction(0)] * (length - len(p)) for p in (zero, one, end))
        change = [b - a for a, b in zip(zero, one)]
        if any(change[1:]) or change[0] == 0:
            return False
        counts.append(formula_trees.trimmed([(b - a) / change[0] for a, b in zip(zero, end)]))
        return True
    if general[0] != last[0]:
        return False
    if general[0] == "call":
        return general[1] == last[1] and len(general[2]) == len(last[2]) and all(
            solve_index(a, b, index, counts) for a, b in zip(general[2], last[2]))
    return len(general) == len(last) and all(solve_index(a, b, index, counts) for a, b in zip(general[1:], last[1:]))


# ---- from a tree to the language ----

SIGNS = {"<", "<=", ">", ">=", "=", "<>"}
IN_LANGUAGE = {"if": 3, "and": 2, "or": 2, "not": 1, "isprime": 1, "used": 1, "count": 1, "last": 1, "before": 1,
               "complement": 1, "gcd": 2, "xor": 2, "bitor": 2, "bitand": 2, "concat": 2, "rebase": 3, "digitsum": 2,
               "root": 2, "max": 2, "min": 2}
MORE_SEQUENCES = {
    "nextprime": "A151800", "NextPrime": "A151800", "nextPrime": "A151800", "next_prime": "A151800", "isprime": None,
    "digsum": "A007953", "sumdigits": "A007953", "SumOfDigits": "A007953", "digitsum": "A007953", "sod": "A007953",
    "reverse": "A004086", "R": "A004086", "rev": "A004086", "Rev": "A004086", "reversal": "A004086", "REVERSE": "A004086",
    "semiprime": "A001358", "triangular": "A000217", "Omega": "A001222", "bigomega": "A001222", "GPF": "A006530", "Gpf": "A006530", "LPF": "A020639", "Lpf": "A020639",
    "spf": "A020639", "sopfr": "A001414", "sopf": "A008472", "hammingweight": "A000120", "wt": "A000120",
    "popcount": "A000120", "Prime": "A000040", "p": "A000040", "primepi": "A000720", "pi": "A000720",
    "composite": "A002808", "psi": "A001615", "lambda": "A002322", "eulerphi": "A000010", "tau": "A000005", "d": "A000005",
    "sumOfDigits": "A007953", "usigma": "A034448", "P": "A000040", "T": "A000217", "len": "A055642", "length": "A055642"}


class Writer(oeis_closed_forms.Writer):
    """Also writes conditions, searches and the names that the entry defines"""

    def __init__(self, definitions, unsigned, offset, functions, others):
        super().__init__(definitions, unsigned, recurrences=True)
        self.offset = offset
        self.functions = functions  # {name: (its variable, tree)}, for "where f(n) = floor(sqrt(n))"
        self.others = others        # {name: the place of its first term}, for "b( ) is the complement of a( )"

    def letter(self, index):
        used = {known for name, known in self.indices.items() if name != index}
        free = [letter for letter in "kjmi" if letter not in used]
        if not free:
            raise Unreadable("too many sums inside each other")
        return free[0]

    def text(self, tree):
        kind = tree[0]
        if kind == "%":
            return f"({super().text(tree)})"
        if kind == "compare":
            return f"({self.plain(tree[2])}{tree[1]}{self.plain(tree[3])})"
        if kind in ("least", "greatest"):
            start = self.text(tree[2])
            letter, body = self.with_index(tree[1], lambda: self.plain(tree[3]))
            return f"{kind}({letter}={start},{body})"
        if kind == "nth":
            start, rank = self.text(tree[2]), self.text(tree[3])
            letter, body = self.with_index(tree[1], lambda: self.plain(tree[4]))
            return f"nth({letter}={start},{rank},{body})"
        if kind == "ways":
            return self.ways(*tree[1:])
        if kind in ("max", "min"):
            bounds = f"{self.text(tree[2])},{self.text(tree[3])}"
            letter, body = self.with_index(tree[1], lambda: self.plain(tree[4]))
            return f"{kind}of({letter}={bounds},{body})"
        if kind == "digits":
            of = f"{self.plain(tree[3])},{self.plain(tree[4])}"
            letter, body = self.with_index(tree[2], lambda: self.plain(tree[5]))
            return f"{tree[1][:4]}digits({letter},{of},{body})".replace("sumdigits", "sumdigits")
        return super().text(tree)

    def ways(self, value, indices, relations, tree):
        value, before_these = self.plain(value), self.indices
        letters = []
        try:
            for index in indices:
                letters.append(self.letter(index))
                self.indices = self.indices | {index: letters[-1]}
            order = letters[0] + "".join(map("{}{}".format, relations, letters[1:]))
            return f"ways({value},{order},{self.text(tree)})"
        finally:
            self.indices = before_these

    def plain(self, tree):
        """Without brackets around all of it, where nothing else is next to it"""
        text = self.text(tree)
        return text[1:-1] if tree[0] in ("compare", "%") else text

    def name(self, name):
        if name == "@first":
            return str(self.offset) if self.offset >= 0 else f"({self.offset})"
        if name.startswith("@") and name not in self.indices:
            raise Unreadable("a word that stands for nothing")
        return super().name(name)

    def call(self, name, arguments):
        if name in self.indices or name == "n":
            return super().call(name, arguments)
        if name in self.others and len(arguments) == 1:
            return f"complement({self.text(('+', arguments[0], number(1 - self.others[name])))})"
        if name in self.functions and len(arguments) == 1 and name not in self.inside:
            variable, body = self.functions[name]
            self.inside.add(name)
            try:
                return oeis_closed_forms.bracketed(self.text(replaced(body, ("name", variable), arguments[0])))
            finally:
                self.inside.discard(name)
        low = name.lower()
        if name in ("pi", "Pi") and len(arguments) == 1:
            return f"A000720({self.plain(arguments[0])})"
        if low in ("nextprime", "next_prime") and len(arguments) == 1:
            return self.text(next_with(arguments[0], lambda k: call("isprime", k)))
        if low == "lastindex" and len(arguments) == 1:
            return f"last({self.plain(arguments[0])})"
        if name == "isequal":
            return f"({self.plain(arguments[0])}={self.plain(arguments[1])})"
        if name == "freq" and len(arguments) == 2:  # freq(x, n): how often x is in a(0), ..., a(n-1)
            return f"count({self.plain(arguments[0])})"
        if name in ("gcd", "GCD", "Gcd", "hcf") and len(arguments) > 1:
            text = self.plain(arguments[0])
            for argument in arguments[1:]:
                text = f"gcd({text},{self.plain(argument)})"
            return text
        if low == "lcm" and len(arguments) == 2:
            a, b = (oeis_closed_forms.bracketed(self.text(argument)) for argument in arguments)
            return f"({a}*{b}/gcd({a},{b}))"
        if name in IN_LANGUAGE and len(arguments) == IN_LANGUAGE[name]:
            return f"{name}({','.join(map(self.plain, arguments))})"
        if low in ("xor", "bitxor") and len(arguments) == 2:
            return f"xor({','.join(map(self.plain, arguments))})"
        if low in ("bitand", "bitor") and len(arguments) == 2:
            return f"{low}({','.join(map(self.plain, arguments))})"
        if name in ("mod", "Mod") and len(arguments) == 2:
            return self.text(("%", *arguments))
        if low in ("concat", "concatenate") and len(arguments) > 1:
            text = self.plain(arguments[0])
            for argument in arguments[1:]:
                text = f"concat({text},{self.plain(argument)})"
            return text
        if low == "if" and len(arguments) == 3:
            return f"if({','.join(map(self.plain, arguments))})"
        if low in ("sum", "add") or name in ("a",) and len(arguments) != 1:
            raise Unreadable("a sum without bounds")
        try:
            return super().call(name, arguments)
        except Unreadable:
            if MORE_SEQUENCES.get(name) and len(arguments) == 1:
                return f"{MORE_SEQUENCES[name]}({self.plain(arguments[0])})"
            raise


# ---- what else a line defines ----

POWER_OF_2 = re.compile(r"\b(?:where |and )?p (?:is the unique integer such that|is given by|satisfies)|(?=2\^p *< *n *- *1)")
BLOCKS = re.compile(r"\bif n *= *(\d+)\^i *\+ *j,? (?:with|where) 0 *<= *j *< *\1\^i,? then", re.IGNORECASE)
FUNCTION = re.compile(r"\b([a-zA-Z]{1,3})\( *([a-z]) *\)\s*(?:=(?!=)|is|denotes|means|:=)\s*(?:the )?")
OF_COMPLEMENT = re.compile(r"\b([bc])\( *(?:n *)?\)\)? *(?:\)\))?[^.;]*?complement|complement(?:ary)?\b[^.;]*?\(?\b([bc])\(|complementary equation", re.IGNORECASE)


def functions_in(line):
    """{name: (variable, tree)} for "where f(n) = floor(sqrt(n))", and "where s(k) is the sum of digits of k" """
    found = {}
    for match in FUNCTION.finditer(line):
        name, variable = match[1], match[2]
        if name == "a" or name in found:
            continue
        reader = Reader(line[match.end():match.end() + TOO_MUCH])
        try:
            tree = reader.whole_value()
        except (Unreadable, RecursionError):
            continue
        if name in names_in(tree):
            continue
        found[name] = variable, tree
    return found


NAMED = re.compile(r"(?<![\w(])([a-zA-Z]{1,14})(?:\( ?[a-z] ?\))? *\}?\s*(?:=|is|are|denotes)(?: [^.;,=]{0,90}?)? ?\(?(A\d{6})\b(?!\(\w+[^)\w])")
IN_WORDS = re.compile(r"\b(?:where|with|and|let|here)\s+([b-mo-zA-Z])(?:\s*=|\s+is|\s+denotes|\s+equals)?\s+(?=(?:the |an? )?(?:[a-z]+est|least|number|sum|product|count|total|next|n-?th|remainder|max\w*|min\w*)\b)")


def named_in(line):
    """{name: (variable, tree)} for "where mu is the Moebius function (A008683)" and "where g = A000523" """
    return {match[1]: ("n", call(match[2], N)) for match in NAMED.finditer(line)
            if match[1] not in ("a", "n", "and", "or", "that", "this", "it") and not match[1].startswith("A0")}


def words_in(line):
    """{letter: tree} for "where p is the least prime that divides n" """
    found = {}
    for match in IN_WORDS.finditer(line):
        try:
            found.setdefault(match[1], Reader(line[match.end():match.end() + TOO_MUCH]).whole_value())
        except (Unreadable, RecursionError):
            continue
    return found


def others_in(line):
    """The names of sequences that are the complement of a, and where they start"""
    if not re.search(r"\bcomplement", line, re.IGNORECASE):
        return {}
    found = {}
    for name in "bc":
        if re.search(rf"(?<![a-zA-Z]){name}\(", line):
            starts = re.search(rf"(?<![a-zA-Z]){name}\((\d)\) *=", line)
            found[name] = int(starts[1]) if starts else None  # not known
    return found


def ways_to_start(others):
    """The first term of the complement is b(0) or b(1)"""
    if None not in others.values():
        return [others]
    return [{name: start if known is None else known for name, known in others.items()} for start in (0, 1)]


def letters_in(line):
    """{letter: tree} for "with here a(0)=1, k=1 and l=-2" """
    found = {}
    for match in re.finditer(r"(?<![\w(,^])([a-zA-Z]) *= *(-?\d+)(?!\w|\.\d|\.\.)", line):
        if match[1] not in "na":
            value = int(match[2])
            found.setdefault(match[1], number(value) if value >= 0 else ("negative", number(-value)))
    return found


def by_residue(line):
    """The formula with | for "a(2n) = X, a(2n+1) = Y", which say what a(n) is for each n mod 2"""
    found = {}
    for match in re.finditer(r"\ba\( *(\d+) *\*? *n *(?:([-+]) *(\d+) *)?\) *=(?!=)", line):
        factor, by = int(match[1]), int((match[2] or "+") + (match[3] or "0"))
        reader = Reader(line[match.end():match.end() + TOO_MUCH])
        try:
            tree = reader.value()
        except (Unreadable, RecursionError):
            continue
        if factor < 2 or by % factor in found.get(factor, {}):
            continue
        index = "/", ("-", N, number(by)) if by > 0 else ("+", N, number(-by)) if by else N, number(factor)
        tree = formula_trees.without_calls(tree, "n")
        found.setdefault(factor, {})[by % factor] = replaced(tree, N, index)
    return [[cases[i] for i in range(factor)] for factor, cases in found.items() if len(cases) == factor]


# ---- all of an entry ----

BRACES = re.compile(r"_\{ *([a-z]) *= *([^{}]*?)\}\^\{? *(?:\1 *= *)?([^{}\s]+)\}?")
REWRITE = [
    (re.compile(r'["\u201c\u201d]'), ""),
    (re.compile(r"\b(sum|product|prod) ?_?\{ ?([a-z]) ?= ?([^{}]+?) to ([^{}]+?)\}", re.IGNORECASE), r"\1_{\2=\3..\4}"),
    (re.compile(r"\b(sum|product|prod)\{(?=[^{}]*\})", re.IGNORECASE), r"\1_{"),
    (re.compile(r"(?<=_\{)([^{}]*?),? and (?=[^{}]*\})"), r"\1, "),
    (re.compile(r"\bdigital sum *\("), "digsum("),
    (re.compile(r"==+ *([^=()]*(?:\([^()]*\)[^=()]*)?)\(mod "), r"is congruent to \1 mod ("),
    (re.compile(r"(?<=[)\w]) ?\(mod(?:ulo)? ([^()]*(?:\([^()]*\)[^()]*)?)\)"), r" mod (\1)"),
    (re.compile(r"!="), "<>"), (re.compile(r"==+"), "="), (re.compile(r"\s+"), " "),
    (re.compile(r"≥"), ">="), (re.compile(r"≤"), "<="), (re.compile(r"≠"), "<>"), (re.compile(r"[–−]"), "-"),
    (re.compile(r"\bn is (?:a|an) (?=even|odd)"), "n is "),
    (re.compile(r"\blog_?2\( *([^()]+?) *\)|\blog_2 ?(n)\b"), lambda m: f"log2({m[1] or m[2]})"),
    (re.compile(r"\bfloor\( *log2\(([^()]+)\) *\)"), r"A000523(\1)"),
    (re.compile(r"\bn even\b(?! number)"), "n is even"), (re.compile(r"\bn odd\b(?! number| prime)"), "n is odd"),
    (re.compile(r"\bn prime\b"), "n is prime"), (re.compile(r"\b(even|odd) n\b"), r"n is \1"),
    (re.compile(r"\bn ?= ?[024], ?[246], ?[468](?:, ?\d+)*, ?\.\.\."), "n is even"),
    (re.compile(r"\bn ?= ?[135], ?[357], ?[579](?:, ?\d+)*, ?\.\.\."), "n is odd"),
    (re.compile(r"\b(?:for|if|when) n is (even|odd) *(?:>=?|, ?n *>=?) *\d\b"), r"if n is \1"),
    (re.compile(r"\bfor n is (even|odd)\b"), r"if n is \1"),
    (re.compile(r"\bodd prime n\b|\bprime n\b"), "n is prime"), (re.compile(r"\bcomposite n\b"), "n is composite"),
    (re.compile(r"\bis the (?=smallest|least|largest|greatest|number|sum|product)"), "= the "),
    (re.compile(r"(?<!number of )\btimes(?= [a-z(])"), "*"),
    (re.compile(r"\bmultiplied by\b"), "*"), (re.compile(r"\bdivided by\b"), "/"),
    (re.compile(r"\ba\((\d)\) to a\(n-1\)"), r"a(k), k=\1..n-1"),
]


def shifted(tree, by):
    """The tree for a(n), given that for a(n+by)"""
    if by:
        change = ("-" if by > 0 else "+", N, number(abs(by)))
        tree = replaced(formula_trees.without_calls(tree, "n"), N, change)
    return in_order(replaced(tree, THIS_N, N))


def with_whole_sum(tree):
    """a(1) + ... + a(n) in the condition for a(n) itself: the number that is looked for is one of the terms"""
    if tree[0] in ("least", "greatest"):
        return tree[0], tree[1], tree[2], own_term_in(tree[3], ("name", tree[1]))
    return with_parts(tree, with_whole_sum)


def own_term_in(tree, candidate, shift=0):
    if tree[:2] == ("call", "a") and polynomial(tree[2][0], "n") == [Fraction(0), Fraction(1)]:
        return candidate
    if tree[0] in ("sum", "product") and tree[2] is not None and isinstance(tree[3], tuple):
        last = replaced(tree[4], ("name", tree[1]), tree[3])
        if last[:2] == ("call", "a") and polynomial(last[2][0], "n") == [Fraction(0), Fraction(1)]:
            shorter = tree[0], tree[1], tree[2], before(tree[3]), tree[4]
            return "+" if tree[0] == "sum" else "*", shorter, candidate
    return with_parts(tree, lambda part: own_term_in(part, candidate))


RULE_START = re.compile(r"(?<![\w(+*/^-])a\( *n *(?:[-+] *\d{1,3} *)?\)\s*(?:=|is|:=|equals)|\b(?:if|when|for)\b", re.IGNORECASE)
# before a rule that is only a part of another one
PART_OF_RULE = re.compile(r"\b(?:if|when|unless)\b(?:.*\b(?:otherwise|else|in which case|in that case|if not)|[^.;]*(?:,|\bthen))[\s,:]*$",
                          re.IGNORECASE)


def rules_in(line, definitions):
    """The trees for a(n) of the rules in a line"""
    line = re.sub(r"\s*\((?:cf\.? |see )?A\d{6}\)", "", line)
    for residues in by_residue(line):
        yield residues
    for match in RULE_START.finditer(line):
        if PART_OF_RULE.search(line[:match.start()]):
            continue
        for both_ways, tight_mod in ((False, False), (True, False), (False, True)):
            if tight_mod and " mod" not in line:
                continue
            reader = Reader(line[match.start():match.start() + 2 * TOO_MUCH])
            reader.both_ways, reader.tight_mod = both_ways, tight_mod
            try:
                tree = reader.rule()
            except (Unreadable, RecursionError):
                continue
            by = reader.shift or 0
            for _ in range(3):  # a definition can use another one
                for letter, meaning in definitions.items():
                    tree = replaced(tree, ("name", letter), meaning)
            tree = shifted(formula_trees.without_calls(tree, "n") if by else tree, by)
            tree = with_whole_sum(tree)
            yield tree


def first_term(text):
    for line in text.splitlines():
        if line.startswith("%O"):
            return int(re.match(r"-?\d+", line[11:])[0])
    return 0


def rewritten(line):
    line = BRACES.sub(r"_{\1=\2..\3}", line)
    for pattern, replacement in REWRITE:
        line = pattern.sub(replacement, line)
    if POWER_OF_2.search(line) and "2^p" in line:  # 2^p < n - 1 <= 2^(p+1)
        line = re.sub(r"\bp\b(?!\()", "A000523(n-2)", line)
    if match := BLOCKS.search(line):
        base = match[1]
        power = f"{base}^i"
        line = BLOCKS.sub("then", line)
        line = re.sub(rf"\bexcept (?:that )?we add (\d+) if j *= *{base}\^i *- *1", r"+\1*isequal(j+1,%s)" % power.replace("\\", ""), line)
        line = line.replace(power, "2^A000523(n)" if base == "2" else power)
        line = re.sub(r"\bj\b", "(n-2^A000523(n))", line)
    return line


# In a line with these, oeis_closed_forms.py could read only a part of the rule
CONDITIONAL = re.compile(r"^%[NF].*\b(?:if|otherwise|else|unless|except|such that|when|whenever|until)\b", re.IGNORECASE)


def in_the_sequence(name):
    """In a name, "appears" isn't about a doubt: "the number of times that a(n-1) appears in the sequence" """
    return re.sub(r"\bappears\b(?! (?:that|to)\b)", "occurs", name[0])


def suggestions(text):
    """All formulas and rules for a(n) that an entry states as a fact, the name first, as text for the calculator"""
    facts, _, _ = split_lines(re.sub(r"(?<=^%N)(.*)", in_the_sequence, text, count=1, flags=re.MULTILINE))
    offset = first_term(text)
    found = {}
    without_rules = "\n".join(line for line in text.splitlines() if not CONDITIONAL.search(line))
    for formula in oeis_closed_forms.suggestions(without_rules, recurrences=True):
        if formula != "a(n)":
            found.setdefault(formula)
    for fact in facts:
        for line in ways_to_read(rewritten(oeis_closed_forms.SIGNED.sub("", fact))):
            definitions = letters_in(line) | words_in(line) | definitions_in(line)
            writers = [Writer(definitions, "unsigned" in line.lower(), offset, named_in(line) | functions_in(line), others)
                       for others in ways_to_start(others_in(line))]
            for tree, writer in ((tree, writer) for tree in rules_in(line, definitions) for writer in writers):
                try:
                    written = "|".join(map(writer.plain, tree)) if isinstance(tree, list) else writer.plain(tree)
                except (Unreadable, RecursionError):
                    continue
                if written == "a(n)" or "|" not in written and not re.search(r"(?<![A-Za-z])(n|a\()", written):
                    continue
                found.setdefault(written)
                if len(found) >= MOST_SUGGESTIONS:
                    return list(found)
    return list(found)
