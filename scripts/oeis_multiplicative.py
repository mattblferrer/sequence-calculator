"""Reads what an OEIS entry says about a(p^e), for a multiplicative sequence. For multiplicative.py.

suggestions(text) translates these, if the entry states them as a fact, into the language of
src/native/multiplicative_formulas.cpp:

1. "Multiplicative with a(2^e) = 1, a(p^e) = e+1 if p == 1 (mod 4), ..."     -> 1 if p=2; e+1 if p%4=1; ...
2. "Completely multiplicative with a(p) = p+1"                               -> (p+1)^e
3. "Dirichlet g.f.: zeta(s-1)^2/zeta(2*s)"                                   -> coeff((1-x^2)/(1-p*x)^2)
4. "a(n) = n*sigma(n)" or "a(n) = Sum_{d|n} d*A000005(n/d)", with n = p^e     -> p^e*A000203(p^e) and so on

A sentence is only used if all of it could be read. Otherwise it could have an exception that would go unnoticed.
Whether a suggestion is right is decided by tools/fit_multiplicative.cpp, with the known terms.

The entries are data, and never run as code: only what the parsers here know gets into a formula.
"""

import re
from fractions import Fraction

from multiplicative_by_hand import BY_HAND
from oeis_formulas import split_lines

# Names of functions in the entries. {name: what it is in the language, with {0} for the argument}
FUNCTIONS = {
    "floor": "floor({0})", "ceiling": "ceiling({0})", "ceil": "ceiling({0})", "abs": "abs({0})",
    "min": "min({0},{1})", "max": "max({0},{1})", "gcd": "gcd({0},{1})", "lcm": "lcm({0},{1})",
    "binomial": "binomial({0},{1})", "binom": "binomial({0},{1})", "C": "binomial({0},{1})",
    "kronecker": "kronecker({0},{1})", "legendre": "kronecker({0},{1})", "jacobi": "kronecker({0},{1})",
    "kroneckersymbol": "kronecker({0},{1})", "jacobisymbol": "kronecker({0},{1})",
    "nextprime": "nextprime({0})", "prevprime": "prevprime({0})", "precprime": "prevprime({0}+1)",
    "primepi": "primepi({0})", "pi": "primepi({0})", "prime": "A000040({0})",
    "sigma": "A000203({0})", "phi": "A000010({0})", "eulerphi": "A000010({0})", "tau": "A000005({0})",
    "numdiv": "A000005({0})", "d": "A000005({0})",
    "mu": "A008683({0})", "moebius": "A008683({0})", "mobius": "A008683({0})", "möbius": "A008683({0})",
    "omega": "A001221({0})", "bigomega": "A001222({0})", "lambda": "A008836({0})", "liouville": "A008836({0})",
    "rad": "A007947({0})", "core": "A007913({0})", "psi": "A001615({0})", "oddpart": "A000265({0})",
    "usigma": "A034448({0})", "uphi": "A047994({0})", "fibonacci": "A000045({0})", "lucas": "A000032({0})",
    "valuation": "valuation({0},{1})", "round": "floor({0}+1/2)", "f": "A000045({0})", "l": "A000032({0})",
    "isprime": "A010051({0})", "sopf": "A008472({0})", "sopfr": "A001414({0})", "mod": "(({0})%({1}))", "factorial": "A000142({0})",
}
IS_POWER_OF_2 = "({0})=2^valuation({0},2)"
# Sequences that have a short formula, for those that aren't in the code
SHORT = {
    7: "({0}=0)", 12: "1", 27: "({0})", 35: "({0})%2", 217: "({0})*(({0})+1)/2", 290: "({0})^2", 578: "({0})^3",
    720: "primepi({0})", 1316: "2^A000120({0})", 1477: "({0})", 4442: "({0})", 5408: "2*({0})+1", 5843: "2*({0})",
    7917: "prevprime(({0})+1)", 7814: "valuation({0},2)", 7949: "valuation({0},3)", 11371: "(({0})-A000120({0}))",
    36987: "(({0})+1=2^valuation(({0})+1,2))", 38500: "3^valuation({0},3)", 48298: f"({{0}} if {IS_POWER_OF_2}; 0)",
    59841: "(({0})%2=0)", 79978: "(({0})%3=0)", 79979: "(({0})%3=1)", 101455: "kronecker(-4,{0})",
    102283: "kronecker(-3,{0})", 91337: "kronecker(2,{0})", 80891: "kronecker(5,{0})", 151799: "prevprime({0})",
    151800: "nextprime({0})", 209229: f"({IS_POWER_OF_2})", 5187: "(2*({0})-A000120({0}))",
    46161: "2^(2*({0})-A000120({0}))", 1790: "(binomial(2*({0}),{0})/2^A000120({0}))", 8619: "floor(({0})/2)",
    65: "({0})", 79: "2^({0})", 244: "3^({0})", 302: "4^({0})", 2061: "(({0})^2-({0})+1)", 2378: "({0})*(({0})+1)",
    2522: "(({0})^2+1)", 5563: "(({0})*(({0})+2))", 225: "(2^({0})-1)", 108: "(binomial(2*({0}),{0})/(({0})+1))",
    7583: "((2^(2*({0})+1)+1)/3)", 10892: "(1 if ({0})%6 in {{0,1}}; -1 if ({0})%6 in {{3,4}}; 0)",
    38502: "(({0})/3^valuation({0},3))", 48760: "root({0},2)^2", 65330: "(({0})/(2^valuation({0},2)*3^valuation({0},3)))",
    65333: "(({0})=2^valuation({0},2)*3^valuation({0},3))", 11655: "(({0})%3!=0)",
}

# ---- reading an expression ----


class Unreadable(Exception):
    pass


class Names:
    """What the variables in a sentence stand for."""

    def __init__(self, variables, native, known=None, itself=False):
        self.variables = dict(variables)  # {"p": "p", "k": "primepi(p)"}
        self.native = native              # sequences in the C++ code: a set of A-numbers
        self.known = known or {}          # {A-number: formula for its a(p^e)}, for those from a table
        self.itself = itself              # may a(p-1) or a(e) be used in a formula for a(p^e)?

    def sequence_at(self, id, exponent):
        """The term at p^exponent of another sequence"""
        power = f"p^{exponent if exponent.isalnum() else f'({exponent})'}"
        if id in self.known and not re.search(r"\ba\(|coeff", self.known[id]):
            try:
                return at_exponent(self.known[id], exponent)
            except Unreadable:
                pass
        return self.sequence(id, power)

    def sequence(self, id, argument):
        """The term at any number of another sequence"""
        if id in self.native:
            return f"A{id:06}({argument})"
        if id in self.known:
            return f"at({argument},{self.known[id]})"
        raise Unreadable(f"needs A{id:06}")


SPACE = re.compile(r"\s*")
NUMBER = re.compile(r"\d+(?!\.\d)")
WORD = re.compile(r"[A-Za-zöφσμτωλψ]+")
GREEK = {"φ": "phi", "σ": "sigma", "μ": "mu", "τ": "tau", "ω": "omega", "λ": "lambda", "ψ": "psi"}
SEQUENCE = re.compile(r"A(\d{6})")
LOOP = re.compile(r"(Sum|Product)_\{\s*([ijk])\s*(?:=|\s+in\s+)\s*")
PRIMES_OF_N = re.compile(r"Product_\{ *(?:primes? )?p(?: prime)?(?:\^([a-z]))? *(?:\|\|?|divides|dividing) *n(?:,? *p(?: is)? prime|,? *prime)?")
LOG = re.compile(r"(floor|ceiling|ceil)\(log_?2\(")
NOT_VALUES = {"if", "for", "and", "or", "else", "otherwise", "when", "where", "with", "then", "is", "mod", "in", "at",
              "to", "a", "an", "the", "by", "of", "are", "respectively"}


class Expression:
    """Reads the longest expression that starts at a place in the text. Then .at is where it ends."""

    def __init__(self, text, at, names):
        self.text, self.at, self.names = text, at, names

    def skip(self):
        self.at = SPACE.match(self.text, self.at).end()

    def accept(self, *symbols):
        start = self.at
        self.skip()
        for symbol in symbols:
            if self.text.startswith(symbol, self.at):
                self.at += len(symbol)
                return symbol
        self.at = start
        return None

    def expect(self, *symbols):
        if not self.accept(*symbols):
            raise Unreadable(f"expected {symbols[0]}")

    def attempt(self, read):
        """What read() returns, or None and nothing is read"""
        start = self.at
        try:
            return read()
        except Unreadable:
            self.at = start
            return None

    def sum(self):
        left = self.product()
        while True:
            start = self.at
            sign = self.accept("+", "-", "–", "−")
            if not sign or self.text.startswith(" _", self.at):  # " - _Name of an author_"
                self.at = start
                return left
            right = self.attempt(self.product)
            if right is None:
                self.at = start
                return left
            left += ("+" if sign == "+" else "-") + right

    def product(self):
        left = self.sign()
        while True:
            start = self.at
            symbol = self.accept("*", "/", "%", "·", "×")
            if symbol == "*" and self.text.startswith("*", self.at):
                self.at = start
                return left
            if symbol:
                right = self.attempt(self.sign)
            elif re.match(r"\s*\(?mod\b", self.text[self.at:]) and not re.match(r"\s*\(mod\b", self.text[self.at:]):
                self.skip()
                self.at += 3
                right, symbol = self.attempt(self.power), "%"
            else:
                right, symbol = self.next_factor(left), "*"
            if right is None:
                self.at = start
                return left
            left += {"·": "*", "×": "*"}.get(symbol, symbol) + right
            if symbol == "%":
                left = f"({left})"

    def next_factor(self, left):
        """The next one in 2p, (p+1)(p-1) or 3 (p+1), without a sign in between"""
        after = self.text[self.at:]
        if left[-1].isdigit() and re.match(r" ?[(A-Za-z]", after) or left[-1] == ")" and re.match(r" ?[(a-zA-Z]", after) \
                or left[-1].isalpha() and re.match(r"\(|[a-z]\b", after):
            if re.match(r"\s*\((mod|if|for|see|cf|End|Start|where|with|i\.e|this|the)\b", after):
                return None
            return self.attempt(self.power)
        return None

    def sign(self):
        if self.accept("-", "−"):
            return "-" + self.sign()
        self.accept("+")
        return self.power()

    def power(self):
        base = self.single()
        while self.text.startswith("!", self.at) and not self.text.startswith("!=", self.at):
            self.at += 1
            base = f"A000142({base})"
        if self.accept("^", "**"):
            exponent = self.sign()
            if "p^e" in exponent:
                raise Unreadable("a power with n in the exponent")
            simple = re.fullmatch(r"\w+", exponent)
            return f"{base}^{exponent}" if simple else f"{base}^({bare(exponent)})"
        return base

    def single(self):
        self.skip()
        if match := NUMBER.match(self.text, self.at):
            self.at = match.end()
            return match[0]
        for opening, closing in (("(", ")"), ("[", "]"), ("{", "}")):
            if self.accept(opening):
                if opening == "(" and re.match(r"if\b", self.text[self.at:]):
                    return self.closed(")", self.choice)
                inside = self.attempt(lambda: self.closed(closing, self.sum))
                if inside is None:  # as in [e = 1], which is 1 or 0
                    inside = self.closed(closing, lambda: Condition(self).read())
                elif opening == "[" and "/" in inside:  # [e/2] is rounded down
                    return f"floor({bare(inside)})"
                return f"({bare(inside)})"
        if self.accept("|"):
            return f"abs({self.closed('|', self.sum)})"
        if match := LOG.match(self.text, self.at):
            self.at = match.end()
            inside = self.closed(")", self.sum)
            self.expect(")")
            down = match[1] == "floor"
            return f"log({inside},2)" if down else f"(log(2*({inside})-1,2))"
        if match := LOOP.match(self.text, self.at):
            self.at = match.end()
            return self.loop(match[1].lower(), match[2])
        if match := re.compile(r"Sum_\{\s*d\s*(\||divides)\s*").match(self.text, self.at):
            self.at = match.end()
            return self.divisor_sum()
        if match := PRIMES_OF_N.match(self.text, self.at) if self.names.variables.get("n") == "(p^e)" else None:
            self.at = match.end()
            return self.product_over_primes(match[1])
        if match := SEQUENCE.match(self.text, self.at):
            self.at = match.end()
            return self.sequence(int(match[1]), self.arguments())
        return self.named()

    def choice(self):
        """(if e is even then p else 1)"""
        self.expect("if")
        condition = Condition(self).read()
        self.accept(",")
        self.expect("then")
        first = self.sum()
        self.accept(",")
        self.expect("else")
        self.skip()
        second = self.choice() if re.match(r"if\b", self.text[self.at:]) else self.sum()
        return f"({first} if {condition}; {second})"

    def closed(self, closing, read):
        inside = read()
        self.expect(closing)
        return inside

    def arguments(self):
        self.expect("(")
        found = [bare(self.sum())]
        while self.accept(",", "|"):
            found.append(bare(self.sum()))
        self.expect(")")
        return found

    def loop(self, kind, index):
        start = bare(self.sum())
        self.expect("..", "...", " to ")
        end = bare(self.sum())
        if re.search(r"\bp\b", end):
            raise Unreadable("a sum with too many terms")
        outer = self.names.variables.get(index)
        self.names.variables[index] = index
        try:
            condition = Condition(self).read() if self.accept(",") else None
            self.expect("}")
            term = self.product()
            if condition:
                term = f"({term} if {condition}; {0 if kind == 'sum' else 1})"
        finally:
            del self.names.variables[index]
            if outer:
                self.names.variables[index] = outer
        return f"{kind}({index},{start},{end},{term})"

    def divisor_sum(self):
        """Sum_{d|n} f(d, n/d), for n = p^e and d = p^k, or Sum_{d|e} f(d)"""
        number = bare(self.sum())
        if number not in ("p^e", "e") or "k" in self.names.variables or "d" in self.names.variables:
            raise Unreadable("a sum over other divisors")
        conditions = [] if number == "p^e" else ["e%k=0"]
        self.names.variables["d"] = "(p^k)" if number == "p^e" else "k"
        try:
            while self.accept(","):
                conditions.append(Condition(self).read())
            self.expect("}")
            term = self.product()
        finally:
            del self.names.variables["d"]
        if conditions:
            term = f"({term} if {' and '.join(conditions)}; 0)"
        return f"sum(k,{0 if number == 'p^e' else 1},e,{term})"

    def product_over_primes(self, exponent):
        """Product_{p|n} f(p) or Product_{p^e||n} f(p, e), for n = p^e. It has one factor."""
        outer = dict(self.names.variables)
        self.names.variables["p"] = "p"
        if exponent:
            self.names.variables[exponent] = "e"
        try:
            condition = Condition(self).read() if self.accept(",", ":") else None
            self.expect("}")
            term = self.power()
        finally:
            self.names.variables = outer
        return f"({term} if {condition}; 1)" if condition not in (None, "1") else term

    def sequence(self, id, arguments):
        if len(arguments) != 1:
            raise Unreadable("a sequence has one argument")
        argument = arguments[0]
        if id in SHORT:
            return SHORT[id].format(argument)
        if id in self.names.native:
            return f"A{id:06}({argument})"
        exponent = exponent_of(argument)
        return self.names.sequence_at(id, exponent) if exponent else self.names.sequence(id, argument)

    def named(self):
        match = WORD.match(self.text, self.at)
        if match and self.text.startswith("i.e", self.at):
            raise Unreadable("no value here")
        if not match or match[0] in NOT_VALUES and not (match[0] == "a" and self.text.startswith("(", match.end())):
            raise Unreadable(f"unknown word {match[0]}" if match else "no value here")
        word = GREEK.get(match[0], match[0])
        after = match.end()
        if self.text.startswith("(", after) or word.lower() == "sigma" and self.text.startswith("_", after):
            if word in self.names.variables:  # p(p+1)
                self.at = after
                return self.names.variables[word]
            return self.function(word, after)
        for name in (match[0], match[0][0]):  # e, or the first letter of ke
            if name in self.names.variables and (name == match[0] or all(c in self.names.variables for c in match[0])):
                self.at += len(name)
                value = self.names.variables[name]
                rest = match[0][len(name):]
                if rest:
                    return value + "*" + self.power()
                return value
        raise Unreadable(f"unknown word {word}")

    def function(self, word, after):
        self.at = after
        if match := re.compile(r"_2").match(self.text, after) if word == "log" else None:
            self.at = match.end()
            raise Unreadable("log_2 that isn't rounded")
        if match := re.compile(r"_(\d+)|_\{(\d+)\}").match(self.text, self.at) if word.lower() == "sigma" else None:
            self.at = match.end()
            power, argument = match[1] or match[2], self.arguments()[0]
            exponent = exponent_of(argument)
            if exponent is None:
                if argument != "e":
                    raise Unreadable("sigma_k of something else")
                return f"sum(j,1,e,(j^{power} if e%j=0; 0))"
            return f"sum(j,0,{exponent},p^({power}*j))"
        if word.lower() in ("kronecker", "legendre", "jacobi"):  # also as (m/p)
            start = self.at
            if match := re.compile(r"\((-?\d+) */ *").match(self.text, self.at):
                self.at = match.end()
                return f"kronecker({match[1]},{self.closed(')', self.sum)})"
            self.at = start
        arguments = self.arguments()
        if word == "a" and self.names.itself and len(arguments) == 1:
            return f"a({arguments[0]})"
        pattern = FUNCTIONS.get(word) or FUNCTIONS.get(word.lower())
        if not pattern or len(arguments) != (2 if "{1}" in pattern else 1):
            raise Unreadable(f"unknown function {word}")
        for name, id in (("A000010", 10), ("A000203", 203)):
            if pattern == name + "({0})":
                return self.sequence(id, arguments)
        return pattern.format(*arguments)


def bare(expression):
    """without brackets around all of it"""
    while expression.startswith("(") and expression.endswith(")"):
        depth = 0
        for i, c in enumerate(expression):
            depth += (c == "(") - (c == ")")
            if depth == 0 and i < len(expression) - 1:
                return expression
        expression = expression[1:-1]
    return expression


def exponent_of(argument):
    """k, if the argument is p^k"""
    if argument == "p":
        return "1"
    if match := re.fullmatch(r"p\^(\w+|\(.*\))", argument):
        return bare(match[1]) if bare(match[1]) != match[1] or re.fullmatch(r"\w+", match[1]) else None
    if argument == "(p^e)/(p^k)":
        return "e-k"
    return None


def at_exponent(formula, exponent):
    """The formula for a(p^e), with something else for e. It can be 0, where a(1) = 1."""
    if exponent == "e":
        return f"({formula})"
    if re.search(r"\b[ijk]\b", formula) and re.search(r"\b[ijk]\b", exponent):
        raise Unreadable("the same index twice")
    if "coeff" in formula or "at(" in formula:
        raise Unreadable("coeff always goes to e")
    changed = re.sub(r"\be\b", f"({exponent})" if not exponent.isalnum() else exponent, formula)
    return f"({changed})" if exponent.isdigit() and exponent != "0" else f"(1 if {exponent}=0; {changed})"


# ---- reading a condition ----

LIST = r"-?\d+(?: *(?:,? *(?:or|and)\b|,) *-?\d+)*(?! *\^)"
CONGRUENT = re.compile(rf" *(==?|≡|<>|!=|≠|is congruent to|congruent to|is) *(?:either )?((?:\+/?-|±) *)?[{{(]?({LIST})[)}}]?,? *"
                       r"(?:\( *(?:mod|modulo) *(\d+) *\)|(?:mod|modulo) *(\d+))")
COMPARE = re.compile(r" *(==|=|<>|!=|≠|>=|=>|≥|<=|=<|≤|>|<)")
SIGNS = {"==": "=", "<>": "!=", "≠": "!=", "=>": ">=", "≥": ">=", "=<": "<=", "≤": "<="}
NUMBERS = re.compile(rf" *({LIST})(?! *(?:mod|\(mod|[*/^+%-]))")


def is_one_of(value, numbers):
    return f"{value}={numbers[0]}" if len(numbers) == 1 else f"{value} in {{{','.join(numbers)}}}"


class Condition:
    """Reads a condition, such as "p == 1 (mod 4) and e is even"."""

    def __init__(self, expression):
        self.x = expression

    def match(self, pattern):
        found = re.compile(r"\s*(?:" + pattern + ")").match(self.x.text, self.x.at)
        if found:
            self.x.at = found.end()
        return found

    def read(self):
        parts = [self.all_of()]
        while True:
            start = self.x.at
            if not self.match(r",? *(or( if| when)?)\b"):
                break
            part = self.x.attempt(self.all_of)
            if part is None:
                self.x.at = start
                break
            parts.append(part)
        return " or ".join(parts)

    def all_of(self):
        parts = [self.one()]
        while True:
            start = self.x.at
            if not self.match(r",? *(and|with|but)( if| when| for)?\b(?! *a\()|,(?= *(e|p)\b *([<>=]|is\b|odd\b|even\b))"):
                break
            part = self.x.attempt(self.one)
            # "... if e = 1 and p - 1 if e > 1" has a new value here, not a second condition
            if part is None or re.match(r"\s*(if|for|when|otherwise)\b", self.x.text[self.x.at:]):
                self.x.at = start
                break
            parts.append(part)
        parts = [part for part in parts if part != "1"]
        if not parts:
            return "1"
        if len(parts) == 2 and re.fullmatch(r"p=\d+|p in \{[\d,]+\}", parts[0]) and re.fullmatch(r"p>=?\d+", parts[1]):
            return " or ".join(parts)  # "for p = 3 and p >= 7"
        return " and ".join(f"({part})" if " or " in part and len(parts) > 1 else part for part in parts)

    def variable(self):
        """One of the variables, or an expression to compare"""
        return self.x.sum()

    def one(self):
        x = self.x
        if found := self.match(r"(?:(?:for|if|when) )?(?:(?:an?|the|any|every|all|each|some) )?"
                               r"(odd |even |other |remaining )?(?:primes?|p prime)\b(?! *\()"
                               r"(?: (?:numbers?|powers?) )?(?:,? *(?=p\b))?"):
            words = (found[1] or "").strip()
            base = "p>2" if words == "odd" else "p=2" if words == "even" else "1"
            rest = x.attempt(self.comparison) if re.match(r"\s*p\b", x.text[x.at:]) else None
            if rest is None:
                self.match(r"p\b")
                if rest := x.attempt(lambda: self.about("p")):
                    pass
            return base if rest in (None, "1") else rest if base == "1" else f"{base} and {rest}"
        if found := self.match(r"(?:an? |all )?(odd|even|positive) (e|p|k|d)\b(?! *[-+*/^])"):
            name = x.names.variables.get(found[2])
            if not name:
                raise Unreadable("unknown variable")
            first = "1" if found[1] == "positive" else f"{name}%2={'1' if found[1] == 'odd' else '0'}"
            rest = x.attempt(lambda: self.about(name))
            return f"{first} and {rest}" if rest else first
        if self.match(r"(?:for )?(?:any|all|every) positive (?:exponents?|integers?|integer exponents?)(?: e)?\b"):
            return "1"
        if found := self.match(r"(e|p) *(?:\||divides) *(e|p)\b"):
            return f"{self.name(found[2])}%{self.name(found[1])}=0"
        if found := self.match(r"(e|p) *(?:does not divide|doesn't divide) *(e|p)\b"):
            return f"{self.name(found[2])}%{self.name(found[1])}!=0"
        if found := self.match(r"(\d+) *(?:\||divides) *(e|p|d|n/d|n)\b"):
            return f"{self.name(found[2])}%{found[1]}=0"
        if found := self.match(r"(\d+) *(?:does not divide|doesn't divide) *(e|p|d|n/d|n)\b"):
            return f"{self.name(found[2])}%{found[1]}!=0"
        if found := self.match(r"(e|p|k) *(?:\||divides) *(\d+)\b(?! *\^)"):
            return f"{found[2]}%{self.name(found[1])}=0"
        if found := self.match(r"(e|p) *(?:does not divide|doesn't divide) *(\d+)\b"):
            return f"{found[2]}%{self.name(found[1])}!=0"
        return self.comparison()

    def name(self, text):
        value = self.x.names.variables.get(text)
        if not value:
            raise Unreadable("unknown variable")
        return value

    def comparison(self):
        x = self.x
        value = x.sum()
        return self.about(value)

    def about(self, value):
        """What is said about a value"""
        x = self.x
        shown = f"({value})" if re.search(r"[-+*/]", value) and bare(value) == value else value
        if found := CONGRUENT.match(x.text, x.at):
            x.at = found.end()
            modulus = found[4] or found[5]
            rests = [int(r) for r in re.findall(r"-?\d+", found[3])]
            if found[2]:
                rests += [-r for r in rests]
            rests = [str(r) for r in sorted({r % int(modulus) for r in rests})]
            condition = is_one_of(f"{shown}%{modulus}", rests)
            return f"not {condition}" if found[1] in ("<>", "!=", "≠") else condition
        if found := self.match(r"(?:is |are )?(?:=|of (?:the )?form) *(?:(\d+) *\*? *[kmn]|[kmn] *\* *(\d+)) *([+-]) *(\d+)\b(?! *\*)"):
            modulus = found[1] or found[2]
            return f"{shown}%{modulus}={int(found[3] + found[4]) % int(modulus)}"
        if value == "p" and self.match(r"(is )?(an )?odd prime\b"):
            return "p>2"
        if value == "p" and self.match(r"(is )?(a )?prime\b"):
            return "1"
        if found := re.search(r"%(\d+)\)$", value) if self.match(r"(?:=|is) *(?:\+/?-|±) *(?=\d)") else None:
            rest = int(self.match(r"\d+")[0]) % int(found[1])
            return is_one_of(value, [str(rest), str(int(found[1]) - rest)])
        if found := self.match(r"(?:is |are |= )?(?:an? )?(not )?(odd|even)\b(?: (?:number|and|that is|which is))?"):
            condition = f"{shown}%2={'1' if (found[2] == 'odd') != bool(found[1]) else '0'}"
            rest = x.attempt(lambda: self.compared(value)) or self.larger(value)
            return f"{condition} and {rest}" if rest else condition
        if found := self.match(r"(?:is |are )?(not )?(?:a multiple of|divisible by|multiples? of) (\d+)\b"):
            return f"{shown}%{found[2]}{'!=' if found[1] else '='}0"
        if found := self.match(r"(?:is )?(not )?a (?:perfect )?square\b"):
            return f"A010052({value})={'0' if found[1] else '1'}"
        if found := self.match(r"(?:is )?(not )?a power of (?:2|two)\b"):
            condition = IS_POWER_OF_2.format(value)
            return f"not {condition}" if found[1] else condition
        if found := self.match(r"(?:is )?(not )?(?:a )?triangular(?: number)?\b"):
            return f"A010054({value})={'0' if found[1] else '1'}"
        if found := self.match(r"(?:is )?(not )?squarefree\b"):
            return f"A008683({value}){'=' if found[1] else '!='}0"
        if found := self.match(r"(?:is )?(not )?(?:a )?(prime)(?: number)?\b"):
            return f"A010051({value})={'0' if found[1] else '1'}"
        if found := self.match(r"(?:is )?(not )?in \{([\d, ]+)\}"):
            condition = is_one_of(shown, re.findall(r"\d+", found[2]))
            return f"not {condition}" if found[1] else condition
        if found := self.larger(value):
            return found
        return self.compared(value)

    def larger(self, value):
        """in words"""
        words = {"greater than": ">", "larger than": ">", "more than": ">", "less than": "<", "smaller than": "<",
                 "at least": ">=", "at most": "<=", "equal to": "="}
        if found := self.match(rf"(?:(?:that |which )?is )?({'|'.join(words)}) (\d+)\b"):
            return f"{value}{words[found[1]]}{found[2]}"
        return None

    def compared(self, value):
        """e > 1, or 1 <= e <= 3, or p = 2, 3 or 7"""
        x = self.x
        parts, left = [], value
        while found := COMPARE.match(x.text, x.at):
            x.at = found.end()
            sign = SIGNS.get(found[1], found[1])
            if numbers := NUMBERS.match(x.text, x.at) if sign in ("=", "!=") else None:
                listed = re.findall(r"-?\d+", numbers[1])
                # "e = 1, 2 if ..." has a new value after the comma
                after = x.text[numbers.end():]
                if len(listed) > 1 and re.match(r"\s*(if|for|when|otherwise|else)\b", after):
                    listed = listed[:1]
                    x.at = x.text.index(listed[0], x.at) + len(listed[0])
                else:
                    x.at = numbers.end()
                parts.append(is_one_of(left, listed) if sign == "=" else f"not {is_one_of(left, listed)}"
                             if len(listed) > 1 else f"{left}!={listed[0]}")
                right = listed[0]
            else:
                right = x.sum()
                parts.append(f"{left}{sign}{right}")
            left = right
        if not parts:
            raise Unreadable("no condition here")
        return " and ".join(parts)


# ---- sentences about a(p^e) ----

COMPLETELY = re.compile(r"\b(completely|totally|fully|strongly) multiplicative", re.IGNORECASE)
PRIME_NAME = r"(?:p|q|prime\((?P<index>[a-z])\)|p_\{?(?P<low>[a-z])\}?|p\((?P<call>[a-z])\)|A000040\((?P<term>[a-z])\))"
TERM = re.compile(rf"\ba\( *(?:(?P<prime>{PRIME_NAME})|(?P<number>\d+)) *"
                  r"(?:\^ *(?:\{? *(?P<exponent>[a-z]|\d+) *\}?|\((?P<long>[^()]+)\)) *)?\) *(?::=|==?|is(?= \d))")
LONG_EXPONENT = re.compile(r"(?:(\d+) *\*? *)?([a-z])(?: *([+-]) *(\d+))?")
NEXT_PRIME = (r"(?:the )?(?:(?:next|least|smallest)(?: larger| greater)?|(?:next )?larger) prime(?: number)?"
              r"(?: (?:after|larger than|greater than|following|above|succeeding|>|that is larger than) p)?")
PREVIOUS_PRIME = (r"(?:the )?(?:previous|preceding|largest|next smaller|next lower)(?: smaller)? prime(?: number)?"
                  r"(?: (?:before|smaller than|less than|preceding|below|<|that precedes) p)?")
THE_KTH_PRIME = re.compile(r",? *\(?(?:where|when|if|with|for|and)? *(?:p *(?:=|is) *(?:prime\(([a-z])\)|the ([a-z])-th prime|"
                           r"A000040\(([a-z])\))|([a-z]) *= *(?:A000720|primepi|PrimePi|pi)\(p\)|"
                           r"p is the ([a-z])-th prime)(?: number)?\)?(?=$|[ ,.;)])", re.IGNORECASE)
MEANING = re.compile(r",? *\(?\b(?:where|with|and|for|here|if)? *\b([qrmtPQ]) *(?:=|:=|is|denotes) *")
# "where A000265(n) is the odd part of n"
EXPLANATION = re.compile(r",? *(?:where|with|and|in which) (?:the )?(?:A\d{6}|[A-Za-z]{2,}|d(?=\())(?: function)?(?:\(\w\))? *"
                         r"(?:=|gives|is|denotes|returns)(?! *(?:odd|even)\b).*$")
END = re.compile(r"\s*(?:$|\.?\s*\(End\)|\.(?:\s|$)|\s[-–—]+\s+_|_[A-Z]|\[|\((?:End|[Ss]ee|[Cc]f|[Tt]his|[Cc]onfirm|[Pp]rove"
                 r"|[Cc]orrect|[Cc]ompar)|;? *(?:[Ss]ee|[Cc]f\.) )")
REMARK = re.compile(r"\s*\((?!mod)(?=[^()]*(?:A\d{6}|i\.e\.|p = |p is|is in|namely|exponent|primes?\b))[^()]*(?:\([^()]*\)[^()]*)*\)")
BETWEEN = re.compile(r"\s*(?:[,;:]|\b(?:and|with|but|while|also|then|that|by|whereas|or)\b)")
ALWAYS = {"1", "e>0", "e>=1", "e>=1 and 1", "p>=2", "p>1", "e>0 and 1"}


class Case:
    def __init__(self, prime, exponent, condition, value):
        self.prime, self.exponent, self.condition, self.value = prime, exponent, condition, value

    def order(self):
        """Special cases come first, because the first case that applies counts."""
        return self.prime is None, self.exponent is None, self.condition is None

    def text(self):
        parts = [f"p={self.prime}"] if self.prime else []
        parts += [self.exponent] if self.exponent else []
        if self.condition:
            parts.append(f"({self.condition})" if " or " in self.condition and parts else self.condition)
        return f"{self.value} if {' and '.join(parts)}" if parts else self.value


def prime_power(number):
    """(p, e) for p^e"""
    p = next((q for q in range(2, number + 1) if number % q == 0), None)
    e = 0
    while p and number % p == 0:
        number, e = number // p, e + 1
    return (p, e) if number == 1 and p else None


def clean(line):
    line = re.sub(r"\s+-\s+_[^_]+_.*$", "", line)  # who wrote it, and when
    line = re.sub(r"\bzeta\^(\d+)\(([^()]*)\)", r"zeta(\2)^\1", line)
    line = re.sub(r"\(zeta\(([^()]*)\)\)\^", r"zeta(\1)^", line)
    line = line.replace("{p^e}", "p^e").replace("Kronecker symbol", "Kronecker").replace("Legendre symbol", "Legendre")
    line = re.sub(r"\ba\((prime\(\w\)|p|\d+)\)\^", r"a(\1) ^", line)
    line = re.sub(r"\((?:where )?p (?:is )?(?:a )?prime\)", "", line)
    return re.sub(r"\s+", " ", line).strip()


class Sentence:
    """Reads "a(2^e) = 1, a(p^e) = e+1 if p == 1 (mod 4), ..." into cases."""

    def __init__(self, text, names, completely, keeps=False):
        self.keeps = keeps  # does "if p == 1 (mod 4), a(p^e) = ..., ..." go for the second value too?
        self.names = names
        self.completely = completely
        self.text = self.take_meanings(text)
        self.at = 0
        self.cases = []

    def take_meanings(self, text):
        """Takes out what other variables mean, as in "where q = nextprime(p)"."""
        if match := THE_KTH_PRIME.search(text):
            index = next(filter(None, match.groups()))
            self.names.variables[index] = "primepi(p)"
            text = text[:match.start()] + text[match.end():]
        text = EXPLANATION.sub("", text)
        for match in list(MEANING.finditer(text)):
            name, rest = match[1], text[match.end():]
            for words, value in ((NEXT_PRIME, "nextprime(p)"), (PREVIOUS_PRIME, "prevprime(p)")):
                if found := re.match(words, rest, re.IGNORECASE):
                    end = match.end() + found.end()
                    break
            else:
                expression = Expression(text, match.end(), self.names)
                try:
                    value, end = expression.sum(), expression.at
                except Unreadable:
                    continue
            if text[match.start():match.end()].lstrip(" ,").startswith("("):
                if not text.startswith(")", end):
                    continue
                end += 1
            self.names.variables[name] = f"({value})" if bare(value) == value else value
            return self.take_meanings(text[:match.start()] + text[end:])
        return text

    def match(self, pattern):
        found = pattern.match(self.text, self.at)
        if found:
            self.at = found.end()
        return found

    def read(self):
        """[Case], or Unreadable if a part of it can't be read"""
        waiting = None  # a condition before the value, as in "if p == 1 (mod 4) then a(p^e) = ..."
        terms = []
        while True:
            if self.cases and self.is_over():
                break
            if self.match(BETWEEN):
                continue
            if self.match(IN_OTHER_WORDS) and self.cases:
                self.cases = [case for case in self.cases if case.term not in terms]
                self.read_value(terms, waiting)
                continue
            if self.match(OTHERWISE):
                waiting = None
                if not re.match(r"\s*(?:if\b|a\()", self.text[self.at:]):
                    self.read_value(terms, None)
                continue
            if self.match(re.compile(r"\s*(?:if|for|when)\b", re.IGNORECASE)):
                waiting = self.condition()
                continue
            if match := self.match(TERM_AFTER_SPACE):
                terms = [self.term(match)]
                while match := self.match(TERM_AFTER_SPACE):  # a(2^e) = a(3^e) = 1
                    terms.append(self.term(match))
                self.read_value(terms, waiting)
                if not self.keeps:
                    waiting = None
                continue
            if not terms:
                raise Unreadable("no a(p^e)")
            if waiting and "p" in waiting:  # "for odd primes p, 1 if e = 1"
                terms = [Term(None, None)]
            self.read_value(terms, waiting)
        if not self.cases:
            raise Unreadable("nothing in it")
        return self.cases

    def is_over(self):
        end = END.match(self.text, self.at)
        if not end:
            return bool(OTHER_TERM.match(self.text, self.at))
        rest = self.text[end.end():]
        if end[0].strip() == "." and (TERM.match(rest) or re.match(r"(?:If|For|if|for) [^.]{0,60}a\(p\^", rest)):
            self.at = end.end()
            return False
        return True

    def term(self, match):
        """(p, condition on e, value of e in the exponent, whether it is a(p)) for what is before the = sign"""
        if match["number"] and not match["exponent"] and not match["long"]:
            number = int(match["number"])
            if number < 2:
                return "ignored"
            power = prime_power(number)
            if not power:
                raise Unreadable("a(n) for something else than a prime power")
            return Term(power[0], power[1], alone=power[1] == 1)
        prime = int(match["number"]) if match["number"] else None
        if prime and prime_power(prime) != (prime, 1):
            raise Unreadable("a power of something else than a prime")
        for name in ("index", "low", "call", "term"):
            if match[name]:
                self.names.variables[match[name]] = "primepi(p)"
        if match["prime"] in ("q",):
            self.names.variables["q"] = "p"
        exponent = match["exponent"] or match["long"]
        if not exponent:
            return Term(prime, 1, alone=True)
        if exponent.isdigit():
            return Term(prime, int(exponent))
        form = LONG_EXPONENT.fullmatch(exponent.strip())
        if not form:
            raise Unreadable("an exponent of another form")
        factor, name, sign, shift = int(form[1] or 1), form[2], form[3], int(form[4] or 0)
        shift = -shift if sign == "-" else shift
        if factor == 1 and shift == 0:
            self.names.variables[name] = "e"
            return Term(prime, None)
        self.names.variables[name] = f"((e-{shift})/{factor})" if shift >= 0 else f"((e+{-shift})/{factor})"
        return Term(prime, None, f"e%{factor}={shift % factor}" if factor > 1 else None)

    def condition(self):
        expression = Expression(self.text, self.at, self.names)
        condition = Condition(expression).read()
        self.at = expression.at
        return condition

    def read_value(self, terms, waiting):
        """A value, and a condition after it"""
        expression = Expression(self.text, self.at, self.names)
        value = expression.sum()
        self.at = expression.at
        while True:  # the same in other words
            start = self.at
            if not self.match(re.compile(r"\s*=(?!=) *")):
                break
            expression = Expression(self.text, self.at, self.names)
            expression.sum()
            self.at = expression.at
            if self.at == start:
                break
        condition = waiting
        start = self.at
        if self.keeps and re.match(r",? *(?:and |but )?(?:if|for|when)\b[^.;]{3,80}?(?:, *|then *)a\((?:p|\d+)", self.text[self.at:]):
            pass  # this condition is for the next value
        elif self.match(re.compile(r",? *(?:if|for|when|whenever|where|unless)\b(?! *q\b)")):
            opposite = self.text[start:self.at].endswith("unless")
            found = self.condition()
            found = f"not ({found})" if opposite else found
            condition = found if condition in (None, "1") else f"{condition} and {found}"
        elif found := self.condition_after_comma():
            condition = found if condition in (None, "1") else f"{condition} and {found}"
        elif re.match(r" *\((?:if |for |when )?(?:e|p|odd|even|k)\b", self.text[self.at:]):
            self.at = self.text.index("(", self.at) + 1
            self.match(re.compile(r"(?:if|for|when) "))
            found = self.condition()
            if not self.match(re.compile(r" *\)")):
                raise Unreadable("a remark")
            condition = found if condition in (None, "1") else f"{condition} and {found}"
        else:
            self.match(re.compile(r",? *otherwise\b"))
        self.match(REMARK)
        if condition in ALWAYS:
            condition = None
        for term in terms:
            if term != "ignored":
                self.add(term, condition, value)

    def condition_after_comma(self):
        """As in "a(p^e) = 1, p > 2", or None"""
        if not re.match(r",? *(?:e|p|odd|even|prime)\b *(?:[<>]|==?|!=|is\b|odd\b|even\b|e\b|p\b|prime\b)", self.text[self.at:]):
            return None
        start = self.at
        self.match(re.compile(r",? *"))
        try:
            return self.condition()
        except Unreadable:
            self.at = start
            return None

    def add(self, term, condition, value):
        exponent = term.condition
        if term.exponent:
            if term.alone and self.completely:
                value = power_of(value, "e")
            elif not (term.alone and re.search(r"\be\b", value)):  # "a(p) = p^e" means a(p^e)
                exponent = f"e={term.exponent}"
        case = Case(term.prime, exponent, condition, value)
        case.term = term
        self.cases.append(case)


class Term:
    def __init__(self, prime, exponent, condition=None, alone=False):
        self.prime, self.exponent, self.condition, self.alone = prime, exponent, condition, alone


IN_OTHER_WORDS = re.compile(r"\s*i\.e\.,?")
OTHERWISE = re.compile(r"\s*(?:otherwise|else|in (?:all )?other cases)\b,?")
OTHER_TERM = re.compile(r"\s*[;,.]? *(?:and )?a\((?!p\b|p\^|p_|\d+\)|\d+\^|prime)")
TERM_AFTER_SPACE = re.compile(r"\s*" + TERM.pattern[2:])


def power_of(value, exponent):
    if re.fullmatch(r"\w+", value):
        return value if value in ("0", "1") else f"{value}^{exponent}"
    return f"({bare(value)})^{exponent}"


def formula_of(cases):
    """The cases in one line, without those that never apply"""
    texts = []
    for case in sorted(cases, key=Case.order):
        texts.append(case.text())
        if " if " not in re.sub(r"\([^()]*(\([^()]*\)[^()]*)*\)", "", texts[-1]):
            break
    return "; ".join(texts)


def read_sentence(text, native, known, completely=False, keeps=False):
    """The formula, or Unreadable"""
    names = Names({"p": "p", "e": "e"}, native, known, itself=True)
    return formula_of(Sentence(text, names, completely, keeps).read())


def sentences(facts):
    """(text from the first a(p^e) = on, is it completely multiplicative?) for the lines that have one"""
    lines = [clean(line) for line in facts]
    for i, line in enumerate(lines):
        if re.search(r"\badditive with\b", line, re.IGNORECASE):
            continue
        multiplicative = re.search("multiplicative", line, re.IGNORECASE)
        start = multiplicative.end() if multiplicative else 0
        first = TERM.search(line, start) or TERM.search(line)
        if not first or not (multiplicative or first["exponent"] or first["long"]):
            continue
        before = line[:first.start()]
        # "Multiplicative with, if p == 1 (mod 4), a(p^e) = ..."
        condition = re.search(r"\b(?:if|for|when)\b[^.;]*(?:,|then|:|\)) *$", before[start:], re.IGNORECASE) \
            if multiplicative else re.match(r"(?:if|for|when)\b.*$", before, re.IGNORECASE)
        begin = first.start()
        if condition:
            begin = (start if multiplicative else 0) + condition.start()
        text = line[begin:]
        text = text[0].lower() + text[1:]
        completely = bool(COMPLETELY.search(line))
        if completely and multiplicative and re.search(r"(?<!\w)multiplicative", line[:multiplicative.start()]):
            completely = False
        yield text, completely
        more = i + 1
        while more < len(lines) and more < i + 6 and re.match(r"(?:and |if [^.]{0,40})?a\((?:p|\d+)", lines[more], re.IGNORECASE):
            text = text.rstrip(" .,;") + "; " + lines[more][0].lower() + lines[more][1:]
            yield text, completely
            more += 1


def only_primes(sentence):
    """Does it say what a(p) is, and nothing about a(p^e)?"""
    return not any(match["exponent"] or match["long"] for match in TERM.finditer(sentence))


# ---- Dirichlet generating functions ----

GENERATING = re.compile(r"(?:Dirichlet g\. ?f\.|D\. ?g\. ?f\.|Dgf|Dirichlet generating function)(?: is| of a\(n\) is)?(?: *[A-Za-z]\(s\))? *[:=]? *",
                        re.IGNORECASE)
IN_S = re.compile(r"(?:([+-]?) *(\d+)? *\*? *s|([+-]?) *(\d+))")
PRIMES = re.compile(r"Product_\{ *(?:(?:over )?(?:all )?(?:p prime|primes? p|p|p in primes|p=prime)(?:,? *(p?[^{}]*))?)\} *")


def linear(text):
    """(a, b) for a*s + b"""
    text = bare(text.strip())
    a = b = 0
    at = 0
    while at < len(text):
        match = IN_S.match(text, at)
        if not match:
            raise Unreadable("an exponent that isn't linear in s")
        if "s" in match[0]:
            a += int((match[1] or "") + (match[2] or "1"))
        else:
            b += int((match[3] or "") + match[4])
        at = match.end()
        while at < len(text) and text[at] == " ":
            at += 1
    return a, b


class Laurent:
    """A quotient of polynomials in x = q^(-s), for one prime q, that can have negative powers of x too"""

    def __init__(self, top, bottom=None, prime=None):
        self.top, self.bottom, self.prime = top, bottom or {0: Fraction(1)}, prime

    @staticmethod
    def times(a, b):
        result = {}
        for i, x in a.items():
            for j, y in b.items():
                result[i + j] = result.get(i + j, 0) + x * y
        return result

    def combined(self, other, top, bottom):
        if self.prime and other.prime and self.prime != other.prime:
            raise Unreadable("a sum with two primes")
        return Laurent({i: c for i, c in top.items() if c}, bottom, self.prime or other.prime)

    def __add__(self, other, sign=1):
        left, right = self.times(self.top, other.bottom), self.times(other.top, self.bottom)
        for i, c in right.items():
            left[i] = left.get(i, 0) + sign * c
        return self.combined(other, left, self.times(self.bottom, other.bottom))

    def __sub__(self, other):
        return self.__add__(other, -1)

    def __mul__(self, other):
        return self.combined(other, self.times(self.top, other.top), self.times(self.bottom, other.bottom))

    def __truediv__(self, other):
        if not other.top:
            raise Unreadable("a division by 0")
        return self.combined(other, self.times(self.top, other.bottom), self.times(self.bottom, other.top))

    def power(self, exponent):
        base = Laurent(self.bottom, self.top, self.prime) if exponent < 0 else self
        result = Laurent({0: Fraction(1)}, prime=self.prime)
        for _ in range(abs(exponent)):
            result = result * base
        return result

    def text(self):
        if not self.top:
            raise Unreadable("0")
        shift = min(self.top), min(self.bottom)
        if shift[0] < shift[1]:
            raise Unreadable("a power of x below 0")
        top = {i - shift[1]: c for i, c in self.top.items()}
        bottom = {i - shift[1]: c for i, c in self.bottom.items()}
        shown = [polynomial(part) for part in (top, bottom)]
        return f"({shown[0]})/({shown[1]})" if shown[1] != "1" else f"({shown[0]})"


def polynomial(coefficients):
    text = ""
    for i, c in sorted(coefficients.items()):
        size = str(abs(c)) if i == 0 or abs(c) != 1 else ""
        power = "" if i == 0 else "x" if i == 1 else f"x^{i}"
        text += ("-" if c < 0 else "+" if text else "") + size + ("*" if size and power else "") + power
    return text or "0"


class DirichletSeries:
    """Reads a product of zeta functions and factors for one prime or for all of them."""

    def __init__(self, text, names):
        self.x = Expression(text, 0, names)

    def read(self):
        """The formula, coeff(...)"""
        x = self.x
        factors = [self.factor(1)]
        while True:
            if sign := x.accept("*", "/"):
                factors.append(self.factor(-1 if sign == "/" else 1))
            elif re.match(r" ?(?:zeta|\(|Product_)", x.text[x.at:]):
                factors.append(self.factor(1))
            else:
                break
        if not END.match(x.text, x.at):
            raise Unreadable(f"what comes after the generating function")
        top = [text for text, sign in factors if sign > 0 and text]
        bottom = [text for text, sign in factors if sign < 0 and text]
        text = "*".join(top) or "1"
        if bottom:
            text += f"/({'*'.join(bottom)})" if len(bottom) > 1 else f"/{bottom[0]}"
        return f"coeff({text})"

    def exponent(self):
        """a whole number after ^, or 1"""
        if not self.x.accept("^"):
            return 1
        match = re.compile(r" *\(? *(-?\d+) *\)?").match(self.x.text, self.x.at)
        if not match:
            raise Unreadable("a power that isn't a number")
        self.x.at = match.end()
        return int(match[1])

    def factor(self, sign):
        """(text, 1 or -1)"""
        x = self.x
        x.skip()
        if match := re.compile(r"zeta\(([^()]*)\)").match(x.text, x.at):
            x.at = match.end()
            a, b = linear(match[1])
            if a < 1:
                raise Unreadable("zeta of something else")
            text = f"(1-{monomial('p', a, b)})"
            sign = -sign
        elif match := PRIMES.match(x.text, x.at):
            x.at = match.end()
            condition = None
            if match[1]:
                about = match[1].strip()
                inner = Expression(about if about.startswith(("p", "odd", "prime")) else "p " + about, 0, x.names)
                condition = Condition(inner).read()
                if inner.at < len(inner.text.rstrip()):
                    raise Unreadable("a product over other primes")
            text = f"({bare(self.local_product())})"
            if condition and condition != "1":
                text = f"({text} if {condition}; 1)"
        else:
            quotient = self.numbers()
            if quotient.prime is None:
                if quotient.top == quotient.bottom:
                    return "", 1
                raise Unreadable("a number as a factor")
            return f"({quotient.text()} if p={quotient.prime}; 1)", sign
        power = self.exponent()
        if power < 0:
            sign, power = -sign, -power
        return (f"{text}^{power}" if power > 1 else text), sign

    # a factor in p, such as 1 + 1/p^s - 1/p^(2*s)

    def local_sum(self):
        x = self.x
        text = ("-" if x.accept("-") else "") + self.local_product()
        while sign := x.accept("+", "-"):
            text += sign + self.local_product()
        return text

    def local_product(self):
        x = self.x
        text = self.local_power()
        while True:
            if sign := x.accept("*", "/"):
                if sign == "/" and (power := self.power_of_p(-1)):
                    text = power if text == "1" else text + "*" + power
                else:
                    text += sign + self.local_power()
            elif x.text.startswith("(", x.at) or re.match(r" \((?=1|p)", x.text[x.at:]):
                text += "*" + self.local_power()
            else:
                return text

    def local_power(self):
        x = self.x
        if power := self.power_of_p(1):
            return power
        x.skip()
        if x.accept("("):
            text = f"({x.closed(')', self.local_sum)})"
        elif match := re.compile(r"\d+|p\b").match(x.text, x.at):
            x.at = match.end()
            text = match[0]
        else:
            raise Unreadable("a factor for p")
        power = self.exponent()
        if power < 0:
            return f"(1/{text}^{-power})"
        return f"{text}^{power}" if power > 1 else text

    def power_of_p(self, sign):
        x = self.x
        match = re.compile(r" *p *\^ *(\([^()]*s[^()]*\)|\{[^{}]*s[^{}]*\}|s\b)").match(x.text, x.at)
        if not match:
            return None
        a, b = linear(match[1].strip("{}"))
        if sign * a > 0 and sign > 0:
            raise Unreadable("a power of x below 0")
        x.at = match.end()
        return monomial("p", -sign * a, -sign * b) if sign > 0 else monomial("p", a, b)

    # a factor for one prime, such as 1 - 2^(1-s)

    def numbers(self):
        x = self.x
        value = self.number_power()
        while True:
            start = x.at
            sign = x.accept("*", "/")
            if sign and re.match(r" *\(?(?:-?\d|\()", x.text[x.at:]) and (right := x.attempt(self.number_power)):
                if not (value.prime and right.prime and value.prime != right.prime):
                    value = value * right if sign == "*" else value / right
                    continue
            x.at = start
            return value

    def number_sum(self):
        x = self.x
        value = Laurent({}) if x.accept("-") else None
        value = value - self.numbers() if value else self.numbers()
        while sign := x.accept("+", "-"):
            value = value + self.numbers() if sign == "+" else value - self.numbers()
        return value

    def number_power(self):
        x = self.x
        x.skip()
        if match := re.compile(r"(\d+) *\^ *(\([^()]*s[^()]*\)|\{[^{}]*s[^{}]*\}|-?s\b)").match(x.text, x.at):
            x.at = match.end()
            power = prime_power(int(match[1]))
            if not power:
                raise Unreadable("a power of a number with several primes")
            a, b = linear(match[2].strip("{}"))
            return Laurent({-a * power[1]: Fraction(int(match[1])) ** b}, prime=power[0])
        if x.accept("("):
            value = x.closed(")", self.number_sum)
        elif match := NUMBER.match(x.text, x.at):
            x.at = match.end()
            value = Laurent({0: Fraction(int(match[0]))} if int(match[0]) else {})
        else:
            raise Unreadable("a factor that can't be read")
        return value.power(self.exponent())


def monomial(name, a, b):
    """name^(-b) * x^a, for name^(-(a*s + b)) with x = name^(-s)"""
    if a < 0:
        raise Unreadable("a power of x below 0")
    size = "" if b == 0 else name if b == -1 else f"{name}^{-b}" if b < 0 else f"(1/{name}^{b})"
    power = "" if a == 0 else "x" if a == 1 else f"x^{a}"
    return "*".join(filter(None, (size, power))) or "1"


def read_dirichlet_series(text, native=frozenset()):
    return DirichletSeries(text, Names({"p": "p"}, native)).read()


# ---- definitions of a(n), for n = p^e ----

TRANSFORMS = [(re.compile(pattern, re.IGNORECASE), formula) for pattern, formula in (
    (r"^Dirichlet inverse of (?:A\d{6} *[=:,]? *)?(?:\w+ )*?A(\d{6})\b", "coeff(1/sum(k,0,e,{0:k}*x^k))"),
    (r"^(?:M(?:ö|oe|o)bius) transform of (?:sequence )?A(\d{6})\b", "{0:e}-{0:e-1}"),
    (r"^Inverse M(?:ö|oe|o)bius transform of (?:sequence )?A(\d{6})\b", "sum(k,0,e,{0:k})"),
    (r"^Dirichlet convolution of A(\d{6}) (?:with|and) A(\d{6})\b", "sum(k,0,e,{0:k}*{1:e-k})"),
    (r"^Dirichlet (?:self-)?convolution of A(\d{6}) with itself\b", "sum(k,0,e,{0:k}*{0:e-k})"),
    (r"^Numerators of (?:the )?(?:rational[- ]valued )?sequence whose Dirichlet convolution with itself yields A(\d{6})\b",
     "numerator(coeff(sum(k,0,e,{0:k}*x^k)^(1/2)))"),
    (r"^Denominators of (?:the )?(?:rational[- ]valued )?sequence whose Dirichlet convolution with itself yields A(\d{6})\b",
     "denominator(coeff(sum(k,0,e,{0:k}*x^k)^(1/2)))"),
)]
BY_FACTORS = re.compile(r"If n = Product[_ ]*(?:\{[^}]*\})? *\(? *(p_?[a-z]?|p\([a-z]\))\^(\w+|\w\([a-z]\)|\w_\w)\)? *,? *then a\(n\) = Product[_ ]*(?:\{[^}]*\})? *")
PERIODIC = re.compile(r"^M(?:ö|oe|o)bius transform is (?:a )?period (\d+) sequence \[ *([-\d, ]+), *\.\.\. *\]", re.IGNORECASE)
SYMBOL = re.compile(r"^(?:a\(n\) = )?(?:Legendre|Jacobi|Kronecker) \((n|-?\d+) *[,/|] *(n|\d+)\)")


class Transformed:
    """Fills "{0:k}" with the term of a sequence at p^k"""

    def __init__(self, id, names):
        self.id, self.names = id, names

    def __format__(self, exponent):
        return self.names.sequence_at(self.id, exponent)


def sum_of_periodic(period, terms):
    """The sum of b(d) over the divisors d of p^e, where b(1), b(2), ... has a period and the entry lists all of it"""
    if len(terms) < period:
        raise Unreadable("a part of the period is missing")
    cases = [f"{value} if {is_one_of(f'(p^k)%{period}', [str(i % period) for i in range(1, period + 1) if terms[i - 1] == value])}"
             for value in sorted(set(terms) - {0})]
    return f"sum(k,0,e,({'; '.join(cases)}; 0))"


def read_definition(line, native, known):
    """[formula] for a line that says what a(n) is. Only for a sequence that is multiplicative."""
    names = Names({"n": "(p^e)"}, native, known)
    found = []
    for pattern, formula in TRANSFORMS:
        if match := pattern.search(line):
            found.append(formula.format(*(Transformed(int(id), names) for id in match.groups())))
    if match := PERIODIC.search(line):
        found.append(sum_of_periodic(int(match[1]), [int(term) for term in match[2].split(",")]))
    if match := SYMBOL.search(line):
        above, below = ("p" if part == "n" else part for part in match.groups())
        found.append(f"kronecker({above},{below})^e")
    if match := BY_FACTORS.search(line):
        rest = line[match.end():].replace(match[1], "p").replace(match[2], "e")
        expression = Expression(rest, 0, Names({"p": "p", "e": "e"}, native, known))
        value = expression.power()
        if not re.match(r"\s*(?:$|[.,;]|with a\(1\)|\[)", rest[expression.at:]):
            raise Unreadable("what comes after the product")
        return [bare(value)]
    expression = Expression(line, 0, names)
    if (value := expression.attempt(expression.sum)) and END.match(line, expression.at) and "e" in value:
        found.append(bare(value))
    for match in re.finditer(r"\ba\(n\) *(?==)", line):
        for part in re.finditer(r"= *", line[match.end():]):
            expression = Expression(line, match.end() + part.end(), names)
            value = expression.attempt(expression.sum)
            if value and re.match(r"\s*(?:$|[.;=\[]|,(?! *(?:if|for|n)\b)|\((?:[Ss]ee|[Cc]f)|- _|where)", line[expression.at:]):
                found.append(bare(value))
    if not found:
        raise Unreadable("no definition")
    return found


def resolved(formula, native, known):
    """The formula, with those of other tables in place of their A-numbers. Unreadable if one has no formula yet."""
    names = Names({}, native, known)
    done = 0
    while match := re.compile(r"\bA(\d{6})\(").search(formula, done):
        end, depth = match.end(), 1
        while depth:
            depth += (formula[end] == "(") - (formula[end] == ")")
            end += 1
        id, argument = int(match[1]), formula[match.end():end - 1]
        if id in native:
            done = match.end()
        else:
            formula = formula[:match.start()] + names.sequence(id, argument) + formula[end:]
            done = match.start()
    return formula


def suggestions(text, native, known):
    """([(coefficients, formula)], [why the others can't be used]) for an entry"""
    facts, _, _ = split_lines(text)
    found, problems = [], []
    id = int(re.match(r"%\w A(\d{6})", text)[1])
    if id in BY_HAND:
        *coefficients, formula, _ = BY_HAND[id]
        try:
            return [("".join(coefficients), resolved(formula, native, known))], []
        except Unreadable as problem:
            return [], [str(problem)]

    def add(read, line):
        try:
            formulas = read()
        except Unreadable as problem:
            problems.append(f"{problem}: {line}")
        else:
            found.extend(formula for formula in ([formulas] if isinstance(formulas, str) else formulas)
                         if formula not in found)

    stated = facts + undoubted(text)
    for sentence, completely in sentences(stated):
        for keeps in (False, True):
            add(lambda: read_sentence(sentence, native, known, completely, keeps), sentence)
        if not completely:  # some entries leave out that it is completely multiplicative
            add(lambda: read_sentence(sentence, native, known, True) if only_primes(sentence) else [], sentence)
    for line in map(clean, stated):
        if match := GENERATING.match(line):
            for part in line[match.end():].split(" = "):
                add(lambda: read_dirichlet_series(part), line)
    if re.search(r"^%K.*\bmult\b", text, re.MULTILINE):
        for line in map(clean, facts):
            add(lambda: read_definition(line, native, known), line)
    return [("", formula) for formula in found], problems


def undoubted(text):
    """The comments that aren't conjectures"""
    comments = [line for line in text.splitlines() if line.startswith("%C")]
    facts, _, _ = split_lines("\n".join("%F" + line[2:] for line in comments))
    return facts
