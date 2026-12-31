"""Reads formulas for T(n,k) from OEIS entries, and writes them as src/native/triangle_formulas.hpp wants them.

suggestions(text) gives those that an entry states, with everything that belongs to them, and layouts(text) the ways in
which the terms may be read. The program fit_triangle then checks which of them give the terms. They come from
  - names and formulas that state a fact, such as "T(n,k) = k*T(n-1,k) + T(n-1,k-1), T(n,0) = 0^n",
  - definitions in Mathematica, PARI and Maple, such as "T[n_, k_] := If[k == 0, 1, Binomial[n, k]]". Those of other
    functions that they use are put in their place,
  - and the ranges of n and k in both, such as "0 <= k <= n/2" and Table[..., {n, 0, 10}, {k, 0, n}].

The entries are data, and never run as code: this only turns the text of an expression into a tree, and the tree into
the language of the calculator, which has its own strict reader. What either doesn't know is an Unreadable error, and
that formula is left out.
"""

import re

import oeis_closed_forms
from formula_trees import BRACKETS, END, SUM, Unreadable, names_in, parts_of, polynomial, replaced, with_parts
from oeis_code import COMMENT, SIGNATURE, cleaned, end_of, parts, with_calls
from oeis_formulas import split_lines
from series_writer import POWER, PRODUCT, bracketed

MOST_SUGGESTIONS = 24  # for one sequence
MOST_BORDERS = 12      # for one formula
MOST_LAYOUTS = 90
TOO_MUCH = 400         # characters of a formula in the text of an entry
LARGEST = 4000         # characters of a program
LONGEST = 1500         # characters of a formula that is written

# ---- from text to a tree ----

TOKEN = re.compile(r"\s*(\d+|[A-Za-z][A-Za-z0-9]*(?:_\d+)?'*|_|>=|<=|<>|!=|==|&&|\|\||\.\.\.|\.\.|[-+*/^(),;|!=<>{}%\\])")
COMPARISONS = {"==": "=", "=": "=", "<>": "<>", "!=": "<>", "<": "<", "<=": "<=", ">": ">", ">=": ">="}
WORDS = {"and", "or", "mod", "then", "else", "if", "for", "in", "with", "where", "otherwise"}


class Reader(oeis_closed_forms.Reader):
    """Also reads conditions, as ("compare", "<=", a, b) and calls of and, or and not, and the operators of PARI"""

    def __init__(self, text):
        super().__init__(re.sub(r"\*\*", "^", text))

    def peek(self):
        match = TOKEN.match(self.text, self.at)
        return match[1] if match else ""

    def take(self):
        match = TOKEN.match(self.text, self.at)
        if not match:
            raise Unreadable("the text ends too early")
        self.at = match.end()
        return match[1]

    def starts_value(self):
        return self.peek() not in WORDS and super().starts_value()

    def value(self):
        """An expression or a condition"""
        tree = self.both()
        while self.accept("||") or self.accept("or"):
            tree = "call", "or", [tree, self.both()]
        return tree

    def both(self):
        tree = self.comparison()
        while self.accept("&&") or self.accept("and"):
            tree = "call", "and", [tree, self.comparison()]
        return tree

    def comparison(self):  # also 0 <= k <= n
        left, found = self.expression(), None
        while self.peek() in COMPARISONS:
            sign, right = COMPARISONS[self.take()], self.expression()
            this = "compare", sign, left, right
            found = this if found is None else ("call", "and", [found, this])
            left = right
        return found or left

    def product(self):
        tree = super().product()
        while self.peek() in ("%", "\\"):
            sign, right = self.take(), self.signed()
            tree = ("%", tree, right) if sign == "%" else ("call", "floor", [("/", tree, right)])
            while self.peek() in ("*", "/"):
                tree = self.take(), tree, self.signed()
        return tree

    def signed(self):
        if self.accept("!"):
            return "call", "not", [self.signed()]
        return super().signed()

    def argument(self, lists):
        return super().argument(lists) if lists else self.value()

    def single(self):
        before = self.at
        if self.accept("("):
            tree = self.value()
            if self.peek() == ")":
                self.take()
                return tree
            self.at = before
        if self.peek() == "sumdiv":  # sumdiv(n, d, d^2)
            self.take()
            of, index, term = self.arguments()
            if index[0] != "name":
                raise Unreadable("a sum over divisors")
            return "sum", index[1], of, "divisors", term
        return super().single()


def read_value(text, whole=True):
    """The tree of a text. If it isn't whole, also what comes after it"""
    reader = Reader(text)
    tree = reader.value()
    rest = reader.text[reader.at:]
    if whole:
        if rest.strip(" .;"):
            raise Unreadable(f"what comes after it: {rest[:20]}")
        return tree
    return tree, text[len(text) - len(rest):] if len(reader.text) == len(text) else rest


# ---- programs, translated to the notation that the Reader knows ----

def nested(cases, last):
    for condition, value in reversed(cases):
        last = f"if(({condition}),({value}),({last}))"
    return last


RENAMED = {"StirlingS1": "Stirling1", "StirlingS2": "Stirling2", "LucasL": "Lucas", "CatalanNumber": "Catalan", "BellB": "Bell",
           "PrimeNu": "omega", "PrimeOmega": "bigomega", "BernoulliB": "Bernoulli", "LCM": "lcm", "GCD": "gcd", "Max": "max",
           "Min": "min", "PrimeQ": "isprime", "BitXor": "xor", "BitAnd": "bitand", "BitOr": "bitor", "ceil": "ceiling",
           "eulerphi": "phi", "numdiv": "tau", "bitxor": "xor", "igcd": "gcd", "ilcm": "lcm", "add": "sum", "mul": "product",
           "numbperm": "FallingFactorial", "bernfrac": "Bernoulli", "HarmonicNumber": "H", "Numerator": "numerator", "Denominator": "denominator",
           "numer": "numerator", "denom": "denominator", "Not": "not", "And": "and", "Or": "or"}


def shared(name, a):
    """What Mathematica, PARI and Maple have in common, besides their names for it"""
    if name in ("Mod", "irem", "modp", "lift") and len(a) == 2:
        return f"((({a[0]})) mod ({a[1]}))"
    if name in ("Quotient", "iquo", "divint") and len(a) == 2:
        return f"floor(({a[0]})/({a[1]}))"
    if name in ("Factorial", "factorial") and len(a) == 1:
        return f"(({a[0]})!)"
    if name in ("Factorial2", "doublefactorial") and len(a) == 1:
        return f"(({a[0]})!!)"
    if name in ("KroneckerDelta", "Boole") and len(a) in (1, 2):
        return f"if({a[0]}{' == ' + a[1] if len(a) == 2 else ' == 0' if name[0] == 'K' else ''},1,0)"
    if name in ("Pochhammer", "pochhammer") and len(a) == 2:
        return f"(Product_{{q9=0..({a[1]})-1}} (({a[0]})+q9))"
    if name in ("FactorialPower", "FallingFactorial") and len(a) == 2:
        return f"(Product_{{q9=0..({a[1]})-1}} (({a[0]})-q9))"
    if name in ("sqrtint", "isqrt") and len(a) == 1:
        return f"floor(sqrt({a[0]}))"
    if name in ("IntegerQ", "issquare", "type"):
        raise Unreadable(name)
    if name in ("Simplify", "FullSimplify", "Expand", "FunctionExpand", "expand", "simplify", "Evaluate", "numerator1") and a:
        return f"({a[0]})"
    if name in ("EvenQ", "OddQ") and len(a) == 1:
        return f"(({a[0]}) mod 2 == {int(name == 'OddQ')})"
    if name == "Divisible" and len(a) == 2:
        return f"(({a[0]}) mod ({a[1]}) == 0)"
    if name in ("hammingweight",) and len(a) == 1:
        return f"digitsum({a[0]},2)"
    if name == "sumdigits" and a:
        return f"digitsum({a[0]},{a[1] if len(a) > 1 else 10})"
    if name in RENAMED:
        return f"{RENAMED[name]}({','.join(a)})"
    return None


def mathematica(name, a):
    if name in ("Sum", "Product") and len(a) >= 2:
        body = a[0]
        for bounds in reversed(a[1:]):  # Sum[f, {i, 0, n}, {j, 0, i}]: the last one is the innermost
            index = parts(bounds.strip()[1:-1])
            if bounds.strip()[:1] != "{" or len(index) not in (2, 3) or "{" in bounds.strip()[1:]:
                raise Unreadable("a sum with other bounds")
            first, last = index[1:] if len(index) == 3 else ("1", index[1])
            body = f"({name}_{{{index[0]}={first}..{last}}} ({body}))"
        return body
    if name == "If" and len(a) in (2, 3):
        return nested([(a[0], a[1])], a[2] if len(a) == 3 else "0")
    if name == "Which" and len(a) % 2 == 0:
        return nested(list(zip(a[::2], a[1::2])), "0")
    if name in ("With", "Module", "Block") and len(a) == 2 and a[0].strip()[:1] == "{":  # With[{q = Quotient[k, n]}, q^2]
        body = a[1]
        for definition in reversed(parts(a[0].strip()[1:-1])):
            letter, _, value = definition.partition("=")
            if not re.fullmatch(r"[A-Za-z]\w*", letter.strip()) or not value.strip() or name != "With" and ";" in body:
                raise Unreadable("a With")
            body = re.sub(rf"(?<![\w']){letter.strip()}(?![\w'])", lambda _: f"({value.strip()})", body)
        return f"({body})"
    if name == "Log":
        return f"(log({a[1]})/log({a[0]}))" if len(a) == 2 else f"log({a[0]})"
    if name == "DivisorSum" and len(a) in (2, 3) and all(part.rstrip()[-1:] == "&" for part in a[1:]):  # with #^2 &
        body, *condition = (re.sub(r"#1?", "(q8)", part.rstrip()[:-1]) for part in a[1:])
        return f"sumdiv({a[0]},q8,{f'if({condition[0]},{body},0)' if condition else body})"
    if name == "Subscript":
        raise Unreadable(name)
    if name == "Power" and len(a) == 2:
        return f"(({a[0]})^({a[1]}))"
    return shared(name, a)


def pari(name, a):
    if name == "stirling" and len(a) in (2, 3):
        return f"Stirling{2 if len(a) == 3 and a[2].strip() == '2' else 1}({a[0]},{a[1]})"
    if name == "if" and len(a) in (2, 3):
        return nested([(a[0], a[1])], a[2] if len(a) == 3 else "0")
    if name == "sqr" and len(a) == 1:
        return f"(({a[0]})^2)"
    if name in ("my", "local", "return", "for", "polcoeff", "polcoef", "Vec", "vector", "matrix", "O", "subst", "serlaplace"):
        raise Unreadable(name)
    return shared(name, a)


def maple(name, a):
    return None if name in ("if",) and len(a) != 3 else nested([(a[0], a[1])], a[2]) if name == "if" else shared(name, a)


def with_maple_conditions(text):
    """if(c,a,b) for "if c then a elif d then b else e fi" """
    text = re.sub(r"\bend\s+if\b|\bend\s+do\b", "fi", text)
    while match := re.search(r"\bif\b((?:(?!\bif\b).)*?)\bfi\b", text, re.DOTALL):
        inside = re.split(r"\b(then|elif|else)\b", match[1])
        words, pieces = inside[1::2], [piece.strip(" ;:\n") for piece in inside[::2]]
        if words[:1] != ["then"] or not all(pieces):
            raise Unreadable("an if")
        cases, last = [], "0"
        for i, word in enumerate(words):
            if word == "then":
                cases.append((pieces[i], pieces[i + 1]))
            elif word == "else":
                last = pieces[i + 1]
        written = last
        for condition, value in reversed(cases):
            written = f"IFF(({condition}),({value}),({written}))"
        text = text[:match.start()] + written + text[match.end():]
    return text.replace("IFF(", "if(")


class Clause:
    """name(args) = body, under a condition or None. All are trees"""

    def __init__(self, name, args, condition, body):
        self.name, self.args, self.condition, self.body = name, args, condition, body


MATHEMATICA_CLAUSE = re.compile(r"^\s*([A-Za-z]\w*)\s*\[([^\[\]]*_[^\[\]]*|[\d\s,]+)\]\s*(?:@@(.*?))?\s*(?::=|(?<![<>=!:])=(?!=))\s*(.+)$", re.DOTALL)
PATTERN = re.compile(r"([A-Za-z]\w*?)_(?:Integer|\?\w+)?(?:/.*)?$")
PARI_CLAUSE = re.compile(r"^\s*([A-Za-z]\w*)\s*\(([\w\s,]*)\)\s*=(?!=)\s*(.+)$", re.DOTALL)
MAPLE_CLAUSE = re.compile(r"^\s*([A-Za-z]\w*)\s*:=\s*(?:\(?([\w\s,]*)\)?\s*->|proc\s*\(([^()]*)\)\s*:?)\s*(.+)$", re.DOTALL)


def mathematica_pattern(text):
    """The tree of an argument: n for n_, and 0 for 0"""
    text = text.strip()
    if match := PATTERN.match(text):
        return "name", match[1]
    if text in ("_", ""):
        return "name", "_"
    return read_value(text)


def translated(text, translate):
    return read_value(with_calls(cleaned(text), translate))


def mathematica_clauses(program, translate=mathematica):
    program = re.sub(r"\n\s+", " ", program).replace("/;", "@@")
    program = re.sub(r"(?<=[\w)\]!])[ \t]+(?=[A-Za-z0-9(])", "*", program)
    for statement in parts(program, ";\n"):
        match = MATHEMATICA_CLAUSE.match(statement)
        if not match:
            continue
        name, arguments, condition, body = match.groups()
        body = re.sub(rf"^{name}\s*\[[^\[\]]*\]\s*=(?!=)\s*", "", body)  # f[n_] := f[n] = ..., which remembers it
        body, _, after = body.partition("@@")
        condition = after or condition
        try:
            yield Clause(name, [mathematica_pattern(argument) for argument in parts(arguments)],
                         condition and translated(condition, translate), translated(body.split("//")[0], translate))
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue


def pari_clauses(program, translate=pari):
    for statement in parts(program, ";\n"):
        match = PARI_CLAUSE.match(statement.strip().lstrip("{ "))
        if not match:
            continue
        name, arguments, body = match.groups()
        body = body.strip()
        if body[:1] == "{" and body[-1:] == "}":
            body = body[1:-1]
        body = body.strip(" ;")
        if body.count("}") > body.count("{"):
            body = body[:body.rindex("}")]
        try:
            yield Clause(name, [read_value(argument) for argument in parts(arguments)], None, translated(body.strip(" ;"), translate))
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue


def maple_clauses(program, translate=maple):
    program = re.sub(r"\s*\n\s*", " ", re.sub(r"#.*", "", program))
    program = re.sub(r"\boption remember\s*[;:,]?|\boption operator,\s*arrow\s*;?", " ", program).replace("`if`", "if")
    # the statements of a proc aren't apart from it
    for match in re.finditer(r"\b([A-Za-z]\w*)\s*:=\s*(?:\(([\w\s,]*)\)\s*->|proc\s*\(([^()]*)\)\s*(?:::\w+\s*;)?:?)", program):
        name, arguments = match[1], match[2] if match[2] is not None else match[3]
        rest = program[match.end():]
        end = re.search(r"\bend(?:\s+proc)?\s*(?=[:;]|$)", rest) if match[2] is None else None
        if match[2] is None and not end:
            continue
        body = rest[:end.start()] if end else parts(rest, ";:")[0]
        try:
            body = with_maple_conditions(re.sub(r"\bprocname\b", name, body)).strip(" ;:")
            yield Clause(name, [read_value(argument.split("::")[0]) for argument in parts(arguments)], None,
                         translated(body, translate))
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue


def programs_of(text):
    """[(function that reads the clauses, program)]"""
    blocks, language = [], None
    for line in text.splitlines():
        body = line[11:]
        if line[:2] in ("%t", "%p"):
            reads = mathematica_clauses if line[1] == "t" else maple_clauses
            if blocks and blocks[-1][0] is reads:
                blocks[-1][1].append(body)
            else:
                blocks.append((reads, [body]))
        elif line[:2] == "%o":
            if match := re.match(r"^\((\w[\w ./+]*)\)", body):
                language, body = match[1], body[match.end():]
                if language == "PARI":
                    blocks.append((pari_clauses, []))
            if language == "PARI":
                blocks[-1][1].append(body)
    for reads, lines in blocks:
        program = SIGNATURE.sub("", COMMENT.sub(" ", "\n".join(lines)))
        if len(program) <= LARGEST:
            yield reads, program


# ---- Mathematica's Table[T[n, k], {n, 0, 10}, {k, 0, n}] ----

def iterator(text):
    """(letter, first, last, step) for {k, 0, n}"""
    text = text.strip()
    if text[:1] != "{" or text[-1:] != "}":
        raise Unreadable("an iterator")
    items = parts(text[1:-1])
    if len(items) not in (2, 3, 4) or not re.fullmatch(r"[A-Za-z]\w*", items[0]):
        raise Unreadable("an iterator")
    if len(items) == 2:
        items.insert(1, "1")
    return items[0], *(translated(item, mathematica) for item in [*items[1:], "1"][:3])


def tables_in(program):
    """(the entry, the iterator of the rows, that of the columns) for each table with two of them"""
    program = re.sub(r"\n\s*", " ", program)
    program = re.sub(r"(?<=[\w)\]!])[ \t]+(?=[A-Za-z0-9(])", "*", program)
    for match in re.finditer(r"\bTable\s*\[", program):
        try:
            inside = parts(program[match.end():end_of(program, match.end() - 1) - 1])
            if len(inside) == 2 and (inner := re.match(r"\s*Table\s*\[", inside[0])):
                within = parts(inside[0][inner.end():end_of(inside[0], inner.end() - 1) - 1])
                if len(within) != 2:
                    continue
                inside = [within[0], inside[1], within[1]]
            if len(inside) == 3:
                yield translated(inside[0], mathematica), iterator(inside[1]), iterator(inside[2])
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue


# ---- the text of an entry ----

HEAD = re.compile(r"(?<![\w^\]*/+-])([A-Za-z]|A\d{6}|[Tt]ri|[Tt]riangle)[(\[]([^()\[\]=<>]{1,14}(?:, ?[^()\[\]=<>]{1,14})?)[)\]] *:?= *(?!=)")
CONDITION = re.compile(r"[\s,]*\(?(?:if|for|when|whenever|with)\s+(?=[\w(])")


def text_clauses(line):
    """What a line states, such as "T(n,k) = 0 if k > n, T(n,0) = 1" """
    line = oeis_closed_forms.SIGNED.sub("", line)
    for match in HEAD.finditer(line):
        try:
            arguments = [read_value(argument) for argument in parts(match[2])]
        except (Unreadable, RecursionError):
            continue
        text = line[match.end():match.end() + TOO_MUCH]
        while True:  # X = Y = Z
            reader = Reader(text)
            try:
                tree = reader.expression()
            except (Unreadable, RecursionError):
                break
            rest = reader.text[reader.at:]
            chained = re.match(r"\s*=(?!=)", rest)
            if not chained and not END.match(rest):
                break
            condition = None
            if start := CONDITION.match(rest):
                try:
                    condition, _ = read_value(rest[start.end():], whole=False)
                except (Unreadable, RecursionError):
                    pass
                if condition and not is_condition(condition):
                    condition = None
            yield Clause(match[1], arguments, condition, tree)
            if not chained:
                break
            text = rest[chained.end():]


def is_condition(tree):
    return tree[0] == "compare" or tree[0] == "call" and tree[1] in ("and", "or", "not")


PAIRS = [("n", "k"), ("n", "m"), ("m", "n"), ("i", "j"), ("r", "c"), ("k", "n"), ("j", "k"), ("m", "k"), ("x", "y")]
FORMULA_START = re.compile(r"(?<=[\s:=])(?=[(\d-]|[A-Za-z]+\(|[a-z]\b)")


def formulas_in_name(name):
    """The trees in two letters that a name ends with, or that come before "read by ...": "Triangle of 2^n*k, 0 <= k <= n" """
    name = re.split(r"[,;.]? *\(?(?:read|written|arranged) (?:by|in|as)\b|[,;]? (?:for|where|with) |[,;] ", name + " ")
    for piece in name:
        piece = piece.strip(" .,;")
        for match in FORMULA_START.finditer(" " + piece):
            try:
                tree = read_value((" " + piece)[match.start():])
            except (Unreadable, RecursionError):
                continue
            for pair in PAIRS:
                if names_in(tree) & set("nkmijrcxy") == set(pair) and tree[0] != "name" and not is_condition(tree):
                    yield Clause("", [("name", letter) for letter in pair], None, tree)
            break


# ---- from trees to the language of the calculator ----

MORE = {"max": "max", "min": "min", "gcd": "gcd", "GCD": "gcd", "xor": "xor", "XOR": "xor", "bitand": "bitand", "AND": "bitand",
        "bitor": "bitor", "OR": "bitor", "Max": "max", "Min": "min"}
# Triangles that others refer to, and that aren't in the table themselves because they are built in. In the language
BUILT_IN = {7318: "binomial(n,k)", 48993: "stirling2(n,k)", 8277: "stirling2(n,k)", 132393: "stirling1(n,k)",
            130534: "stirling1(n+1,k+1)", 48994: "(-1)^(n-k)*stirling1(n,k)", 8275: "(-1)^(n-k)*stirling1(n,k)", 12: "1",
            8292: "sum(j=0,k,(-1)^j*binomial(n+1,j)*(k-j)^n)", 1263: "binomial(n-1,k-1)*binomial(n,k-1)/k", 8279: "n!/(n-k)!",
            2260: "k", 2262: "k", 4736: "n-k+1", 25581: "n-k", 3989: "gcd(n,k)", 3991: "n*k", 51731: "if(n%k=0,1,0)",
            47999: "binomial(n,k)%2"}
STIRLING = {"Stirling_2": 2, "stirling_2": 2, "StirlingS2": 2, "Stirling2": 2, "S": 2, "S2": 2, "s2": 2, "Stirling_1": 1, "stirling_1": 1,
            "S1": 1, "s1": 1, "s": 1, "StirlingS1": 1}
LETTER = re.compile(r"(?<![A-Za-z])([nkjmi])(?![A-Za-z(])")


class Writer(oeis_closed_forms.Writer):
    """Writes the body of a clause for T(n,k). indices: what its variables are in the language"""

    def __init__(self, indices, name, functions, unsigned=False):
        super().__init__(unsigned=unsigned)
        self.indices = dict(indices)
        self.own = name
        self.functions = functions  # {name: [clauses]}

    def letter(self, index):
        used = {letter for name, text in self.indices.items() if name != index for letter in LETTER.findall(text)}
        free = [letter for letter in "jmi" if letter not in used]
        if not free:
            raise Unreadable("sums four deep")
        return free[0]

    def text(self, tree):
        if tree[0] == "compare":
            return f"({self.plain(tree[2])}{tree[1]}{self.plain(tree[3])})"
        if tree[0] == "%":
            return f"({super().text(tree)})"
        if tree[0] == "^" and tree[2][0] == "/" and tree[2][1] == ("number", 1) and polynomial(tree[2][2], None) is None:
            return f"root({self.plain(tree[1])},{self.plain(tree[2][2])})"  # x^(1/n)
        return super().text(tree)

    def plain(self, tree):
        text = self.text(tree)
        return text[1:-1] if tree[0] in ("compare", "%") else text

    def name(self, name):
        if name in self.indices:
            return self.indices[name]
        if len(name) == 2 and all(letter in self.indices for letter in name):  # nk is a product
            return "*".join(self.indices[letter] for letter in name)
        if name == "n" or name in self.functions and name not in ("e", "E"):
            raise Unreadable(f"the name {name}")
        return super().name(name)

    def call(self, name, arguments):
        if name == self.own and len(arguments) == 2:
            return f"T({','.join(map(self.plain, arguments))})"
        if len(arguments) == 2 and self.functions.get(name) == []:  # another triangle that has no formula, see known_triangles
            return f"{name}({','.join(map(self.plain, arguments))})"
        if name in self.functions and any(len(clause.args) == len(arguments) for clause in self.functions[name]):
            return self.inlined(name, arguments)
        if name in ("and", "or") and len(arguments) == 2 or name in MORE and len(arguments) >= 2:
            name, texts = MORE.get(name, name), list(map(self.plain, arguments))
            written = texts[0]
            for text in texts[1:]:
                written = f"{name}({written},{text})"
            return written
        if name == "not" and len(arguments) == 1:
            return f"not({self.plain(arguments[0])})"
        if name == "if" and len(arguments) == 3:
            return f"if({','.join(map(self.plain, arguments))})"
        if name in ("numerator", "denominator", "Numerator", "Denominator") and len(arguments) == 1:
            return f"{name.lower()}({self.plain(arguments[0])})"
        if name in ("lcm", "LCM") and len(arguments) == 2:
            a, b = (bracketed(self.text(argument)) for argument in arguments)
            return f"({a}*{b}/gcd({a},{b}))"
        if name in ("mod", "Mod") and len(arguments) == 2:
            return self.text(("%", *arguments))
        if name in ("isprime", "digitsum") and len(arguments) == 1 + (name == "digitsum"):
            return f"{name}({','.join(map(self.plain, arguments))})"
        if name in STIRLING and len(arguments) == 2:
            a, b = map(self.plain, arguments)
            sign = "" if STIRLING[name] == 2 or self.unsigned else f"(-1)^({a}-{bracketed(b, PRODUCT)})*"
            return f"({sign}stirling{STIRLING[name]}({a},{b}))" if sign else f"stirling{STIRLING[name]}({a},{b})"
        if name == "C" and len(arguments) == 1:
            raise Unreadable("the function C")
        if len(arguments) == 2 and len(name) == 1 and name != "C":
            raise Unreadable(f"the function {name}")
        return super().call(name, arguments)

    def inlined(self, name, arguments):
        """The value of another function that the entry defines, for these arguments"""
        if name in self.inside:
            raise Unreadable("another function that needs itself")
        texts = [bracketed(self.plain(argument)) if argument[0] != "compare" else self.text(argument) for argument in arguments]
        self.inside.add(name)
        before = self.indices
        try:
            clauses = [clause for clause in self.functions[name] if len(clause.args) == len(arguments)]
            written = None
            for clause in reversed(sorted(clauses, key=is_general)):
                indices, conditions = {}, []
                for argument, text in zip(clause.args, texts):
                    if argument[0] == "name" and argument[1] not in indices:
                        indices[argument[1]] = text
                    else:
                        self.indices = before | indices
                        conditions.append(f"{text}={self.plain(argument)}")
                # letters of this place that the other function doesn't know, but that sums in it may not use either
                self.indices = {f"@{i}": text for i, text in enumerate(before.values())} | indices
                if clause.condition:
                    conditions.append(self.plain(clause.condition))
                body = self.plain(clause.body)
                if not conditions:
                    written = body
                    continue
                condition = conditions[0]
                for other in conditions[1:]:
                    condition = f"and({condition},{other})"
                written = f"if({condition},{body},{'0' if written is None else written})"
            return f"({written})"
        finally:
            self.indices = before
            self.inside.discard(name)


def is_general(clause):
    """Are its arguments just different letters, and is there no condition?"""
    letters = [argument[1] for argument in clause.args if argument[0] == "name"]
    return len(letters) == len(clause.args) == len(set(letters) - {"_"}) + letters.count("_") and clause.condition is None


def variables_of(clause):
    """({name: what it is in n and k}, the conditions on n and k) for the arguments of a clause: T(n+1,k) has n-1 for its
    n, and T(n,n-1) has the condition k=n-1. Unreadable if they are more complicated."""
    indices, conditions = {}, []
    for argument, letter in zip(clause.args, "nk"):
        letters = names_in(argument)
        if not letters:
            value = polynomial(argument, None)
            if value is None:
                raise Unreadable("an argument")
            conditions.append(f"{letter}={value[0]}")
            continue
        if len(letters) > 1:
            raise Unreadable("an argument with two letters")
        name = letters.pop()
        value = polynomial(argument, name)
        if value is None or any(c.denominator != 1 for c in value):
            raise Unreadable("an argument")
        if name in indices:  # the letter is known already
            conditions.append(f"{letter}={Writer(indices, '', {}).plain(argument)}")
            continue
        if len(value) != 2 or value[1] != 1:
            raise Unreadable("an argument")
        shift = int(value[0])
        indices[name] = letter if not shift else f"({letter}{-shift:+d})"
    return indices, conditions


def uses(tree, name):
    return tree[0] == "call" and tree[1] == name and len(tree[2]) == 2 or any(uses(part, name) for part in parts_of(tree))


def written_clause(clause, functions, unsigned):
    """(conditions, formula) of a clause in the language, with n and k"""
    indices, conditions = variables_of(clause)
    writer = Writer(indices, clause.name or "@", functions, unsigned)
    if clause.condition:
        conditions.append(writer.plain(clause.condition))
    text = writer.plain(clause.body)
    if len(text) > LONGEST:
        raise Unreadable("too long")
    return conditions, text


def joined(conditions):
    written = conditions[0]
    for condition in conditions[1:]:
        written = f"and({written},{condition})"
    return written


def known_triangles(formulas):
    """{"A007318": [its clause]} for {7318: "binomial(n,k)"}, so that others can use A007318(n,k). Those with []
    in place of clauses are native without such a formula, and stay A007318(n,k) in the formulas of others."""
    known = {}
    for id, formula in formulas.items():
        try:
            known[f"A{id:06}"] = [Clause(f"A{id:06}", [("name", "n"), ("name", "k")], None, read_value(formula))]
        except (Unreadable, RecursionError):
            continue
    return known


BUILT_IN = known_triangles(BUILT_IN)


def with_known(clauses, known):
    """{name: [clauses]} of an entry, and of other triangles"""
    functions = {}
    for clause in clauses:
        if clause.name and len(clause.args) <= 4:
            functions.setdefault(clause.name, []).append(clause)
    return {**known, **functions}


def suggestions_from(clauses, known, unsigned=False):
    """The formulas of one program, or of the text of an entry, as fit_triangle wants them"""
    functions, found = with_known(clauses, known), []
    ready = []  # (name, conditions, formula, does it need other entries?)
    for clause in clauses:
        if len(clause.args) != 2:
            continue
        others = {name: clauses for name, clauses in functions.items() if name != clause.name}
        try:
            conditions, text = written_clause(clause, others, unsigned)
        except (Unreadable, RecursionError):
            continue
        ready.append((clause.name, conditions, text, "T(" in text))
    for name, conditions, text, recurrence in ready:
        # a formula under a condition such as "for n > 0" or "for 0 < k < n" may be the main one. One for k = 0 isn't
        if any(re.match(r"[nk]=", condition) for condition in conditions) or not LETTER.search(text):
            continue
        borders = []
        for other_name, others, value, other_recurrence in ready:
            if others and other_name in (name, "") and not (other_recurrence and not recurrence) and value != text:
                border = f"{joined(others)}?{value}"
                if border not in borders:
                    borders.append(border)
        found.append("|".join([" ".strip(), text, *borders[:MOST_BORDERS]]) if borders else text)
    return found


# ---- everything together ----

def table_suggestions(program, clauses, known):
    """The entries of tables, with the layouts that their iterators say, and these layouts"""
    functions = with_known(clauses, known)
    found, layouts = [], []
    for entry, (n, first_n, _, step_n), (k, first_k, last_k, step_k) in tables_in(program):
        start = polynomial(first_n, None)
        if start is None or start[0].denominator != 1 or step_n != ("number", 1) or step_k not in (
                ("number", 1), ("negative", ("number", 1))):
            continue
        try:
            columns = Writer({n: "n"}, "@", {})
            low, high = columns.plain(first_k), columns.plain(last_k)
            if "/" in high and "floor" not in high and "ceiling" not in high:
                high = f"floor({high})"
            row = int(start[0])
            if step_k == ("number", 1):
                layout, indices = f"rows {row} {low} {high}", {n: "n", k: "k"}
            else:  # k = low, low - 1, ..., high
                layout = f"rows {row} 0 {low}-{bracketed(high, PRODUCT)}"
                indices = {n: "n", k: f"({low}-k)"}
            if " " in low + high:
                continue
        except (Unreadable, RecursionError):
            continue
        if step_k == ("number", 1):
            layouts.append(layout)
        try:
            text = Writer(indices, "@", functions).plain(entry)
        except (Unreadable, RecursionError):
            continue
        if len(text) <= LONGEST:
            found.append(f"{layout}|{text}")
    return found, layouts


def wrapped(suggestion, function):
    """The same suggestion for the numerators or denominators"""
    pieces = suggestion.split("|")
    if len(pieces) == 1:
        return f"{function}({suggestion})"
    borders = [re.sub(r"\?(.*)$", rf"?{function}(\1)", border) for border in pieces[2:]]
    return "|".join([pieces[0], f"{function}({pieces[1]})", *borders])


UPPER = re.compile(r"\b[kmj] *<=? *|\b[kmj] *= *-?\w+ *(?:\.\.+|to) *|<= *[kmj] *<=? *")
LOWER = re.compile(r"\b(\d) *(<=?) *[kmj]\b|\b[kmj] *(>=?) *(\d)|\b[kmj] *= *(\d) *(?:\.\.|to)")
ROWS = re.compile(r"\bn *(>=?) *(\d)|\b(\d) *(<=?) *n\b|\bn *= *(\d)\b")


def layouts_in_text(text):
    """(first rows, first columns, last columns) that names, comments and formulas mention"""
    rows, low, high = [], [], []
    for line in text.splitlines():
        if line[:2] not in ("%N", "%F", "%C", "%e"):
            continue
        body = line[11:].translate(BRACKETS)
        for match in re.finditer(r"\b[TAa]\(n, ?(\d?\*?n(?:[+-]\d)?|\(?n(?:[+-]\d)?\)?/2)\)", body):  # the last one of a row
            last = re.sub(r"^(\d)n", r"\1*n", match[1])
            last = f"floor({last})" if "/" in last else last
            if last not in high:
                high.append(last)
        for match in ROWS.finditer(body):
            after, first, before, relation, exact = match.groups()
            number = int(first or before or exact) + ((after or relation) in (">", "<"))
            if number not in rows and number < 6:
                rows.append(number)
        for match in LOWER.finditer(body):
            before, less, greater, after, exact = match.groups()
            number = int(before or after or exact) + ((less or greater) in ("<", ">"))
            if number not in low and number < 6:
                low.append(number)
        for match in UPPER.finditer(body):
            try:
                reader = Reader(re.sub(r"^\(([^()]*)\)", r"floor(\1)", body[match.end():match.end() + 60]))
                tree = reader.expression()
                if names_in(tree) - {"n", "floor", "ceiling", "ceil", "Floor", "sqrt"} or "n" not in names_in(tree):
                    continue
                written = Writer({"n": "n"}, "@", {}).plain(tree)
            except (Unreadable, RecursionError):
                continue
            if match[0].rstrip().endswith("<"):
                written += "-1"
            elif "/" in written and "floor" not in written and "ceiling" not in written:
                written = f"floor({written})"
            if written not in high and len(written) < 60:
                high.append(written)
    return rows, low, high


def layouts(text, from_tables=()):
    """The ways to read the terms that make sense for an entry, the most likely first"""
    rows, low, high = layouts_in_text(text)
    name = next((line[11:] for line in text.splitlines() if line.startswith("%N")), "").lower()
    found = list(dict.fromkeys(from_tables))
    irregular = ["floor(n/2)", "2*n", "floor((n-1)/2)", "2*n-1", "floor((n+1)/2)", "2*n+1"] if "tabf" in text else []
    triangles = [f"rows {n} {k} {last}" for last in dict.fromkeys(["n", "n-1", *high[:6], "n+1", *irregular])
                 for n in dict.fromkeys([*rows[:3], 0, 1, 2]) for k in dict.fromkeys([*low[:2], 0, 1])]
    directions = ["up", "down"] if re.search(r"(?:upward|ascending|rising)", name) else ["down", "up"]
    arrays = [f"{way} {n} {k}" for way in directions for n, k in [(0, 0), (1, 1), (1, 0), (0, 1), (2, 1), (1, 2), (2, 2), (2, 0), (0, 2)]]
    if re.search(r"antidiagonal|array|table|diagonals", name) and "triang" not in name:
        found += arrays + triangles
    else:
        found += triangles[:MOST_LAYOUTS - len(arrays) - len(found)] + arrays
    return list(dict.fromkeys(found))[:MOST_LAYOUTS]


# Some entries say this once, about all of their formulas and programs
NOT_PROVED = re.compile(r"\bformulas (?:are|have) not (?:yet )?(?:been )?prove[dn]", re.IGNORECASE)


def suggestions(text, known=BUILT_IN):
    """(layouts, formulas) for an entry in the OEIS format. known: see known_triangles"""
    if NOT_PROVED.search(text):
        return [], []
    facts, _, _ = split_lines(text)
    names = {line[11:] for line in text.splitlines() if line.startswith("%N")}
    found, from_tables, stated = [], [], []
    for line in facts:
        for way in oeis_closed_forms.ways_to_read(line):
            stated += text_clauses(way)
            if line in names:
                found += suggestions_from(list(formulas_in_name(way)), known)
    found += suggestions_from(stated, known)
    if re.search(r"stirling|\bs1?\(", text, re.IGNORECASE):  # with or without signs, and not every entry says which
        found += suggestions_from(stated, known, unsigned=True)
    tables = []
    for reads, program in programs_of(text):
        try:
            clauses = list(reads(program))
        except (Unreadable, RecursionError):
            continue
        found += suggestions_from(clauses, known)
        if reads is mathematica_clauses:
            entries, ranges = table_suggestions(program, clauses, known)
            tables += entries
            from_tables += ranges
    if re.search(r"^%K .*\bfrac\b", text, re.MULTILINE):  # the formula is often only for the fraction
        name = next((line for line in text.splitlines() if line.startswith("%N")), "").lower()
        part = "denominator" if "denominator" in name else "numerator"
        found, tables = ([wrapped(formula, part) for formula in some] + some for some in (found, tables))
    return layouts(text, from_tables), list(dict.fromkeys(found))[:MOST_SUGGESTIONS] + list(dict.fromkeys(tables))[:6]
