"""Reads programs in Maple and Mathematica from OEIS entries into trees, which oeis_programs.py translates.

The programs are data: this never runs them. What it doesn't know is an Unreadable error, for that statement only.

Trees are tuples:
  ("number", 3)  ("name", "n")  ("text", "abc")
  ("+", a, b), also - * / ^ mod, and < <= > >= = <>    ("negative", a)  ("!", a)  ("and", a, b)  ("or", a, b)  ("not", a)
  ("call", f, [arguments])      f is a tree too
  ("item", l, [indices])        l[i] in Maple and l[[i]] in Mathematica. Without indices, all items, as in Maple's l[]
  ("list", [items])  ("set", [items])
  ("range", a, b)  ("repeat", a, b)  ("typed", a, t)    a..b, a$b and a::t in Maple, a;;b in Mathematica
  ("function", [names], body)   an arrow, a proc, or Mathematica's Function
  ("block", [statements])       the value of the last one
  ("if", [(condition, value), ...], the other value or None)
  ("assign", left, right)       right is ("assign", ...) again in f[n_] := f[n] = ...
  ("for", name, first, last, step, condition, block)
  ("pattern", name, test or None)   n_ and n_?EvenQ. ("when", a, condition) for a /; condition
  ("rule", a, b)                a -> b in Mathematica
"""

import re

from formula_trees import Unreadable

COMPARISONS = {"=": "=", "==": "=", "===": "=", "<>": "<>", "!=": "<>", "=!=": "<>", "<": "<", "<=": "<=", ">": ">", ">=": ">="}


class Tokens:
    """The pieces of a program, and which one is next. A line that ends is a piece too, where the language cares"""

    def __init__(self, pattern, text, lines=False):
        self.found, self.at, depth, place = [], 0, 0, 0
        for match in pattern.finditer(text):
            if text[place:match.start()].strip():
                raise Unreadable(f"the letters {text[place:match.start()].strip()[:10]}")
            place = match.end()
            token = match[0]
            if token.isspace():
                if lines and depth <= 0 and "\n" in token:
                    self.found.append("\n")
                continue
            depth += token in ("(", "[", "{", "[[") or 0
            depth -= token in (")", "]", "}") or 0
            self.found.append(token)
        if text[place:].strip():
            raise Unreadable(f"the letters {text[place:].strip()[:10]}")

    def peek(self, after=0):
        return self.found[self.at + after] if self.at + after < len(self.found) else ""

    def take(self):
        token = self.peek()
        if not token:
            raise Unreadable("the program ends too early")
        self.at += 1
        return token

    def accept(self, *tokens):
        if self.peek() in tokens and self.peek():
            return self.take()
        return None

    def expect(self, *tokens):
        if not self.accept(*tokens):
            raise Unreadable(f"{self.peek()!r} in place of {tokens[0]}")


def is_word(token):
    return bool(token) and (token[0].isalpha() or token[0] in "`_%" or token == "_")


# ---- Maple ----

MAPLE = re.compile(r"\s+|\d+(?:\.\d+(?!\.))?|[A-Za-z_]\w*|`[^`]*`|\"[^\"]*\"|->|:-|:=|::|\.\.+|<=|>=|<>|\*\*|%+|[-+*/^(){}\[\],;:=<>!$'|@.]")
MAPLE_WORDS = {"and", "or", "not", "mod", "then", "elif", "else", "fi", "end", "do", "od", "if", "for", "from", "to", "by", "while", "in",
               "union", "minus", "intersect", "proc", "local", "global", "option", "options", "return", "RETURN", "xor", "break", "next"}


class Maple:
    def __init__(self, text):
        self.tokens = Tokens(MAPLE, re.sub(r"#.*", "", text))

    def program(self):
        """Its statements. Those that can't be read are left out"""
        found, tokens = [], self.tokens
        while tokens.peek():
            start = tokens.at
            try:
                if tokens.accept(";", ":"):
                    continue
                statement = self.statement()
                if tokens.peek() and not tokens.accept(";", ":"):
                    raise Unreadable("a statement")
                found.append(statement)
            except Unreadable:
                tokens.at = start
                depth = 0
                while tokens.peek():
                    token = tokens.take()
                    if token in ("proc", "if", "do"):
                        depth += tokens.peek(-2) != "end"
                    elif token in ("fi", "od", "end"):
                        depth -= 1
                    elif token in (";", ":") and depth <= 0:
                        break
        return found

    def block(self, *ends):
        statements = []
        while self.tokens.peek() not in ends:
            if self.tokens.accept(";", ":"):
                continue
            statements.append(self.statement())
            if self.tokens.peek() not in (*ends, ";", ":"):
                raise Unreadable("a statement")
        return ("block", statements) if len(statements) != 1 else statements[0]

    def end(self, short, long):
        """fi, or end, or end if"""
        if not self.tokens.accept(short):
            self.tokens.expect("end")
            self.tokens.accept(long)

    def statement(self):
        tokens = self.tokens
        if tokens.accept("return", "RETURN"):
            if tokens.peek() in (";", ":", "fi", "end", "elif", "else"):
                raise Unreadable("an empty return")
            return "return", self.sequence()
        if tokens.peek() in ("for", "while"):
            return self.loop()
        if tokens.peek() == "if":
            return self.condition()
        left = self.sequence()
        if tokens.accept(":="):
            return "assign", left, self.statement() if tokens.peek() == "if" else self.sequence()
        return left

    def sequence(self):
        items = [self.expression()]
        while self.tokens.accept(","):
            items.append(self.expression())
        return items[0] if len(items) == 1 else ("sequence", items)

    def condition(self):
        tokens = self.tokens
        tokens.expect("if")
        cases, last = [], None
        while True:
            condition = self.expression()
            tokens.expect("then")
            cases.append((condition, self.block("elif", "else", "fi", "end")))
            if not tokens.accept("elif"):
                break
        if tokens.accept("else"):
            last = self.block("fi", "end")
        self.end("fi", "if")
        return "if", cases, last

    def loop(self):
        tokens, name = self.tokens, None
        first, last, step, condition = ("number", 1), None, ("number", 1), None
        if tokens.accept("for"):
            name = tokens.take()
            if tokens.accept("in"):
                raise Unreadable("a loop over a list")
        while word := tokens.accept("from", "to", "by", "while"):
            value = self.expression()
            if word == "from":
                first = value
            elif word == "to":
                last = value
            elif word == "by":
                step = value
            else:
                condition = value
        tokens.expect("do")
        body = self.block("od", "end")
        self.end("od", "do")
        return "for", name, first, last, step, condition, body

    def expression(self):
        before = self.tokens.at
        if self.tokens.peek() == "(" or is_word(self.tokens.peek()):  # an arrow
            names = self.names_before_arrow()
            if names is not None:
                return "function", names, self.expression()
            self.tokens.at = before
        return self.either()

    def names_before_arrow(self):
        tokens, names = self.tokens, []
        if tokens.accept("("):
            while not tokens.accept(")"):
                if not is_word(tokens.peek()) or tokens.peek() in MAPLE_WORDS:
                    return None
                names.append(tokens.take())
                if tokens.accept("::"):
                    tokens.take()
                if not tokens.accept(",") and tokens.peek() != ")":
                    return None
        else:
            names.append(tokens.take())
        return names if tokens.accept("->") else None

    def either(self):
        tree = self.both()
        while self.tokens.accept("or"):
            tree = "or", tree, self.both()
        return tree

    def both(self):
        tree = self.negated()
        while self.tokens.accept("and"):
            tree = "and", tree, self.negated()
        return tree

    def negated(self):
        return ("not", self.negated()) if self.tokens.accept("not") else self.repeated()

    def repeated(self):
        if self.tokens.accept("$"):  # $1..n
            return "all", self.comparison()
        tree = self.comparison()
        while self.tokens.accept("$"):
            tree = "repeat", tree, self.comparison()
        return tree

    def comparison(self):
        tree = self.range()
        while True:
            if self.tokens.accept("in"):
                tree = "in", tree, self.range()
            elif sign := self.tokens.accept("=", "<>", "<", "<=", ">", ">="):
                tree = COMPARISONS[sign], tree, self.range()
            else:
                return tree

    def range(self):
        tree = self.remainder()
        if self.tokens.peek().startswith("..") and self.tokens.take():
            return "range", tree, self.remainder()
        return tree

    def remainder(self):
        tree = self.sum()
        while self.tokens.accept("mod"):
            tree = "mod", tree, self.sum()
        return tree

    def sum(self):
        sign = self.tokens.accept("+", "-")
        tree = self.product()
        if sign == "-":
            tree = "negative", tree
        while sign := self.tokens.accept("+", "-", "union", "minus"):
            tree = sign, tree, self.product()
        return tree

    def product(self):
        tree = self.power()
        while sign := self.tokens.accept("*", "/", "intersect"):
            tree = sign, tree, self.power()
        return tree

    def power(self):
        tree = self.after(self.single())
        if self.tokens.accept("^", "**"):
            negative = self.tokens.accept("-")
            exponent = self.after(self.single())
            return "^", tree, ("negative", exponent) if negative else exponent
        return tree

    def arguments(self, end):
        items = []
        while not self.tokens.accept(end):
            items.append(self.expression())
            if not self.tokens.accept(",") and self.tokens.peek() != end:
                raise Unreadable("an argument")
        return items

    def after(self, tree):
        tokens = self.tokens
        while True:
            if tokens.accept("("):
                tree = "call", tree, self.arguments(")")
            elif tokens.accept("["):
                tree = "item", tree, self.arguments("]")
            elif tokens.accept("!"):
                tree = "!", tree
            elif tokens.accept("::"):
                tree = "typed", tree, self.single()
            elif tokens.accept(":-"):
                tree = "item", tree, [("name", tokens.take())]
            else:
                return tree

    def single(self):
        tokens = self.tokens
        token = tokens.take()
        if token[0].isdigit():
            if "." in token:
                raise Unreadable("a decimal number")
            return "number", int(token)
        if token == "(":
            if tokens.accept(")"):
                return "sequence", []
            tree = self.sequence()
            tokens.expect(")")
            return tree
        if token == "[":
            return "list", self.arguments("]")
        if token == "{":
            return "set", self.arguments("}")
        if token == "'":
            tree = self.expression()
            tokens.expect("'")
            return "quoted", tree
        if token == "-":
            return "negative", self.power()
        if token == "proc":
            return self.procedure()
        if token == "if":
            tokens.at -= 1
            return self.condition()
        if token[0] == '"':
            return "text", token[1:-1]
        if is_word(token) and token not in MAPLE_WORDS:
            return "name", token.strip("`") if token not in ("`+`", "`*`", "`<`", "`>`") else token
        raise Unreadable(f"{token!r}")

    def procedure(self):
        tokens, names = self.tokens, []
        tokens.expect("(")
        while not tokens.accept(")"):
            names.append(tokens.take())
            if tokens.accept("::"):
                self.after(self.single())
            if not tokens.accept(",") and tokens.peek() != ")":
                raise Unreadable("the arguments of a proc")
        if tokens.accept("::"):
            tokens.take()
        tokens.accept(";", ":")
        while tokens.accept("option", "options", "local", "global"):
            while tokens.peek() and not tokens.accept(";", ":"):
                tokens.take()
        body = self.block("end")
        tokens.expect("end")
        tokens.accept("proc")
        return "function", names, body


# ---- Mathematica ----

MATHEMATICA = re.compile(r"\s+|\d+(?:\.\d+)?|[A-Za-z$][A-Za-z0-9$]*(?:_+[A-Za-z]*)?|_+[A-Za-z]*|\"[^\"]*\"|\[\[|===|=!=|"
                         r":=|==|!=|<=|>=|&&|\|\||@@@|@@|//@|//\.|//|/@|/;|/\.|->|:>|;;|#\d*|%+|<>|\.\.|[-+*/^()\[\]{},;:=<>!?&@.|~]")
LOOSEST, POSTFIX, PURE, REPLACE, RULE, WHEN, EITHER, BOTH, NOT, COMPARE, SPAN, SUM, PRODUCT, SIGN, DOT, POWER, MARK, MAP, INFIX, APPLY = range(20)
BINARY = {"//": (POSTFIX, False), "/.": (REPLACE, False), "->": (RULE, True), ":>": (RULE, True), "/;": (WHEN, False), "||": (EITHER, False),
          "&&": (BOTH, False), **dict.fromkeys(COMPARISONS.keys() - {"=", "<>"}, (COMPARE, False)), ";;": (SPAN, False),
          "+": (SUM, False), "-": (SUM, False), "*": (PRODUCT, False), "/": (PRODUCT, False), ".": (DOT, False), "^": (POWER, True),
          "/@": (MAP, True), "@@": (MAP, True), "~": (INFIX, False), "@": (APPLY, True)}
NAMED = re.compile(r"([A-Za-z$][A-Za-z0-9$]*)?_+([A-Za-z]*)$")


class Mathematica:
    def __init__(self, text):
        text = re.sub(r"\\\[(\w+)\]", lambda match: {"Equal": "==", "LessEqual": "<=", "Rule": "->"}.get(match[1], " ? "), text)
        self.tokens = Tokens(MATHEMATICA, text, lines=True)

    def program(self):
        found, tokens = [], self.tokens
        while tokens.peek():
            start = tokens.at
            try:
                if tokens.accept(";", "\n"):
                    continue
                statement = self.statement()
                if tokens.peek() and not tokens.accept(";", "\n"):
                    raise Unreadable("a statement")
                found.append(statement)
            except Unreadable:
                tokens.at = start
                depth = 0
                while tokens.peek():
                    token = tokens.take()
                    depth += token in ("(", "[", "{")
                    depth += 2 * (token == "[[")
                    depth -= token in (")", "]", "}")
                    if token in (";", "\n") and depth <= 0:
                        break
        return found

    def skip_lines(self):
        while self.tokens.accept("\n"):
            pass

    def statement(self):
        left = self.expression(POSTFIX)
        if self.tokens.accept("=", ":="):
            self.skip_lines()
            return "assign", left, self.statement()
        return left

    def block(self, *ends):
        statements = []
        self.skip_lines()
        while self.tokens.peek() not in ends:
            statements.append(self.statement())
            self.skip_lines()
            if not self.tokens.accept(";") and self.tokens.peek() not in ends:
                raise Unreadable(f"{self.tokens.peek()!r} after an expression")
            self.skip_lines()
        return ("block", statements) if len(statements) != 1 else statements[0]

    def arguments(self, end):
        items = []
        while not self.tokens.accept(end):
            items.append(self.block(",", end))
            if not self.tokens.accept(",") and self.tokens.peek() != end:
                raise Unreadable("an argument")
        return items

    def expression(self, loosest):
        tokens = self.tokens
        left = self.start()
        while True:
            token = tokens.peek()
            if token == "&" and loosest <= PURE:
                tokens.take()
                left = "function", ["#1", "#2", "#3"], left
            elif token == "[" and loosest <= APPLY:
                tokens.take()
                left = "call", left, self.arguments("]")
            elif token == "[[" and loosest <= APPLY:
                tokens.take()
                left = "item", left, self.arguments("]")
                tokens.expect("]")
            elif token == "!" and loosest <= MARK and tokens.peek(1) != "=":
                tokens.take()
                left = "!", left
                if tokens.accept("!"):
                    left = "call", ("name", "Factorial2"), [left[1]]
            elif token == "?" and left[0] == "pattern":
                tokens.take()
                left = "pattern", left[1], self.expression(APPLY)
            elif token in BINARY and BINARY[token][0] >= loosest:
                strength, right_first = BINARY[token]
                tokens.take()
                self.skip_lines()
                left = self.joined(token, left, self.expression(strength + (not right_first)))
            elif loosest <= PRODUCT and self.starts_value(token):  # a product without a sign
                left = "*", left, self.expression(PRODUCT + 1)
            else:
                return left

    def starts_value(self, token):
        return bool(token) and (token[0].isalnum() or token[0] in "({#$_%" or token[0] == '"') and token != "\n"

    def joined(self, sign, a, b):
        if sign in COMPARISONS:
            if a[0] == "and" and a[2][0] in COMPARISONS:  # a < b < c
                return "and", a, (COMPARISONS[sign], a[2][2], b)
            if a[0] in COMPARISONS:
                return "and", a, (COMPARISONS[sign], a[2], b)
            return COMPARISONS[sign], a, b
        if sign == "//":
            return "call", b, [a]
        if sign == "@":
            return "call", a, [b]
        if sign == "/@":
            return "call", ("name", "Map"), [a, b]
        if sign == "@@":
            return "call", ("name", "Apply"), [a, b]
        if sign == "~":
            self.tokens.expect("~")
            return "call", b, [a, self.expression(INFIX + 1)]
        if sign == ".":
            return "call", ("name", "Dot"), [a, b]
        return {"/.": "replace", "->": "rule", ":>": "rule", "/;": "when", "||": "or", "&&": "and", ";;": "range"}.get(sign, sign), a, b

    def start(self):
        tokens = self.tokens
        token = tokens.take()
        if token == "-":
            return "negative", self.expression(SIGN)
        if token == "+":
            return self.expression(SIGN)
        if token == "!":
            return "not", self.expression(NOT)
        if token[0].isdigit():
            if "." in token:
                raise Unreadable("a decimal number")
            return "number", int(token)
        if token == "(":
            tree = self.block(")")
            tokens.expect(")")
            return tree
        if token == "{":
            return "list", self.arguments("}")
        if token[0] == "#":
            return "name", "#" + (token[1:] or "1")
        if token[0] == '"':
            return "text", token[1:-1]
        if match := NAMED.match(token):
            return "pattern", match[1] or "_", None
        if token[0].isalpha() or token[0] in "$%":
            return "name", token
        raise Unreadable(f"{token!r}")
