"""Reads PARI programs that make a whole list at once, and writes them as transforms for src/native/transforms.cpp. For
example, restricted_growth(terms(1,A000005(n)),terms(1,A000010(n))) comes from

    v999999 = rgs_transform(vector(up_to, n, [numdiv(n), eulerphi(n)]));
    A999999(n) = v999999[n];

suggestions(text, id, native) gives all that it finds. fit_formula then checks which of them gives the terms.

The programs are data, and never run: oeis_pari.py parses them, and also writes what is calculated from n alone as a
formula. The names of the helpers, such as DirInverse, stand for one transform each. A function that calls itself is only
known as the usual sum over divisors, for the Dirichlet inverse or root. Everything else is an error, so it gives nothing.
"""

import re

from oeis_code import pari, programs
from oeis_pari import N, TOO_LONG, ZERO, Program, Unreadable, Vector, Writer, either_of

HELPERS = [(re.compile(name, re.IGNORECASE), transform) for name, transform in [
    (r"rgs_transform$", "restricted_growth"), (r"ordinal_transform$", "ordinal"), (r"DirInverse(Correct)?$", "inverse_dirichlet"),
    (r"DirSqrt$", "dirichlet_root"), (r"MobiusTransform$|MoebiusTransform$", "moebius_transform")]]
MOST_PARTS = 12   # of a list for each n, such as [numdiv(n), eulerphi(n)]
TOO_MUCH = 1500   # characters


def helper(name):
    return next((transform for pattern, transform in HELPERS if pattern.match(name)), None)


def subtrees(tree):
    if isinstance(tree, (list, tuple)):
        yield tree
        for part in tree:
            yield from subtrees(part)


def calls_in(tree):
    return {part[1] for part in subtrees(tree) if part[:1] == ("call",)}


def replaced(tree, old, new):
    if tree == old:
        return new
    return type(tree)(replaced(part, old, new) for part in tree) if isinstance(tree, (list, tuple)) else tree


def without_unused(tree):
    """The last value of a block with one statement"""
    while tree[0] == "sequence" and len(tree[1]) == 1:
        tree = tree[1][0]
    return tree


class Lists:
    """What the functions and lists of a program stand for. first: the n of the first term"""

    def __init__(self, program, first):
        self.program, self.first = program, first
        self.functions, self.native = program.functions, program.native
        self.lists = {tree[1][1]: tree[2] for tree in program.statements if tree[0] == "assign" and tree[1][0] == "name"}
        self.inside = []

    # ---- does it need whole lists? ----

    def needs_lists(self, tree, seen=()):
        if any(part[:1] == ("index",) and part[1][0] == "name" and part[1][1] in self.lists for part in subtrees(tree)):
            return True
        return any(self.is_own(name) and (name in seen or self.needs_lists(self.functions[name][1], (*seen, name)))
                   for name in calls_in(tree))

    def is_own(self, name):
        """Is it calculated from the program, and not from the sequence with this name?"""
        match = re.fullmatch(r"A(\d{6})", name)
        return name in self.functions and not (match and name not in self.program.own_names and self.native(int(match[1])))

    # ---- values that depend on n alone ----

    def terms(self, tree, first):
        text = Writer().write(tree)
        if len(text) > TOO_MUCH:
            raise Unreadable("a formula that is too long")
        return f"terms({first},{text})"

    def parts(self, tree, known):
        """The numbers that are compared, as formulas. For a list that depends on a condition, that is one of them."""
        tree = without_unused(tree)
        try:
            return self.simple_parts(tree, dict(known))
        except Unreadable:  # such as a list only for n > 1
            translator = self.program.new_translator()
        if tree[0] == "sequence" and tree[1]:
            known = dict(known)
            *before, last = tree[1]
            for statement in before:
                translator.value(statement, known)
            return self.parts(last, known)
        if tree[0] == "list":
            return [part for item in tree[1] for part in self.parts(item, known)]
        if tree[0] == "call" and self.is_own(tree[1]) and tree[1] not in self.inside:
            names, body = self.functions[tree[1]]
            if len(names) == len(tree[2]):
                arguments = [translator.number(argument, known) for argument in tree[2]]
                self.inside.append(tree[1])
                try:
                    return self.parts(body, {name: value for (name, _), value in zip(names, arguments)})
                finally:
                    self.inside.pop()
        if tree[:2] == ("call", "if") and len(tree[2]) == 3:
            return self.either(translator.number(tree[2][0], known), *(self.parts(part, known) for part in tree[2][1:]))
        raise Unreadable("another kind of list")

    def simple_parts(self, tree, known):
        translator = self.program.new_translator()
        value = translator.value(tree, known)
        if isinstance(value, Vector):
            return [translator.number_of(item) for item in value.items]
        return [translator.number_of(value)]

    @staticmethod
    def either(condition, yes, no):
        """A number is never the same as a list, and lists of other lengths aren't either"""
        if len(yes) == len(no):
            return [either_of(condition, a, b) for a, b in zip(yes, no)]
        return [condition, *(either_of(condition, a, ZERO) for a in yes if a[0] != "number"),
                *(either_of(condition, ZERO, b) for b in no if b[0] != "number")]

    # ---- whole sequences ----

    def of_list(self, tree):
        """vector(up_to, n, f(n)), the name of a list, or a helper such as DirInverse with one"""
        tree = without_unused(tree)
        if tree[0] == "name" and tree[1] in self.lists and tree[1] not in self.inside:
            return self.guarded(tree[1], lambda: self.of_list(self.lists[tree[1]]))
        if tree[:2] == ("call", "vector") and len(tree[2]) == 3 and tree[2][1][0] == "name":
            _, (_, letter), body = tree[2]
            return self.of_function(replaced(body, ("name", letter), N) if letter != "n" else body, 1)
        if tree[0] == "call" and len(tree[2]) == 1 and (transform := helper(tree[1])):
            if transform == "restricted_growth":
                return f"restricted_growth({','.join(self.compared(tree[2][0]))})"
            if transform == "ordinal":
                parts = self.compared(tree[2][0])
                return f"ordinal({parts[0]})" if len(parts) == 1 else f"ordinal(restricted_growth({','.join(parts)}))"
            return f"{transform}({self.of_list(tree[2][0])})"
        raise Unreadable("another kind of list")

    def guarded(self, name, read):
        self.inside.append(name)
        try:
            return read()
        finally:
            self.inside.pop()

    def compared(self, tree):
        if tree[:2] != ("call", "vector") or len(tree[2]) != 3 or tree[2][1][0] != "name" or self.needs_lists(tree[2][2]):
            return self.mixed(tree)
        parts = self.parts(tree[2][2], {tree[2][1][1]: N})
        if len(parts) > MOST_PARTS:
            raise Unreadable("too many parts")
        return list(dict.fromkeys(self.terms(part, 1) for part in parts))

    def mixed(self, tree):
        """Lists of values, of which some come from whole lists: [A046523(n), v305800[n]]"""
        if tree[:2] == ("call", "vector") and len(tree[2]) == 3 and tree[2][1][0] == "name":
            letter, body = tree[2][1][1], without_unused(tree[2][2])
            if body[0] == "call" and self.is_own(body[1]) and body[2] == [("name", letter)] and len(self.functions[body[1]][0]) == 1:
                letter, body = self.functions[body[1]][0][0][0], without_unused(self.functions[body[1]][1])
            if body[0] == "list":
                return [self.of_function(replaced(part, ("name", letter), N), 1) for part in body[1]]
        return [self.of_list(tree)]

    def of_function(self, tree, first):
        """The sequence of the values of a tree with n"""
        tree = without_unused(tree)
        if not self.needs_lists(tree):
            return self.terms(self.program.new_translator().number(tree, {"n": N}), first)
        kind = tree[0]
        if kind == "index" and tree[1][0] == "name":
            return self.of_list(tree[1])
        if kind == "call" and tree[1] in ("numerator", "denominator") and len(tree[2]) == 1:
            root = self.of_function(tree[2][0], first)
            if not root.startswith("dirichlet_root("):
                raise Unreadable("another kind of fraction")
            return root if tree[1] == "numerator" else root.replace("dirichlet_root(", "dirichlet_root_denominators(", 1)
        if kind == "call" and tree[1] == "sumdiv":
            return self.of_divisors(tree)
        if kind == "call" and self.is_own(tree[1]) and tree[2] == [N]:
            return self.of_name(tree[1], first)
        if kind == "negative":
            return f"minus(terms({first},0),{self.of_function(tree[1], first)})"
        if kind == "binary" and tree[1] in ("+", "-"):
            return f"{'plus' if tree[1] == '+' else 'minus'}({','.join(self.of_function(part, first) for part in tree[2:])})"
        if kind == "binary" and tree[1] == "%" and tree[3][0] == "number":
            return f"modulo({self.of_function(tree[2], first)},{tree[3][1]})"
        raise Unreadable("something else with a list")

    def of_name(self, name, first):
        names, body = self.functions[name]
        if name in self.inside or len(names) != 1:
            raise Unreadable("a recursion")
        body = replaced(body, ("name", names[0][0]), N)
        read = self.of_recursion if name in calls_in(body) else lambda _, tree: self.of_function(tree, first)
        return self.guarded(name, lambda: read(name, body))

    def of_divisors(self, tree):
        """sumdiv(n, d, f(d) * g(n/d))"""
        over, letter, body = tree[2] if len(tree[2]) == 3 else (None, None, None)
        if over != N or body[:2] != ("binary", "*"):
            raise Unreadable("another kind of sum over divisors")
        return f"dirichlet({','.join(self.of_divisor(part, letter) for part in body[2:])})"

    def of_divisor(self, tree, letter):
        """The sequence f if the tree is f(d) or f(n/d)"""
        other = "binary", "/", N, letter
        if other in subtrees(tree):
            changed = replaced(tree, other, ("name", "d'"))
            if letter in subtrees(changed) or N in subtrees(changed):
                raise Unreadable("both of two divisors")
            return self.of_function(replaced(changed, ("name", "d'"), N), 1)
        if N in subtrees(tree):
            raise Unreadable("both a divisor and n")
        return self.of_function(replaced(tree, letter, N), 1)

    def of_recursion(self, name, body):
        """-sumdiv(n, d, if(d<n, f(n/d) * a(d), 0)) for the inverse, and (f(n) - sumdiv(n, d, if((d>1)&&(d<n), a(d) * a(n/d), 0))) / 2
        for the root. Around it are only the value for n = 1 and what remembers the values."""
        sums = [part for part in subtrees(body) if part[:2] == ("call", "sumdiv")]
        if len(sums) != 1 or len(sums[0][2]) != 3 or sums[0][2][0] != N:
            raise Unreadable("another recursion")
        _, letter, inner = sums[0][2]
        if inner[:2] != ("call", "if") or without_unused(inner[2][1])[:2] != ("binary", "*"):
            raise Unreadable("another recursion")
        factors = without_unused(inner[2][1])[2:]
        own = [factor for factor in factors if factor[0] == "call" and factor[1] == name]
        if len(own) == 2:
            halves = [part for part in subtrees(body) if part[:2] == ("binary", "/") and part[3] == ("number", 2)
                      and without_unused(part[2])[:2] == ("binary", "-") and without_unused(part[2])[3] == sums[0]]
            if len(halves) == 1:
                return f"dirichlet_root({self.of_function(without_unused(halves[0][2])[2], 1)})"
        elif len(own) == 1 and ("negative", sums[0]) in subtrees(body):
            return f"inverse_dirichlet({self.of_divisor(next(factor for factor in factors if factor != own[0]), letter)})"
        raise Unreadable("another recursion")

    # ---- the answers ----

    def answers(self):
        own = [name for name in self.program.own if name in self.program.own_names and len(self.functions[name][0]) == 1
               and self.needs_lists(("call", name, [N]))]
        if own:
            for name in own:
                yield lambda name=name: self.of_name(name, self.first)
            return
        for tree in self.program.statements:  # a program that only writes the list to a file
            for part in subtrees(tree):
                if part[:1] == ("call",) and helper(part[1]):
                    yield lambda part=part: self.of_list(part)


def suggestions(text, id, native):
    """The transforms from the PARI programs of an entry. text: the entry in the OEIS format, native: says if a sequence can be
    in them, given its number. The others are calculated as in the program."""
    offset = next((int(re.match(r"-?\d+", line[11:])[0]) for line in text.splitlines() if line.startswith("%O")), 0)
    own_names, functions, found = {"a", f"A{id:06}", f"a{id:06}", f"A{id}"}, {}, {}
    for translate, block in programs(text):
        if translate is not pari or len(block) > TOO_LONG:
            continue
        program = Program(block, own_names, native, functions)
        functions = program.functions
        for answer in Lists(program, offset).answers():
            try:
                transform = answer()
            except (Unreadable, RecursionError):
                continue
            if len(transform) <= TOO_MUCH:
                found.setdefault(transform)
    return list(found)
