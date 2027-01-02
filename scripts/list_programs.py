"""Reads Mathematica and PARI programs in OEIS entries that work with lists, such as the digits of a number:

  Table[Count[IntegerDigits[n], _?(# > 4 &)], {n, 0, 120}]       as count(x->x>4,digits(n,10))
  isok(k) = #Set(digits(k, 3)) == 1;                             as filter(x->len(unique(bits(x,3)))=1,from(1))

suggestions(text, offset, start) writes them in the language of src/native/digit_lists.cpp, and fit_search checks which one gives
the terms. The programs are data, and never run: this only translates those parts of the two languages that it knows, and
anything else is an Unreadable error. The Parsers of oeis_mathematica.py and oeis_pari.py make trees from the text. Those of
PARI become trees of the same kind as for Mathematica first, where the functions of PARI keep their names, in small letters.

What a program calculates step by step is done with the values of its variables: after x = x + 1, the name x stands for
x + 1, and a loop becomes while(...) or fold(...) on a list of what it changes. Return[...] and Break[...] set a flag.

In "top", a list of the first terms, such as Table[f[n], {n, 0, 120}], becomes one without an end.
"""

import re

import list_trees as trees
from formula_trees import Unreadable
from list_trees import N, binary, call, equal, function, is_list, let, negated, negative, new_name, num
from oeis_code import mathematica, programs
from oeis_mathematica import Parser as MathematicaParser
from oeis_mathematica import lines_of as mathematica_lines
from oeis_mathematica import most_slots, of
from oeis_pari import Parser as PariParser
from oeis_pari import lines_of as pari_lines

OUT = "name", "$out"    # what one step of a loop adds to the list of terms
LARGEST_PROGRAM = 2500  # characters
MOST_STEPS = 20000      # for one program
DONE, RESULT, LEFT = "$done", "$result", "$left"  # the names for what Return and Break do
# A PARI function that keeps its values: if(mapisdefined(memo, n, &v), v, v = ...; mapput(memo, n, v); (v)). Only the ... matters
REMEMBERED = re.compile(r"if\(mapisdefined\((\w+), *(\w+), *&(?:\w+)\), *(\w+), *\3 *= *(.*?); *mapput\(\1, *\2, *\3\); *\(?\3\)?\)", re.S)
ADDING = ("AppendTo", "Print", "print1", "print", "Sow", "listput", "Append")
SIGNS = {"Plus": "+", "Times": "*", "Subtract": "-", "Divide": "/", "Power": "^", "Mod": "%"}
COMPARED = {"<": "<", "<=": "<=", ">": ">", ">=": ">=", "Less": "<", "LessEqual": "<=", "Greater": ">", "GreaterEqual": ">="}
OTHER_SEQUENCES = {
    "Prime": 40, "PrimePi": 720, "EulerPhi": 10, "Fibonacci": 45, "LucasL": 32, "CatalanNumber": 108, "PartitionsP": 41, "PartitionsQ": 9,
    "MoebiusMu": 8683, "PrimeOmega": 1222, "PrimeNu": 1221, "BellB": 110, "prime": 40, "primepi": 720, "eulerphi": 10,
    "fibonacci": 45, "numbpart": 41, "moebius": 8683, "bigomega": 1222, "omega": 1221, "numdiv": 5, "sqrtint": 196,
}
CONSTANT_DIGITS = {
    ("Pi", 10): 796, ("E", 10): 1113, ("EulerGamma", 10): 1620, ("GoldenRatio", 10): 1622,
    ("Sqrt2", 10): 2193, ("Log2", 10): 2162, ("Pi", 2): 4601, ("E", 2): 4593, ("Sqrt2", 2): 4539,
}
LISTABLE = {"Sqrt", "PolygonalNumber", "IntegerDigits", "IntegerLength", "DigitCount", "DigitSum", "IntegerReverse", "PrimeQ", "Prime", "EulerPhi", "Fibonacci", "Plus", "Times",
            "Subtract", "Divide", "Power", "Minus", "Mod", "Floor", "Factorial", "Boole", "PrimePi", "PrimeOmega", "PrimeNu", "DivisorSigma",
            "Abs", "LucasL", "CatalanNumber", "BitXor", "BitAnd", "BitOr", "GCD", "LCM", "Quotient", "Binomial", "MoebiusMu", "PartitionsP",
            "IntegerExponent", "Sign", "IntegerString", "EvenQ", "OddQ", "NextPrime", "ThueMorse"}
SAME = {"Evaluate", "Identity", "N", "Simplify", "FullSimplify", "Expand", "Quiet", "Boole", "ReleaseHold", "Compile", "Column", "Vec", "Col", "vecextract_",
        "List_", "Sequence", "ParallelEvaluate", "Hold", "Unevaluated", "SparseArray", "Normal", "Vecsmall", "Echo", "abs_", "Chop", "RootReduce",
        "ToExpression", "eval", "ToString", "Str", "Characters", "StringSplit", "strjoin", "Strchr_", "StringJoin_"}


ENDLESS = num(10**18)  # for a loop that always stops before


class Delayed:
    """A name for a list that is calculated only where it is needed, because it may have to be one without an end"""

    def __init__(self, tree, env):
        self.tree, self.env = tree, env


class Closure:
    """f[x_] := body, or f(x) = body in PARI"""

    def __init__(self, parameters, body, conditions=()):
        self.parameters, self.body, self.conditions = parameters, body, conditions


class Recursive:
    """a[n_] := a[n] = ... with its first values: {1: tree}"""

    def __init__(self, parameter, body, first):
        self.parameter, self.body, self.first = parameter, body, first


def head_of(tree):
    return tree[1][1] if tree[0] == "of" and tree[1][0] == "name" else None


def numbers_in(tree):
    return num(1) if tree is None else tree


def both(*conditions):
    return call("and", *conditions)


def names_set(tree, found=None):
    """The names that a statement changes, without those in functions"""
    found = [] if found is None else found
    if isinstance(tree, list):
        for part in tree:
            names_set(part, found)
    elif isinstance(tree, tuple) and tree and tree[0] == "of":
        head, arguments = head_of(tree), tree[2]
        if head == "Function":
            return found
        if head in ("Return", "return"):
            found += [name for name in (DONE, RESULT) if name not in found]
        elif head in ("Break", "break"):
            found += [LEFT] * (LEFT not in found)
        elif head in ("Set", "AppendTo", "PrependTo", "listput"):
            target = arguments[0]
            while head_of(target) == "Part":
                target = target[2][0]
            for one in target[2] if head_of(target) == "List" else [target]:
                if one[0] == "name" and one[1] not in found:
                    found.append(one[1])
        for part in arguments[1:] if head in ("sum", "prod") else arguments:  # without i in sum(i = 1, ...)
            names_set(part, found)
        if tree[1][0] == "of":
            names_set(tree[1], found)
    return found


def uses_name(tree, name):
    if isinstance(tree, list):
        return any(uses_name(part, name) for part in tree)
    return tree == ("name", name) or isinstance(tree, tuple) and len(tree) > 1 and tree[0] == "of" and (uses_name(tree[1], name) or uses_name(tree[2], name))


def contains(tree, heads):
    if isinstance(tree, list):
        return any(contains(part, heads) for part in tree)
    return tree[0] == "of" and (head_of(tree) in heads or contains(tree[2], heads) or contains(tree[1], heads)) if isinstance(tree, tuple) and tree else False


def statements_of(tree):
    return tree[2] if head_of(tree) == "CompoundExpression" else [tree]


def sequence(statements):
    return of("CompoundExpression", *statements)


class Reader:
    """env gives each name a tree, a Delayed, a Closure, a Recursive, or a Python function of trees"""

    def __init__(self, offset):
        self.offset = offset
        self.steps = 0
        self.recursive = []  # the functions that are being read, with what they are called with

    # ---- values ----

    def ev(self, tree, env):
        self.steps += 1
        if self.steps > MOST_STEPS:
            raise Unreadable("a long program")
        if tree is None:
            raise Unreadable("nothing")
        kind = tree[0]
        if kind == "number":
            return num(tree[1])
        if kind == "tree":
            return tree[1]
        if kind == "text":
            text = tree[1].strip('"')
            if not text.isdigit() and text:
                raise Unreadable("a text")
            return "list", [num(int(digit)) for digit in text]
        if kind == "slot":
            kind, tree = "name", ("name", f"#{tree[1]}")
        if kind == "name":
            return self.name(tree[1], env)
        if kind != "of":
            raise Unreadable(f"a {kind}")
        head = head_of(tree)
        if head is None:
            return self.applied(tree[1], [self.ev(part, env) for part in tree[2]], env)
        if isinstance(value := env.get(head), (Closure, Recursive)) or callable(value):
            return self.of_user(head, [self.ev(part, env) for part in tree[2]], env)
        if method := getattr(self, f"read_{head}", None):
            return method(env, *tree[2])
        if head.startswith("$"):
            raise Unreadable(head)
        return self.call(head, [self.ev(part, env) for part in tree[2]])

    def name(self, name, env):
        if name in env:
            value = env[name]
            if isinstance(value, Delayed):
                return self.ev(value.tree, value.env)
            if not isinstance(value, tuple):
                raise Unreadable("a function as a value")
            return value
        if name in ("True", "False"):
            return num(int(name == "True"))
        if name in ("Null", "Nothing"):
            return "list", []
        if name in ("oo", "Infinity"):
            return ENDLESS
        raise Unreadable(f"the name {name}")

    def of_user(self, name, arguments, env):
        value = env[name]
        if callable(value):
            return value(*arguments)
        if isinstance(value, Recursive):
            return "earlier", binary("+", arguments[0], ("var", "$shift"))
        if name in self.recursive:
            raise Unreadable("a function that uses itself")
        names, body = value.parameters, value.body
        given = [name for name in names]
        if len(arguments) > len(given):
            raise Unreadable("a function with other arguments")
        defaults = [default for _, default in given[len(arguments):] if default is not None]  # calculated when the others are known
        if len(arguments) + len(defaults) != len(given):
            raise Unreadable("a function with other arguments")
        self.recursive.append(name)
        try:
            return self.bound([name for name, _ in given], arguments, body, env, defaults)
        except Unreadable:
            if re.fullmatch(r"A\d{6}", name) and len(arguments) == 1:
                return "term", int(name[1:]), arguments[0]
            raise
        finally:
            self.recursive.pop()

    def bound(self, names, values, body, env, defaults=()):
        """The body with these values for the names. defaults: trees of the program for the last ones"""
        def go(i, env):
            if i == len(names):
                return self.value_of(body, env)
            return let(values[i] if i < len(values) else self.ev(defaults[i - len(values)], env), lambda value: go(i + 1, {**env, names[i]: value}))
        return go(0, env)

    def applied(self, f, arguments, env):
        """A function of Mathematica, as a tree, for trees of the other kind"""
        if f[0] == "name":
            if f[1] in env:
                return self.of_user(f[1], arguments, env) if not isinstance(env[f[1]], tuple) else self.ev(f, env)
            if getattr(self, f"read_{f[1]}", None):
                return self.ev(("of", f, [("tree", argument) for argument in arguments]), env)
            return self.call(f[1], arguments)
        if head_of(f) == "Function":
            if len(f[2]) == 1:
                names = [f"#{i + 1}" for i in range(most_slots(f[2][0]))]
                body = f[2][0]
            else:
                parameters, body = f[2][0], f[2][-1]
                names = [name[1] for name in (parameters[2] if head_of(parameters) == "List" else [parameters])]
            if len(names) > len(arguments):
                raise Unreadable("a function with other arguments")
            return self.bound(names, arguments[:len(names)], body, env)
        if f[0] == "of" and head_of(f):  # Select[c][list], and GreaterThan[3][x]
            given = [("tree", argument) for argument in arguments]
            if head_of(f) in ("Select", "Count", "Map", "Cases", "MemberQ", "AllTrue", "AnyTrue", "FreeQ"):
                return self.ev(("of", f[1], [*given, *f[2]] if head_of(f) != "Map" else [*f[2], *given]), env)
            others = {"GreaterThan": ">", "LessThan": "<", "GreaterEqualThan": ">=", "LessEqualThan": "<=", "EqualTo": "=="}
            if head_of(f) in others:
                return self.ev(of(others[head_of(f)], *given, *f[2]), env)
        raise Unreadable("another kind of function")

    def function(self, f, env, *lists):
        """A function as a tree of the language. lists: which of its arguments are lists"""
        return function(lambda *names: self.applied(f, list(names), env), lists or (False,))

    # ---- statements ----

    def value_of(self, tree, env):
        """The value of a body, which can have several statements"""
        statements = statements_of(tree)
        if len(statements) == 1 and not contains(tree, ("Return", "return")):
            tree = statements[0]
            head = head_of(tree)
            if head in ("Module", "Block", "With", "my", "local", "DynamicModule"):
                return self.ev(tree, env)
            if head == "Set" and tree[2][0][0] == "name":
                return self.ev(tree[2][1], env)
            if head in ("If", "if") and len(tree[2]) > 1:
                return self.ev(tree, env)
            return self.with_sets(tree, env, lambda tree, env: self.ev(tree, env))
        if not statements:
            return "list", []
        first, rest = statements[0], statements[1:]
        if head_of(first) in ("Return", "return") and not rest:
            return self.value_of(first[2][0], env) if first[2] else num(0)
        if head_of(first) in ("Module", "Block", "my") and not rest:
            return self.ev(first, env)
        if contains(first, ("Return", "return")):
            head, arguments = head_of(first), first[2]
            if head in ("If", "if") and len(arguments) >= 2 and not names_set(arguments[0]):
                ends = [bool(part) and head_of(statements_of(part)[-1]) in ("Return", "return") for part in arguments[1:3]]
                if not rest or ends[0]:  # If[c, Return[x]]; rest
                    other = arguments[2:3] + rest
                    return self.condition(self.ev(arguments[0], env), lambda: self.value_of(arguments[1], env),
                                          lambda: self.value_of(sequence([s for part in other for s in statements_of(part)]), env))
            start = {**env, DONE: num(0), RESULT: num(0)}
            return self.after(first, start, lambda env: call("if", env[DONE], env[RESULT], self.value_of(sequence(rest), env) if rest else num(0)))
        if not rest:
            return self.value_of(first, env)
        return self.after(first, env, lambda env: self.value_of(sequence(rest), env))

    def condition(self, condition, yes, no):
        if condition[0] == "num":
            return yes() if condition[1] else no()
        return call("if", condition, yes(), no())

    def with_sets(self, tree, env, then):
        """then(tree, env), after what is set inside of an expression, such as in While[(s = f[k]) != 2, k++]"""
        found = []

        def without(part):
            if not isinstance(part, tuple) or part[0] != "of":
                return part
            head = head_of(part)
            if head in ("Function", "Table", "Module", "Block", "With", "Sum", "Product", "Select", "my", "While", "Do", "For", "sum", "prod", "for", "forprime", "while", "CompoundExpression", "If", "if"):
                return part
            if head == "Set" and part[2][0][0] == "name":
                found.append(part)
                return part[2][0]
            return part[0], without(part[1]) if part[1][0] == "of" else part[1], [without(one) for one in part[2]]

        changed = without(tree)
        if not found:
            return then(tree, env)
        if head_of(tree) == "Set":
            return then(tree, env)
        return self.after(sequence(found), env, lambda env: then(changed, env))

    def after(self, tree, env, then):
        """then(env) after a statement, as a tree"""
        self.steps += 1
        if self.steps > MOST_STEPS:
            raise Unreadable("a long program")
        statements = statements_of(tree)
        if len(statements) != 1:
            if not statements:
                return then(env)
            first, rest = statements[0], sequence(statements[1:])
            if statements[1:] and contains(first, ("Return", "return", "Break", "break")):
                flags = [name for name in (DONE, LEFT) if name in names_set(first)]
                rest = of("If", ("tree", None, flags), of("Null"), rest)
            return self.after(first, env, lambda env: self.after(rest, env, then))
        tree = statements[0]
        head, arguments = head_of(tree), tree[2] if tree[0] == "of" else []
        if head in ("Set", "my", "local"):
            return self.after_set(head, arguments, env, then)
        if head in ("AppendTo", "PrependTo", "listput"):
            name = arguments[0][1]
            old, new = self.name(name, env), ("list", [self.ev(arguments[1], env)])
            return let(call("join", *((new, old) if head == "PrependTo" else (old, new))), lambda value: then({**env, name: value}))
        if head in ("Return", "return"):
            value = self.value_of(arguments[0], env) if arguments else num(0)
            return let(value, lambda value: then({**env, RESULT: value, DONE: num(1)}))
        if head in ("Break", "break"):
            return then({**env, LEFT: num(1)})
        if head in ("If", "if"):
            condition = arguments[0]
            if condition[0] == "tree" and condition[1] is None:
                value = call("or", *[env[flag] for flag in condition[2]])
                return self.after_choice(value, arguments[1:], env, then)
            return self.with_sets(condition, env, lambda condition, env: self.after_choice(self.ev(condition, env), arguments[1:], env, then))
        if head in ("While", "while", "For", "Do", "for", "forstep", "forprime", "fordiv", "until", "Until"):
            return self.after_loop(head, arguments, env, then)
        if head in ("Module", "Block"):
            return self.after(arguments[1], self.with_locals(arguments[0], env), then)
        if names_set(tree):
            return self.with_sets(tree, env, lambda _, env: then(env))
        return then(env)

    def after_set(self, head, arguments, env, then):
        if head != "Set":  # my(a, b = 2)
            pairs = [part[2] if head_of(part) == "Set" else (part, None) for part in arguments]
        else:
            pairs = [arguments]

        def go(i, env):
            if i == len(pairs):
                return then(env)
            target, value = pairs[i]
            if value is None:
                return go(i + 1, {name: old for name, old in env.items() if name != target[1]} | {target[1]: num(0)})
            if target[0] == "of" and head_of(target) not in ("Part", "List", None):  # f[x_] := ...
                return go(i + 1, self.defined(target, value, env))
            if head_of(value) == "Function" or target[0] == "name" and value[0] == "name" and value[1] not in env:
                return go(i + 1, {**env, target[1]: lambda *values: self.applied(value, list(values), env)})
            if head_of(target) == "List":
                names = target[2]
                return let(self.value_of(value, env), lambda whole: go(i + 1, {
                    **env, **{name[1]: whole[1][j] if whole[0] == "list" else call("at", whole, num(j + 1)) for j, name in enumerate(names)}}))
            if head_of(target) == "Part":
                name, places = target[2][0], target[2][1:]
                if name[0] != "name" or len(places) != 1:
                    raise Unreadable("a change inside of a list")
                changed = call("put", self.name(name[1], env), self.ev(places[0], env), self.value_of(value, env))
                return let(changed, lambda value: go(i + 1, {**env, name[1]: value}))
            if target[0] != "name":
                raise Unreadable("a value for something else")
            return let(self.value_of(value, env), lambda value: go(i + 1, {**env, target[1]: value}))

        return go(0, env)

    def after_choice(self, condition, parts, env, then):
        """If with statements: each name that changes gets a choice between its two values"""
        names = names_set([part for part in parts if part is not None])
        if condition[0] == "num":
            chosen = parts[0 if condition[1] else 1] if len(parts) > 1 or condition[1] else None
            return then(env) if chosen is None else self.after(chosen, env, then)
        if not names:
            return then(env)
        start = {**env, **{name: num(0) for name in names if name not in env}}
        pack = lambda env: env[names[0]] if len(names) == 1 else ("list", [env[name] for name in names])
        results = [self.after(part, start, pack) if part is not None else pack(start) for part in [*parts, None][:2]]
        if len(names) == 1:
            return let(call("if", condition, *results), lambda value: then({**env, names[0]: value}))
        whole = let(call("if", condition, *results), lambda state: then({**env, **self.unpacked(names, state, start)}))
        return whole

    def unpacked(self, names, state, like):
        found = {}
        for i, name in enumerate(names):
            found[name] = state[1][i] if state[0] == "list" else call("at", state, num(i + 1))
            if like.get(name) and isinstance(like[name], tuple) and is_list(like[name]):
                found[name] = call("take", found[name], call("len", found[name]))  # so that it is known to be a list
        return found

    def after_loop(self, head, arguments, env, then):
        if head in ("for", "forstep", "forprime", "fordiv"):
            name = arguments[0][2][0] if head_of(arguments[0]) == "Set" else arguments[0]
            first = arguments[0][2][1] if head_of(arguments[0]) == "Set" else None
            if head == "fordiv":
                source = of("divisors", arguments[0])
                name = arguments[1]
            elif head == "forprime":
                source = of("Select", of("Range", first, arguments[1]), ("name", "PrimeQ"))
            else:
                source = of("Range", first, arguments[1], *([arguments[2]] if head == "forstep" else []))
            head, arguments = "Do", [arguments[-1], of("List", name, source)]
        if head == "Until":
            head = "until"
        flags = (DONE, LEFT)
        if head == "Do" and len(arguments) == 2 and any(flag in names_set(arguments[0]) for flag in flags) and head_of(arguments[1]) == "List":
            index, *bounds = arguments[1][2]
            if len(bounds) == 1 and head_of(bounds[0]) == "Range" and len(bounds[0][2]) == 2:
                bounds = bounds[0][2]
            if index[0] == "name" and len(bounds) in (1, 2) and not is_list(self.ev(bounds[0], env)):  # without what comes after the end
                first, last = bounds if len(bounds) == 2 else (("number", 1), bounds[0])
                return let(self.ev(last, env), lambda last: self.after(of("Set", index, first), env, lambda env: self.after_loop("While", [
                    of("<=", index, ("tree", last)) if last != ENDLESS else ("number", 1),
                    sequence([*statements_of(arguments[0]), of("Set", index, of("Plus", index, ("number", 1)))])], env, then)))
        names = [name for name in names_set(arguments) if name != LEFT]
        index = None
        if head == "Do":
            if len(arguments) > 2:
                return self.after_loop("Do", [of("Do", arguments[0], *arguments[2:]), arguments[1]], env, then)
            index, source = self.iterator(arguments[1], env)
            names = [name for name in names_set(arguments[0]) if name not in (LEFT, index)]
        if not names:
            return then(env)
        ends_early = DONE in names or LEFT in names_set(arguments)
        kept = names + [LEFT] * (LEFT in names_set(arguments))
        start = {**env, **{name: num(0) for name in kept if name not in env or name == LEFT}}
        if any(not isinstance(start[name], tuple) for name in kept):
            raise Unreadable("a function that changes in a loop")
        stop = call("or", *[("var", flag) for flag in (DONE, LEFT) if flag in kept]) if ends_early else None
        lists = [is_list(start[name]) for name in kept]

        def pack(env):
            return env[kept[0]] if len(kept) == 1 else ("list", [env[name] for name in kept])

        def inside(state):
            if len(kept) == 1:
                return {**env, kept[0]: state}
            return {**env, **self.unpacked(kept, state, start)}

        def leaving(state):
            values = inside(state)
            return call("or", *[values[flag] for flag in (DONE, LEFT) if flag in kept])

        state_is_list = len(kept) > 1 or lists[0]
        if head == "Do":
            def step(state, i):
                after = self.after(arguments[0], {**inside(state), index: i}, pack)
                return call("if", leaving(state), state, after) if stop else after
            result = call("fold", function(step, (state_is_list, trees.has_lists(source))), pack(start), source)
            return let(result, lambda state: then(inside(state)))

        if head == "For":  # For[start, condition, step, body]
            return self.after(arguments[0], env, lambda env: self.after_loop(
                "While", [arguments[1], sequence([*(statements_of(arguments[3]) if len(arguments) > 3 else []), *statements_of(arguments[2])])], env, then))
        if head == "until":
            return self.after(arguments[1], env, lambda env: self.after_loop("While", [of("Not", arguments[0]), arguments[1]], env, then))
        *before, condition = statements_of(arguments[0])
        body = arguments[1] if len(arguments) > 1 else sequence([])

        def holds(state):
            return self.after(sequence(before), inside(state), lambda env: self.with_sets(
                condition, env, lambda condition, env: self.ev(condition, env)))

        def step(state):
            return self.after(sequence(before), inside(state), lambda env: self.with_sets(
                condition, env, lambda _, env: self.after(body, env, pack)))

        goes_on = function(lambda state: both(negated(leaving(state)), holds(state)) if stop else holds(state), (state_is_list,))
        steps = function(step, (state_is_list,))
        if len(kept) == 1 and steps[2] == ("bin", "+", ("var", steps[1][0]), num(1)):
            result = call("least", ("fn", goes_on[1], negated(goes_on[2])), pack(start))
        else:
            result = call("while", goes_on, steps, pack(start))
        return let(result, lambda state: self.after(sequence(before), inside(state), lambda env: self.with_sets(
            condition, env, lambda _, env: then(env))))

    def defined(self, target, value, env):
        """env with f[x_] := value"""
        name, parameters = head_of(target), target[2]
        if name == "Condition":
            raise Unreadable("a definition with a condition")
        if all(part[0] == "number" for part in parameters) and len(parameters) == 1:  # a[1] = 2
            old = env.get(name)
            first = dict(old.first) if isinstance(old, Recursive) else {}
            first[parameters[0][1]] = self.ev(value, env)
            if isinstance(old, Recursive):
                return {**env, name: Recursive(old.parameter, old.body, first)}
            if isinstance(old, Closure):
                return {**env, name: Recursive(old.parameters[0][0], old.body, first)}
            return {**env, name: Recursive(None, None, first)}
        names = []
        for i, part in enumerate(parameters):
            if head_of(part) == "PatternTest":
                part = part[2][0]
            if head_of(part) == "List" and all(one[0] == "blank" and one[1] for one in part[2]):  # f[{a_, b_}] := ...
                names.append((f"$list{i}", None))
                value = sequence([of("Set", of("List", *[("name", one[1]) for one in part[2]]), of("Evaluate", ("name", f"$list{i}"))), *statements_of(value)])
                continue
            if part[0] == "default":
                names.append((part[1], part[2]))
                continue
            if part[0] != "blank" or part[1] is None:
                raise Unreadable("a pattern for an argument")
            names.append((part[1], None))
        if head_of(value) == "Set" and head_of(value[2][0]) == name:  # a[n_] := a[n] = ...
            value = value[2][1]
        old = env.get(name)
        if isinstance(old, Recursive) or contains(value, (name,)):
            if len(names) != 1:
                raise Unreadable("a recurrence with more arguments")
            return {**env, name: Recursive(names[0][0], value, old.first if isinstance(old, Recursive) else {})}
        return {**env, name: Closure(names, value)}

    def with_locals(self, locals, env):
        for part in locals[2]:
            name = part[2][0] if head_of(part) == "Set" else part
            if name[0] == "name" and head_of(part) != "Set":
                env = {old: value for old, value in env.items() if old != name[1]}
        return env

    def read_Module(self, env, locals, body):
        env = self.with_locals(locals, env)
        sets = [part for part in locals[2] if head_of(part) == "Set"]
        if not sets:
            return self.value_of(body, env)
        return self.after_set("my", sets, env, lambda env: self.value_of(body, env))

    read_Block = read_With = read_DynamicModule = read_Module

    def read_CompoundExpression(self, env, *statements):
        return self.value_of(sequence(list(statements)), env)

    def read_Set(self, env, target, value):
        return self.value_of(value, env)

    def read_Return(self, env, value):
        return self.value_of(value, env)

    def read_If(self, env, condition, yes, no=None, *_):
        return self.with_sets(condition, env, lambda condition, env: self.condition(
            self.ev(condition, env), lambda: self.value_of(yes, env), lambda: self.value_of(no, env) if no else ("list", [])))

    def read_if(self, env, condition, yes=None, no=None, *more):
        if more:  # if(c, x, d, y, z) is if(c, x, if(d, y, z))
            no = of("if", no, *more)
        value = lambda part: self.value_of(part, env) if part not in (None, of("CompoundExpression")) else num(0)
        return self.with_sets(condition, env, lambda condition, _: self.condition(self.ev(condition, _), lambda: self.value_of(yes, _) if yes else num(0), lambda: self.value_of(no, _) if no else num(0))) \
            if names_set(condition) else self.condition(self.ev(condition, env), lambda: value(yes), lambda: value(no))

    def read_Which(self, env, condition, value, *rest):
        other = lambda: self.read_Which(env, *rest) if len(rest) > 1 else ("list", [])
        return self.condition(self.ev(condition, env), lambda: self.ev(value, env), other)

    def read_Do(self, env, *_):
        raise Unreadable("a loop as a value")

    read_While = read_For = read_Print = read_Do

    # ---- functions that go through lists ----

    def iterator(self, tree, env):
        """(the name, or None, and the list that it goes through)"""
        if head_of(tree) != "List":
            return None, call("range", num(1), self.ev(tree, env))
        parts = tree[2]
        if len(parts) == 1:
            return None, call("range", num(1), self.ev(parts[0], env))
        if parts[0][0] != "name":
            raise Unreadable("an iterator")
        if len(parts) == 2:
            source = self.ev(parts[1], env)
            return parts[0][1], source if is_list(source) else call("range", num(1), source)
        return parts[0][1], self.range(*[self.ev(part, env) for part in parts[1:]])

    @staticmethod
    def range(first, last, step=num(1)):
        if step == num(1):
            return call("range", first, last)
        if step[0] == "num" and step[1] < 0 or step[0] == "neg":
            count = call("quo", binary("-", first, last), negative(step))
        else:
            count = call("quo", binary("-", last, first), step)
        return call("map", function(lambda i: binary("+", first, binary("*", step, i))), call("range", num(0), count))

    def over(self, body, iterators, env):
        """The list of the values of the body"""
        name, source = self.iterator(iterators[0], env)
        inside = lambda x: {**env, name: x} if name else env
        if len(iterators) > 1:
            return call("map", function(lambda x: self.over(body, iterators[1:], inside(x)), (trees.has_lists(source),)), source)
        return call("map", function(lambda x: self.value_of(body, inside(x)), (trees.has_lists(source),)), source)

    def read_Table(self, env, body, *iterators):
        return self.over(body, iterators, env)

    read_ParallelTable = read_Table

    def read_Sum(self, env, body, *iterators):
        found = self.over(body, iterators, env)
        return call("sum", call("flat", found) if len(iterators) > 1 else found)

    def read_Product(self, env, body, *iterators):
        found = self.over(body, iterators, env)
        return call("product", call("flat", found) if len(iterators) > 1 else found)

    def read_Array(self, env, f, size, first=("number", 1)):
        start, size = self.ev(first, env), self.ev(size, env)
        return call("map", self.function(f, env), call("range", start, binary("-", binary("+", start, size), num(1))))

    def read_DivisorSum(self, env, x, f, c=None):
        source = call("divisors", self.ev(x, env))
        if c:
            source = call("filter", self.function(c, env), source)
        return call("sum", call("map", self.function(f, env), source))

    def read_Map(self, env, f, source, level=None):
        source = self.ev(source, env)
        if level is not None:
            if level != of("List", ("number", 2)):
                raise Unreadable("a map for other levels")
            return call("map", function(lambda x: call("map", self.function(f, env), x), (True,)), source)
        return call("map", self.function(f, env, trees.has_lists(source)), source)

    read_ParallelMap = read_Map

    def read_Apply(self, env, f, source, level=None):
        if level is not None:
            return self.read_MapApply(env, f, source)
        return let(self.ev(source, env), lambda whole: self.spread(f, whole, env))

    def spread(self, f, whole, env):
        """f @@ whole"""
        name = f[1] if f[0] == "name" and f[1] not in env else None
        folds = {"Plus": "sum", "Times": "product", "Max": "max", "Min": "min", "GCD": "gcd", "LCM": "lcm", "Join": "join", "And": "all", "Or": "any"}
        if name in ("And", "Or"):
            return call(folds[name], function(lambda x: x), whole)
        if name == "Join" or name == "StringJoin":
            return self.flat_once(whole)
        if name in folds:
            return call(folds[name], whole)
        if name in ("Equal", "SameQ"):
            return ("bin", "<=", call("len", call("unique", whole)), num(1))
        if name in ("Unequal", "UnsameQ"):
            return equal(call("len", call("unique", whole)), call("len", whole))
        if name in COMPARED:
            return call("all", function(lambda x: ("bin", COMPARED[name], num(0), x)), call("diff", whole))
        if name in ("List", "Sequence"):
            return whole
        if name in ("BitXor", "BitOr", "BitAnd", "Union", "Intersection"):
            signs = {"BitXor": "xor", "BitOr": "bitor", "BitAnd": "bitand", "Intersection": "common"}
            if name == "Union":
                return call("unique", self.flat_once(whole))
            return call("fold", function(lambda x, y: call(signs[name], x, y), (trees.has_lists(whole),) * 2), call("first", whole), call("drop", whole, num(1)))
        if head_of(f) == "Function":
            size = most_slots(f[2][0]) if len(f[2]) == 1 else len(f[2][0][2])
        elif isinstance(env.get(f[1] if f[0] == "name" else None), Closure):
            size = len(env[f[1]].parameters)
        elif name in ("Subtract", "Divide", "Power", "Mod", "Binomial", "Quotient", "FromDigits", "Rule"):
            size = 2
        elif name in ("PowerMod",):
            size = 3
        else:
            raise Unreadable("a function of all in a list")
        return self.applied(f, [whole[1][i] if whole[0] == "list" and i < len(whole[1]) else call("at", whole, num(i + 1)) for i in range(size)], env)

    def flat_once(self, whole):
        if whole[0] == "list":
            return call("join", *whole[1]) if whole[1] else whole
        return call("flat", whole)

    def read_MapApply(self, env, f, source):
        return call("map", function(lambda x: self.spread(f, x, env), (True,)), self.ev(source, env))

    def read_MapThread(self, env, f, source):
        source = self.ev(source, env)
        if source[0] != "list" or len(source[1]) != 2:
            raise Unreadable("a map over other lists")
        return call("map", self.function(f, env, *map(trees.has_lists, source[1])), *source[1])

    def read_MapIndexed(self, env, f, source):
        source = self.ev(source, env)
        return call("map", function(lambda x, i: self.applied(f, [x, ("list", [i])], env), (trees.has_lists(source), False)), source, call("range", num(1), call("len", source)))

    def read_Select(self, env, source, c, most=None):
        source = self.ev(source, env)
        found = call("filter", self.function(c, env, trees.has_lists(source)), source)
        return found if most is None else call("take", found, self.ev(most, env))

    def read_SelectFirst(self, env, source, c, *_):
        return call("first", self.read_Select(env, source, c))

    def read_AllTrue(self, env, source, c, name="all"):
        source = self.ev(source, env)
        return call(name, self.function(c, env, trees.has_lists(source)), source)

    def read_AnyTrue(self, env, source, c):
        return self.read_AllTrue(env, source, c, "any")

    def read_NoneTrue(self, env, source, c):
        return negated(self.read_AllTrue(env, source, c, "any"))

    def read_Nest(self, env, f, start, count):
        start = self.ev(start, env)
        return call("nest", self.function(f, env, is_list(start)), start, self.ev(count, env))

    def read_NestList(self, env, f, start, count):
        start, count = self.ev(start, env), self.ev(count, env)
        return call("take", call("iterate", self.function(f, env, is_list(start)), start), binary("+", count, num(1)))

    def read_NestWhile(self, env, f, start, c, *more):
        if more:
            raise Unreadable("a NestWhile with more")
        start = self.ev(start, env)
        return call("while", self.function(c, env, is_list(start)), self.function(f, env, is_list(start)), start)

    def read_NestWhileList(self, env, f, start, c, *more):
        if more:
            raise Unreadable("a NestWhileList with more")
        start = self.ev(start, env)
        step = function(lambda all: call("join", all, ("list", [self.applied(f, [call("last", all)], env)])), (True,))
        return call("while", function(lambda all: self.applied(c, [call("last", all)], env), (True,)), step, ("list", [start]))

    def read_FixedPoint(self, env, f, start, *_):
        start = self.ev(start, env)
        kind = is_list(start)
        return call("while", function(lambda x: negated(equal(x, self.applied(f, [x], env))), (kind,)), self.function(f, env, kind), start)

    def read_FixedPointList(self, env, f, start, *_):  # the last value is there twice
        start = self.ev(start, env)
        step = function(lambda all: call("join", all, ("list", [self.applied(f, [call("last", all)], env)])), (True,))
        goes_on = function(lambda all: negated(call("and", ("bin", ">", call("len", all), num(1)), equal(call("at", all, num(-1)), call("at", all, num(-2))))), (True,))
        return call("while", goes_on, step, ("list", [start]))

    def read_Fold(self, env, f, start, source=None, name="fold"):
        if source is None:
            source, start = self.ev(start, env), None
            start, source = call("first", source), call("drop", source, num(1))
        else:
            start, source = self.ev(start, env), self.ev(source, env)
        return call(name, self.function(f, env, is_list(start), trees.has_lists(source)), start, source)

    def read_FoldList(self, env, f, start, source=None):
        return self.read_Fold(env, f, start, source, "folds")

    def read_SortBy(self, env, source, f):
        raise Unreadable("an order by a function")

    def read_Split(self, env, source, test=None):
        if test is not None:
            raise Unreadable("another split")
        return call("runs", self.ev(source, env))

    def read_Tuples(self, env, source, size=None):
        if size is None:
            raise Unreadable("tuples of several lists")
        return call("tuples", self.ev(source, env), self.ev(size, env))

    def read_Subsets(self, env, source, size=None):
        found = call("subsets", self.ev(source, env))
        if size is None:
            return found
        if head_of(size) != "List" or len(size[2]) != 1:
            return call("filter", function(lambda x: ("bin", "<=", call("len", x), self.ev(size, env)), (True,)), found)
        return call("filter", function(lambda x: equal(call("len", x), self.ev(size[2][0], env)), (True,)), found)

    # ---- patterns ----

    def pattern(self, tree, env):
        """A tree for a value, or a Python function that gives the condition for one"""
        head = head_of(tree)
        if head == "PatternTest" and tree[2][0][0] == "blank":
            return lambda x: self.applied(tree[2][1], [x], env)
        if head == "Condition" and tree[2][0][0] == "blank":
            return lambda x: self.ev(tree[2][1], {**env, tree[2][0][1]: x})
        if tree[0] == "blank":
            return lambda x: num(1)
        if head == "Except":
            return lambda x: negated(self.fits(tree[2][0], x, env))
        if head == "Alternatives":
            return lambda x: call("or", *[self.fits(part, x, env) for part in tree[2]])
        if head == "List" and any(part[0] == "blank" for part in tree[2]):
            def fits(x):
                names, found = {}, [equal(call("len", x), num(len(tree[2])))]
                for i, part in enumerate(tree[2]):
                    item = call("at", x, num(i + 1))
                    if part[0] != "blank":
                        found.append(self.fits(part, item, env))
                    elif part[1] in names:
                        found.append(equal(item, names[part[1]]))
                    elif part[1]:
                        names[part[1]] = item
                return both(*found)
            return fits
        return self.ev(tree, env)

    def fits(self, tree, x, env):
        pattern = self.pattern(tree, env)
        return pattern(x) if callable(pattern) else equal(x, pattern)

    def wanted(self, tree, source, env):
        pattern = self.pattern(tree, env)
        return function(pattern, (trees.has_lists(source),)) if callable(pattern) else pattern

    def read_Count(self, env, source, pattern, *level):
        source = self.ev(source, env)
        if level:
            source = call("flat", source)
        return call("count", self.wanted(pattern, source, env), source)

    def read_MemberQ(self, env, source, pattern):
        source = self.ev(source, env)
        wanted = self.wanted(pattern, source, env)
        return call("any", wanted, source) if wanted[0] == "fn" else call("has", source, wanted)

    def read_FreeQ(self, env, source, pattern):
        return negated(self.read_MemberQ(env, source, pattern))

    def read_Cases(self, env, source, pattern, *_):
        source = self.ev(source, env)
        return call("filter", function(lambda x: self.fits(pattern, x, env), (trees.has_lists(source),)), source)

    def read_DeleteCases(self, env, source, pattern, *_):
        source = self.ev(source, env)
        return call("filter", function(lambda x: negated(self.fits(pattern, x, env)), (trees.has_lists(source),)), source)

    def read_Position(self, env, source, pattern, *_):
        source = self.ev(source, env)
        return call("map", function(lambda i: ("list", [i])), call("places", self.wanted(pattern, source, env), source))

    def read_FirstPosition(self, env, source, pattern, *_):
        return call("first", self.read_Position(env, source, pattern))

    def read_SequenceCount(self, env, source, pattern, *options):
        source = self.ev(source, env)
        overlaps = any(option == of("Rule", ("name", "Overlaps"), ("name", value)) for option in options for value in ("True", "All"))
        if head_of(pattern) == "List" and any(part[0] in ("blank", "of") for part in pattern[2]):
            if not overlaps:
                raise Unreadable("patterns that can't overlap")
            return call("count", function(lambda x: self.fits(pattern, x, env), (True,)), call("parts", source, num(len(pattern[2])), num(1)))
        return call("matches" if overlaps else "apart", source, self.ev(pattern, env))

    def read_Part(self, env, source, *places):
        if head_of(source) in ("QuotientRemainder", "divrem") and len(places) == 1:
            x, y = [self.ev(part, env) for part in source[2]]
            return call("quo", x, y) if places[0] == ("number", 1) else binary("%", x, y)
        whole = self.ev(source, env)
        place, rest = places[0], places[1:]
        every = place == ("name", "All") or place is None
        if every and not rest:
            return whole
        if every or head_of(place) == "Span":
            if not every:
                whole = self.span(whole, place, env)
            if not rest:
                return whole
            return call("map", function(lambda x: self.read_Part(env, ("tree", x), *rest), (True,)), whole)
        index = self.ev(place, env)
        if index[0] == "list":
            found = "list", [call("at", whole, i) for i in index[1]]
        elif is_list(index):
            found = call("map", function(lambda i: call("at", whole, i)), index)
        else:
            found = whole[1][index[1] - 1] if whole[0] == "list" and index[0] == "num" and 0 < index[1] <= len(whole[1]) else call("at", whole, index)
        return self.read_Part(env, ("tree", found), *rest) if rest else found

    def span(self, whole, place, env):
        first, last = place[2][0], place[2][1] if len(place[2]) > 1 else None
        start = self.ev(first, env) if first else num(1)
        end = self.ev(last, env) if last and last != ("name", "All") else None
        if end and end != num(-1):
            if start[0] == "num" and end[0] == "num" and start[1] > 0 > end[1]:
                whole = call("drop", whole, num(end[1] + 1))
            else:
                whole = call("take", whole, end)
        return whole if start == num(1) else call("drop", whole, binary("-", start, num(1)))

    def read_Take(self, env, source, count):
        source = self.ev(source, env)
        if head_of(count) == "List":
            first, last = (count[2] * 2)[:2] if len(count[2]) < 3 else (None, None)
            return self.span(source, of("Span", first, last), env)
        return call("take", source, self.ev(count, env))

    def read_Drop(self, env, source, count):
        source = self.ev(source, env)
        if head_of(count) == "List":
            raise Unreadable("dropping from the middle")
        return call("drop", source, self.ev(count, env))

    def read_Divide(self, env, a, b):
        return self.exact(*self.ratio(of("Divide", a, b), env))

    def read_Times(self, env, *parts):
        if contains(list(parts), ("Divide",)):
            return self.exact(*self.ratio(of("Times", *parts), env))
        return self.folded("*", [self.ev(part, env) for part in parts])

    def read_Plus(self, env, *parts):
        if contains(list(parts), ("Divide",)):
            return self.exact(*self.ratio(of("Plus", *parts), env))
        return self.folded("+", [self.ev(part, env) for part in parts])

    @staticmethod
    def exact(top, bottom):
        return top if bottom == num(1) else binary("/", top, bottom)

    @staticmethod
    def folded(sign, values):
        found = values[0]
        for value in values[1:]:
            found = binary(sign, found, value)
        return found

    def ratio(self, tree, env):
        """(numerator, denominator), so that a fraction on the way is no problem"""
        head, parts = head_of(tree), tree[2] if tree[0] == "of" else []
        if head in env or head not in ("Times", "Divide", "Plus", "Subtract", "Minus") or not contains(tree, ("Divide",)):
            return self.ev(tree, env), num(1)
        found = [self.ratio(part, env) for part in parts]
        if any(is_list(bottom) for _, bottom in found):
            raise Unreadable("a fraction with a list")
        if head == "Minus":
            return negative(found[0][0]), found[0][1]
        top, bottom = found[0]
        for a, b in found[1:]:
            if head == "Times":
                top, bottom = binary("*", top, a), binary("*", bottom, b)
            elif head == "Divide":
                top, bottom = binary("*", top, b), binary("*", bottom, a)
            else:
                sign = "+" if head == "Plus" else "-"
                top, bottom = (binary(sign, top, a), bottom) if bottom == b else (binary(sign, binary("*", top, b), binary("*", a, bottom)), binary("*", bottom, b))
        return top, bottom

    def logarithm(self, tree, env):
        """(base, number) for Log[b, x] and the like, or None"""
        head, parts = head_of(tree), tree[2] if tree[0] == "of" else []
        if head == "Log" and len(parts) == 2:
            return self.ev(parts[0], env), self.ev(parts[1], env)
        if head in ("Log2", "Log10"):
            return num(int(head[3:])), self.ev(parts[0], env)
        if head == "Divide" and all(head_of(part) in ("Log", "log") and len(part[2]) == 1 for part in parts):
            return self.ev(parts[1][2][0], env), self.ev(parts[0][2][0], env)
        return None

    def read_Floor(self, env, x, unit=None):
        if unit is not None:
            unit = self.ev(unit, env)
            return binary("*", call("quo", self.ev(x, env), unit), unit)
        if head_of(x) in ("Plus", "Subtract") and len(x[2]) == 2:  # Floor[Log[10, n]] + 1 inside of the brackets
            for one, other in ((0, 1), (1, 0)):
                if self.logarithm(x[2][one], env) or head_of(x[2][one]) in ("Sqrt", "sqrt"):
                    if head_of(x) == "Plus" or one == 0:
                        return binary("+" if head_of(x) == "Plus" else "-", self.read_Floor(env, x[2][one]), self.ev(x[2][other], env))
        if found := self.logarithm(x, env):
            return call("log", *found)
        if head_of(x) in ("Sqrt", "sqrt"):
            return call("isqrt", self.read_Floor(env, x[2][0]))
        top, bottom = self.ratio(x, env)
        return top if bottom == num(1) else call("quo", top, bottom)

    read_floor = read_IntegerPart = read_Floor

    def read_Ceiling(self, env, x):
        if found := self.logarithm(x, env):  # the least e with b^e >= x
            b, number = found
            return call("if", equal(number, num(1)), num(0), binary("+", call("log", b, binary("-", number, num(1))), num(1)))
        top, bottom = self.ratio(x, env)
        return top if bottom == num(1) else negative(call("quo", negative(top), bottom))

    read_ceil = read_Ceiling

    def read_Round(self, env, x):
        top, bottom = self.ratio(x, env)
        return top if bottom == num(1) else call("quo", binary("+", binary("*", top, num(2)), bottom), binary("*", bottom, num(2)))

    def read_IntegerQ(self, env, x):
        if head_of(x) in ("Sqrt", "sqrt"):
            return call("issquare", self.ev(x[2][0], env))
        if found := self.logarithm(x, env):
            return let(found[1], lambda number: equal(binary("^", found[0], call("log", found[0], number)), number))
        top, bottom = self.ratio(x, env)
        return num(1) if bottom == num(1) else equal(binary("%", top, call("abs", bottom) if bottom[0] != "num" else bottom), num(0))

    def read_Numerator(self, env, x, place=0):
        found = self.ratio(x, env)
        return let(found[0], lambda top: let(found[1], lambda bottom: call("quo", found[place], call("gcd", top, bottom))))

    read_numerator = read_Numerator

    def read_Denominator(self, env, x):
        return self.read_Numerator(env, x, 1)

    read_denominator = read_Denominator

    def read_IntegerDigits(self, env, x, base=("number", 10), size=None):
        if head_of(base) in ("MixedRadix", "Reverse", "Part") or base[0] == "name" and isinstance(env.get(base[1]), Delayed) and head_of(env[base[1]].tree) == "MixedRadix":
            inside = base if head_of(base) else env[base[1]].tree
            while head_of(inside) in ("MixedRadix", "Reverse"):
                inside = inside[2][0]
            if head_of(inside) == "Prime":
                f = function(lambda i: ("term", 40, i))
            elif head_of(inside) == "Range" and len(inside[2]) == 2 and inside[2][0] == ("number", 2):
                f = function(lambda i: binary("+", i, num(1)))
            else:
                raise Unreadable("a mixed base")
            return let(self.ev(x, env), lambda x: call("if", equal(x, num(0)), ("list", [num(0)]), call("mixeddigits", x, f)))
        x, base = self.ev(x, env), self.ev(base, env)
        if size is not None:
            return call("fixeddigits", x, base, self.ev(size, env))
        return call("digits", x, base)

    def read_Differences(self, env, source, times=("number", 1)):
        found = self.ev(source, env)
        if times[0] != "number" or times[1] > 5:
            raise Unreadable("many differences")
        for _ in range(times[1]):
            found = call("diff", found)
        return found

    def read_Partition(self, env, source, size, step=None, *more):
        if more:
            raise Unreadable("parts that go on at the start")
        size = self.ev(size, env)
        return call("parts", self.ev(source, env), size, self.ev(step, env) if step else size)

    def read_NextPrime(self, env, x, count=("number", 1)):
        x = self.ev(x, env)
        if count == ("number", 1):
            return call("least", function(lambda k: call("isprime", k)), binary("+", x, num(1)))
        if count in (("number", -1), of("Minus", ("number", 1))):
            return negative(call("least", function(lambda k: call("isprime", negative(k))), binary("-", num(1), x)))
        raise Unreadable("another prime")

    def read_Reap(self, env, *_):
        raise Unreadable("a Reap")

    def read_sum(self, env, index, last, body, name="sum"):
        """PARI: sum(i = 1, n, f(i))"""
        letter, first = index[2]
        source = self.range(self.ev(first, env), self.ev(last, env))
        return call(name, call("map", function(lambda x: self.value_of(body, {**env, letter[1]: x})), source))

    def read_prod(self, env, index, last, body):
        return self.read_sum(env, index, last, body, "product")

    def read_sumdiv(self, env, x, letter, body):
        return call("sum", call("map", function(lambda d: self.value_of(body, {**env, letter[1]: d})), call("divisors", self.ev(x, env))))

    def read_vector(self, env, size, letter=None, body=None):
        if body is None:
            return call("repeat", num(0), self.ev(size, env))
        return call("map", function(lambda i: self.value_of(body, {**env, letter[1]: i})), call("range", num(1), self.ev(size, env)))

    def read_select(self, env, f, source):
        source = self.ev(source, env)
        return call("filter", self.function(f, env, trees.has_lists(source)), source)

    def read_apply(self, env, f, source):
        return self.read_Map(env, f, source)

    def read_fold(self, env, f, source):
        return self.read_Fold(env, f, source)

    def read_set(self, env, body, name, source, condition):
        source = self.ev(source, env)
        kind = trees.has_lists(source)
        if condition is not None:
            source = call("filter", function(lambda x: self.ev(condition, {**env, name[1]: x}), (kind,)), source)
        return call("map", function(lambda x: self.ev(body, {**env, name[1]: x}), (kind,)), source)

    # ---- the other functions, which only need the values of their arguments ----

    def call(self, name, x):
        """A function with values for its arguments"""
        if name in SIGNS and len(x) >= 1:
            return self.folded(SIGNS[name], x)
        if name in COMPARED and len(x) == 2:
            return "bin", COMPARED[name], *x
        if name in ("==", "!=", "Equal", "SameQ", "Unequal", "UnsameQ") and len(x) == 2:
            return "bin", "=" if name in ("==", "Equal", "SameQ") else "<>", *x
        if name in SAME and x:
            return self.text_of(name, x)
        if name in OTHER_SEQUENCES and len(x) == 1:
            return ("term", OTHER_SEQUENCES[name], x[0]) if name != "sqrtint" else call("isqrt", x[0])
        if match := re.fullmatch(r"A(\d{6})", name):
            if len(x) != 1:
                raise Unreadable("a triangle")
            return "term", int(match[1]), x[0]
        if method := getattr(self, f"of_{name}", None):
            try:
                return method(*x)
            except TypeError as error:
                if "positional argument" in str(error):
                    raise Unreadable(f"{name} with {len(x)} arguments") from None
                raise
        raise Unreadable(f"the function {name}")

    def text_of(self, name, x):
        """A text that only has digits is the list of its digits"""
        if name in ("ToExpression", "eval"):
            return call("value", x[0], num(10)) if is_list(x[0]) else x[0]
        if name in ("ToString", "Str"):
            parts = [part if is_list(part) else call("digits", part, num(10)) for part in x]
            if any(trees.has_lists(part) for part in parts):
                raise Unreadable("the text of a list")
            return parts[0] if len(parts) == 1 else call("join", *parts)
        if name == "strjoin":
            return call("flat", x[0])
        return x[0]

    of_List = lambda self, *x: ("list", list(x))
    of_Minus = lambda self, x: negative(x)
    of_Factorial = lambda self, x: ("fact", x)
    of_factorial = of_Factorial
    of_And = lambda self, *x: both(*x)
    of_Or = lambda self, *x: call("or", *x)
    of_Not = lambda self, x: negated(x)
    of_Nand = lambda self, *x: negated(both(*x))
    of_Nor = lambda self, *x: negated(call("or", *x))
    of_Xor = lambda self, x, y: ("bin", "<>", x, y)
    of_Abs = lambda self, x: call("abs", x)
    of_abs = of_Abs
    of_Sign = lambda self, x: call("sign", x)
    of_sign = of_Sign
    of_UnitStep = lambda self, x: ("bin", ">=", x, num(0))
    of_Quotient = lambda self, x, y: call("quo", x, y)
    of_Divisible = lambda self, x, y: equal(binary("%", x, y), num(0))
    of_EvenQ = lambda self, x: equal(binary("%", x, num(2)), num(0))
    of_OddQ = lambda self, x: equal(binary("%", x, num(2)), num(1))
    of_PrimeQ = lambda self, x: call("isprime", x)
    of_isprime = of_ispseudoprime = of_PrimeQ
    of_CompositeQ = lambda self, x: let(x, lambda x: both(("bin", ">", x, num(3)), negated(call("isprime", x))))
    of_CoprimeQ = lambda self, x, y: equal(call("gcd", x, y), num(1))
    of_SquareFreeQ = lambda self, x: call("all", function(lambda p: equal(call("at", p, num(2)), num(1)), (True,)), call("factors", x))
    of_issquarefree = of_SquareFreeQ
    of_PrimePowerQ = lambda self, x: equal(call("len", call("factors", x)), num(1))
    of_GCD = lambda self, *x: call("gcd", *x)
    of_gcd = of_GCD
    of_LCM = lambda self, *x: call("lcm", *x)
    of_lcm = of_LCM
    of_Max = lambda self, *x: call("max", *x)
    of_max = of_vecmax = of_Max
    of_Min = lambda self, *x: call("min", *x)
    of_min = of_vecmin = of_Min
    of_Binomial = lambda self, n, k: call("map", function(lambda k: call("binomial", n, k)), k) if is_list(k) else call("binomial", n, k)
    of_binomial = of_Binomial
    of_PowerMod = lambda self, x, e, m: call("powmod", x, e, m)
    of_IntegerExponent = lambda self, x, b=num(10): call("valuation", x, b)
    of_valuation = lambda self, x, b: call("valuation", x, b)
    of_Divisors = lambda self, x: call("divisors", x)
    of_divisors = of_Divisors
    of_FactorInteger = lambda self, x: call("factors", x)
    of_factor = of_factorint = of_FactorInteger
    of_Sqrt = lambda self, x: call("sqrt", x)
    of_sqrt = of_Sqrt
    of_PolygonalNumber = lambda self, k, x=None: self.polygonal(num(3), k) if x is None else self.polygonal(k, x)
    of_Positive = lambda self, x: ("bin", ">", x, num(0))
    of_Insert = lambda self, x, y, i: let(x, lambda x: call("join", call("take", x, binary("-", i, num(1))), ("list", [y]), call("drop", x, binary("-", i, num(1)))))
    of_Delete = lambda self, x, i: let(x, lambda x: call("join", call("take", x, binary("-", i, num(1))), call("drop", x, i)))
    of_polcyclo = of_Cyclotomic = lambda self, *x: self.fail("a cyclotomic polynomial")
    of_numdiv = lambda self, x: call("len", call("divisors", x))
    of_Length = lambda self, x: call("len", x)
    of_length = of_StringLength = of_Length
    of_Total = lambda self, x, level=None: call("sum", x if level is None else call("flat", x))
    of_vecsum = of_Tr = of_Total
    of_vecprod = lambda self, x: call("product", x)
    of_Reverse = lambda self, x: call("reverse", x)
    of_Vecrev = of_StringReverse = of_Reverse
    of_Union = lambda self, *x: call("unique", x[0] if len(x) == 1 else call("join", *x))
    of_Set = of_Union
    of_setunion = of_Union
    of_Sort = lambda self, x, order=None: call("sort", x) if order is None else call("reverse", call("sort", x))
    of_ReverseSort = lambda self, x: call("reverse", call("sort", x))
    of_DeleteDuplicates = lambda self, x: call("distinct", x)
    of_Complement = lambda self, x, *y: call("without", x, y[0] if len(y) == 1 else call("join", *y))
    of_setminus = of_Complement
    of_Intersection = lambda self, x, y: call("common", x, y)
    of_setintersect = of_Intersection
    of_IntersectingQ = lambda self, x, y: ("bin", ">", call("len", call("common", x, y)), num(0))
    of_DisjointQ = lambda self, x, y: equal(call("len", call("common", x, y)), num(0))
    of_SubsetQ = lambda self, x, y: equal(call("len", call("without", y, x)), num(0))
    of_ContainsOnly = lambda self, x, y: equal(call("len", call("without", x, y)), num(0))
    of_ContainsNone = of_DisjointQ
    of_ContainsAny = of_IntersectingQ
    of_ContainsAll = of_SubsetQ
    of_ContainsExactly = lambda self, x, y: equal(call("unique", x), call("unique", y))
    of_setsearch = lambda self, x, y: call("has", x, y)
    of_Tally = lambda self, x: call("tally", x)
    of_Counts = lambda self, x: call("map", function(lambda pair: call("at", pair, num(2)), (True,)), call("tally", x))
    of_Values = lambda self, x: x
    of_Flatten = lambda self, x, level=None: call("flat", x)
    of_Catenate = of_StringJoin_ = of_Flatten
    of_Join = lambda self, *x: call("join", *x)
    of_StringJoin = lambda self, *x: call("flat", ("list", list(x)))
    of_Append = lambda self, x, y: call("join", x, ("list", [y]))
    of_Prepend = lambda self, x, y: call("join", ("list", [y]), x)
    of_First = lambda self, x, other=None: call("first", x)
    of_Last = lambda self, x, other=None: call("last", x)
    of_Rest = lambda self, x: call("drop", x, num(1))
    of_Most = lambda self, x: call("drop", x, num(-1))
    of_Accumulate = lambda self, x: call("totals", x)
    of_Transpose = lambda self, x: call("transpose", x)
    of_Permutations = lambda self, x: call("permutations", x)
    of_RotateLeft = lambda self, x, k=num(1): call("rotate", x, k)
    of_RotateRight = lambda self, x, k=num(1): call("rotate", x, negative(k))
    of_ConstantArray = lambda self, x, k: call("repeat", x, k)
    of_ReplacePart = lambda self, x, rule: self.fail("a replaced part")
    of_Subsequences = lambda self, x: call("join", ("list", [("list", [])]), call("blocks", x))
    of_OrderedQ = lambda self, x: call("all", function(lambda d: ("bin", ">=", d, num(0))), call("diff", x))
    of_PalindromeQ = lambda self, x: let(x if is_list(x) else call("digits", x, num(10)), lambda x: equal(x, call("reverse", x)))
    of_StringCount = lambda self, x, y: call("apart", x, y)
    of_StringContainsQ = lambda self, x, y: ("bin", ">", call("matches", x, y), num(0))
    of_StringFreeQ = lambda self, x, y: equal(call("matches", x, y), num(0))
    of_SequencePosition = lambda self, x, y, *_: let(x, lambda x: call("map", function(lambda i: ("list", [i, binary("-", binary("+", i, call("len", y)), num(1))])),
                                                     call("places", y, call("parts", x, call("len", y), num(1)))))
    of_Riffle = lambda self, x, y: self.riffle(x, y)
    of_QuotientRemainder = lambda self, x, y: ("list", [call("quo", x, y), binary("%", x, y)])
    of_divrem = of_QuotientRemainder
    of_Dot = lambda self, x, y: call("sum", binary("*", x, y))
    of_PadLeft = lambda self, x, size, fill=num(0): let(x, lambda x: call("join", call("repeat", fill, call("max", num(0), binary("-", size, call("len", x)))), x))
    of_PadRight = lambda self, x, size, fill=num(0): let(x, lambda x: call("join", x, call("repeat", fill, call("max", num(0), binary("-", size, call("len", x))))))
    of_DivisorSigma = lambda self, k, x: call("len", call("divisors", x)) if k == num(0) else call("sum", binary("^", call("divisors", x), k))
    of_sigma = lambda self, x, k=num(1): self.of_DivisorSigma(k, x)
    of_hammingweight = lambda self, x: call("sum", call("bits", x, num(2)))
    of_sumdigits = lambda self, x, b=num(10): call("sum", call("bits", x, b))
    of_DigitSum = of_sumdigits
    of_digits = lambda self, x, b=num(10): call("bits", x, b)
    of_binary = lambda self, x: call("digits", x, num(2))
    of_fromdigits = lambda self, x, b=num(10): call("value", x, b)
    of_FromDigits = of_fromdigits
    of_IntegerString = lambda self, x, b=num(10), size=None: call("digits", x, b) if size is None else call("fixeddigits", x, b, size)
    of_IntegerLength = lambda self, x, b=num(10): call("map", function(lambda x: call("len", call("bits", x, b))), x) if is_list(x) else call("len", call("bits", x, b))
    of_IntegerReverse = lambda self, x, b=num(10), size=None: call("value", call("reverse", call("digits", x, b) if size is None else call("fixeddigits", x, b, size)), b)
    of_ThueMorse = lambda self, x: binary("%", call("sum", call("digits", x, num(2))), num(2))
    of_BitXor = lambda self, *x: self.chained("xor", x)
    of_bitxor = of_BitXor
    of_BitOr = lambda self, *x: self.chained("bitor", x)
    of_bitor = of_BitOr
    of_BitAnd = lambda self, *x: self.chained("bitand", x)
    of_bitand = of_BitAnd
    of_BitShiftRight = lambda self, x, k=num(1): call("quo", x, binary("^", num(2), k))
    of_shift = lambda self, x, k: binary("*", x, binary("^", num(2), k)) if k[0] == "num" and k[1] >= 0 else self.fail("a shift")
    of_BitShiftLeft = lambda self, x, k=num(1): binary("*", x, binary("^", num(2), k))
    of_bittest = lambda self, x, k: binary("%", call("quo", x, binary("^", num(2), k)), num(2))
    of_BitGet = of_bittest
    of_logint = lambda self, x, b: call("log", b, x)
    of_BitLength = lambda self, x: call("len", call("bits", x, num(2)))
    of_exponent_ = of_BitLength
    of_issquare = lambda self, x: call("issquare", x)
    of_SquareQ = of_issquare
    of_ispower = lambda self, x, k: self.fail("a power")
    of_concat = lambda self, x, y=None: self.concatenated(x, y)
    of_List_ = lambda self, x: x
    def of_factorback(self, x):
        if not trees.has_lists(x):
            return call("product", x)
        return call("product", call("map", function(lambda p: binary("^", call("at", p, num(1)), call("at", p, num(2))), (True,)), x))

    of_nextprime = lambda self, x: call("least", function(lambda k: call("isprime", k)), x)
    of_precprime = lambda self, x: negative(call("least", function(lambda k: call("isprime", negative(k))), negative(x)))
    of_range = lambda self, x, y: call("range", x, y)
    of_NumberDigit = lambda self, x, k: binary("%", call("quo", x, binary("^", num(10), k)), num(10))
    of_LengthWhile = lambda self, x, f: self.fail("LengthWhile")

    @staticmethod
    def polygonal(sides, x):  # ((s - 2) x^2 - (s - 4) x) / 2
        return let(x, lambda x: call("quo", binary("*", x, binary("-", binary("*", binary("-", sides, num(2)), x), binary("-", sides, num(4)))), num(2)))

    @staticmethod
    def fail(what):
        raise Unreadable(what)

    @staticmethod
    def chained(name, x):
        found = x[0]
        for y in x[1:]:
            found = call(name, found, y)
        return found

    def of_Range(self, first, last=None, step=num(1)):
        return call("range", num(1), first) if last is None else self.range(first, last, step)

    def of_DigitCount(self, x, base=num(10), digit=None):
        if is_list(x):
            return call("map", function(lambda x: self.of_DigitCount(x, base, digit)), x)
        if digit is not None:
            return call("count", digit, call("digits", x, base))
        if base[0] != "num" or base[1] > 16:
            raise Unreadable("the counts of all digits in a large base")
        return let(call("digits", x, base), lambda all: ("list", [call("count", num(d % base[1]), all) for d in range(1, base[1] + 1)]))

    def riffle(self, x, y):
        if is_list(y):
            return self.fail("a riffle of two lists")
        return call("drop", call("flat", call("map", function(lambda item: ("list", [item, y])), x)), num(-1))

    def concatenated(self, x, y):
        if y is None:
            return call("flat", x)
        return call("join", *[part if is_list(part) else ("list", [part]) for part in (x, y)])

    def of_vecsort(self, x, order=None, flag=num(0)):
        if order not in (None, num(0), ("list", [])) or flag not in (num(0), num(4), num(8)):
            return self.fail("another order")
        return call("unique", x) if flag == num(8) else call("reverse", call("sort", x)) if flag == num(4) else call("sort", x)

    # ---- lists without an end ----

    def top(self, tree, env):
        """The list of all terms, for a program that lists the first ones"""
        self.steps += 1
        if self.steps > MOST_STEPS:
            raise Unreadable("a long program")
        head, arguments = head_of(tree), tree[2] if tree[0] == "of" else []
        if tree[0] == "name" and isinstance(env.get(tree[1]), Delayed):
            return self.top(env[tree[1]].tree, env[tree[1]].env)
        if tree[0] == "of" and head is None:  # Function[...][x]
            if head_of(tree[1]) == "Function" and len(tree[2]) == 1 and len(tree[1][2]) == 1:
                return self.top(tree[1][2][0], {**env, "#1": Delayed(tree[2][0], env)})
            raise Unreadable("a function of everything")
        if isinstance(env.get(head), Closure) and len(arguments) == len(env[head].parameters):
            f = env[head]
            return self.top(f.body, {**env, **{name: Delayed(x, env) for (name, _), x in zip(f.parameters, arguments)}})
        if head in ("Module", "Block", "With"):
            inside = dict(env)
            for part in arguments[0][2]:
                if head_of(part) == "Set" and part[2][0][0] == "name":
                    inside[part[2][0][1]] = Delayed(part[2][1], dict(inside))
                elif head_of(part) == "Set":
                    inside = self.defined(part[2][0], part[2][1], inside)
            return self.top(arguments[1], inside)
        if head == "CompoundExpression":
            for statement in arguments[:-1]:
                env = self.top_statement(statement, env)
            return self.top(arguments[-1], env)
        if head == "Set":
            return self.top(arguments[1], env)
        if head in ("Table", "ParallelTable") and len(arguments) == 2:
            return self.top_table(*arguments, env)
        if head in ("Table", "ParallelTable") and len(arguments) > 2:
            return self.top_table(of("Table", arguments[0], *arguments[2:]), arguments[1], env)
        if head == "Array":
            start = self.ev(arguments[2], env) if len(arguments) > 2 else num(1)
            return self.mapped(arguments[0], call("from", start), env)
        if head == "vector" and len(arguments) == 3:
            return self.top_table(arguments[2], of("List", arguments[1], ("number", 1), arguments[0]), env)
        if head == "Range":
            first = self.ev(arguments[0], env) if len(arguments) > 1 else num(1)
            return call("from", first, *([self.ev(arguments[2], env)] if len(arguments) > 2 else []))
        if head in ("Map", "ParallelMap", "apply") and len(arguments) == 2:
            return self.mapped(arguments[0], self.top(arguments[1], env), env)
        if head == "MapApply":
            return call("map", function(lambda x: self.spread(arguments[0], x, env), (True,)), self.top(arguments[1], env))
        if head in ("Select", "select", "Cases"):
            c, source = (arguments[1], arguments[0]) if head != "select" else arguments[:2]
            source = self.top(source, env)
            if head == "Cases":
                return call("filter", function(lambda x: self.fits(c, x, env), (trees.has_lists(source),)), source)
            return call("filter", self.function(c, env, trees.has_lists(source)), source)
        if head == "set":
            body, name, source, condition = arguments
            source = self.top(source, env)
            if condition is not None:
                source = call("filter", function(lambda x: self.ev(condition, {**env, name[1]: x})), source)
            return call("map", function(lambda x: self.ev(body, {**env, name[1]: x})), source)
        if head in ("Flatten", "Catenate", "concat") and len(arguments) < 3:
            return call("flat", self.top(arguments[0], env))
        if head == "Apply" and arguments[0] == ("name", "Join"):
            return call("flat", self.top(arguments[1], env))
        if head == "Join":
            return call("join", *[self.top(part, env) if i == len(arguments) - 1 else self.ev(part, env) for i, part in enumerate(arguments)])
        if head == "Prepend":
            return call("join", ("list", [self.ev(arguments[1], env)]), self.top(arguments[0], env))
        if head in ("Accumulate", "Differences", "DeleteDuplicates") and len(arguments) == 1:
            name = {"Accumulate": "totals", "Differences": "diff", "DeleteDuplicates": "distinct"}[head]
            return call(name, self.top(arguments[0], env))
        if head in ("Union", "Sort", "Most", "Take", "Evaluate", "Quiet", "Column", "Reverse_", "Set") or head == "TakeWhile":
            source = self.top(arguments[0], env)
            return source
        if head in ("DeleteCases",):
            source = self.top(arguments[0], env)
            return call("filter", function(lambda x: negated(self.fits(arguments[1], x, env)), (trees.has_lists(source),)), source)
        if head == "Rest":
            return call("drop", self.top(arguments[0], env), num(1))
        if head == "Drop":
            count = self.ev(arguments[1], env)
            source = self.top(arguments[0], env)
            return source if count[0] == "num" and count[1] < 0 else call("drop", source, count)
        if head == "Split" and len(arguments) == 1:
            return call("runs", self.top(arguments[0], env))
        if head == "Position":
            return call("map", function(lambda i: ("list", [i])), call("places", self.wanted(arguments[1], num(0), env), self.top(arguments[0], env)))
        if head == "Nest" and head_of(arguments[0]) == "Function":
            return self.grown(*arguments[:2], env)
        if head == "Reap" or head == "Part" and head_of(arguments[0]) == "Reap":
            return self.top(arguments[0] if head == "Reap" else arguments[0][2][0], env)
        if head == "Part":
            if len(arguments) == 2 and arguments[1] == ("number", 1) and (cid := self.real_digits_id(arguments[0])):
                return call("map", function(lambda k: ("term", cid, k)), call("from", num(1)))
            if arguments[1] in (("name", "All"), None) and len(arguments) == 3:
                return call("map", function(lambda x: self.read_Part(env, ("tree", x), arguments[2]), (True,)), self.top(arguments[0], env))
            if head_of(arguments[1]) == "Span" and len(arguments) == 3:
                return call("map", function(lambda x: self.read_Part(env, ("tree", x), arguments[2]), (True,)), self.top(arguments[0], env))
            if len(arguments) == 2 and arguments[1][0] == "number" and head_of(arguments[0]) == "Transpose":
                return call("map", function(lambda x: call("at", x, num(arguments[1][1])), (True,)), self.top(arguments[0][2][0], env))
            raise Unreadable("a part of everything")
        if head == "First" and len(arguments) == 1 and (cid := self.real_digits_id(arguments[0])):
            return call("map", function(lambda k: ("term", cid, k)), call("from", num(1)))
        if head in ("NestList", "NestWhileList"):
            start = self.ev(arguments[1], env)
            return call("iterate", self.function(arguments[0], env, is_list(start)), start)
        if head == "FoldList":
            if len(arguments) == 2:
                return self.first_folds(self.top(arguments[1], env), arguments[0], env)
            start, source = self.ev(arguments[1], env), self.top(arguments[2], env)
            return call("folds", self.function(arguments[0], env, is_list(start), trees.has_lists(source)), start, source)
        if head in ("Do", "for", "forprime", "For", "forstep", "While", "while"):
            return self.top_loop(tree, env)
        if head in LISTABLE or head in ("==", "!=", "<", ">") or f"of_{head}" in dir(self) or getattr(self, f"read_{head}", None):
            return self.lifted(tree, env)
        raise Unreadable(f"a list from {head}")

    @staticmethod
    def real_digits_id(tree):
        """A-number of the digits of a known constant in RealDigits[Pi, 10, ...], or None"""
        if head_of(tree) != "RealDigits" or not tree[2]:
            return None
        expr = tree[2][0]
        if head_of(expr) == "N" and expr[2]:
            expr = expr[2][0]
        base = tree[2][1][1] if len(tree[2]) >= 2 and tree[2][1][0] == "number" else 10
        if expr[0] == "name":
            key = expr[1]
        elif head_of(expr) == "Sqrt" and expr[2] == [("number", 2)]:
            key = "Sqrt2"
        elif head_of(expr) == "Log" and expr[2] == [("number", 2)]:
            key = "Log2"
        else:
            return None
        return CONSTANT_DIGITS.get((key, base))

    def grown(self, f, start, env):
        """Nest[Append[#, g[Last[#]]] &, {1}, 99]: each step adds a term"""
        start = self.ev(start, env)
        if start[0] != "list" or not start[1]:
            raise Unreadable("a Nest of something else")
        terms = new_name(True)
        step = trees.simple(self.applied(f, [terms], env))
        if step[0] != "call" or step[1] != "join" or len(step[2]) != 2 or step[2][0] != terms or step[2][1][0] != "list" or len(step[2][1][1]) != 1:
            raise Unreadable("a Nest that doesn't add a term")
        last, added = new_name(), step[2][1][1][0]
        alone = with_last(added, terms, last)
        if not trees.uses(alone, terms[1]):
            return call("join", ("list", start[1][:-1]), call("iterate", ("fn", [last[1]], alone), start[1][-1]))
        state = ("fn", [terms[1]], step)
        return call("join", ("list", start[1][:-1]), call("map", function(lambda x: call("last", x), (True,)), call("iterate", state, start)))

    def first_folds(self, source, f, env):
        if source[0] == "call" and source[1] == "from":
            step = source[2][1] if len(source[2]) > 1 else num(1)
            return call("folds", self.function(f, env, False, False), source[2][0], call("from", binary("+", source[2][0], step), step))
        raise Unreadable("a fold without a start")

    def mapped(self, f, source, env):
        if f[0] == "name" and isinstance(env.get(f[1]), Recursive):
            return "recurrence", env[f[1]], source, env, f[1]
        return call("map", self.function(f, env, trees.has_lists(source)), source)

    def lifted(self, tree, env):
        """IntegerLength[Prime[Range[99]], 2] as a map over Range[99]"""
        arguments = tree[2]
        found = [i for i, part in enumerate(arguments) if self.is_long(part, env)]
        if not found:
            raise Unreadable("no list of terms")
        sources = []
        for i in found:
            if arguments[i] not in [source for source, _ in sources]:
                sources.append((arguments[i], i))
        if len(sources) > 2:
            raise Unreadable("many lists of terms")
        lists = [self.top(source, env) for source, _ in sources]
        if "recurrence" in [one[0] for one in lists]:
            raise Unreadable("a function of a recurrence")

        def body(*names):
            given = {id: name for (source, id), name in zip(sources, names)}
            parts = [("tree", given[next(i for source, i in sources if source == part)]) if at in found else part for at, part in enumerate(arguments)]
            return self.ev(("of", tree[1], parts), env)
        return call("map", function(body, [trees.has_lists(one) for one in lists]), *lists)

    def is_long(self, tree, env):
        """Does it have the list of numbers that all terms come from?"""
        if tree[0] == "name":
            value = env.get(tree[1])
            return isinstance(value, Delayed) and self.is_long(value.tree, value.env)
        if tree[0] != "of":
            return False
        head = head_of(tree)
        if head in ("Range", "Table", "Array", "NestList", "FoldList", "vector"):
            return True
        if head in ("Part", "First") and tree[2] and self.real_digits_id(tree[2][0]):
            return True
        if head in ("Map", "ParallelMap", "MapApply", "apply", "select"):
            return self.is_long(tree[2][1], env)
        if head in ("Select", "Accumulate", "Rest", "Most", "Flatten", "Union", "Drop", "Take", "Differences", "Join", "Sort", "Partition"):
            return any(self.is_long(part, env) for part in tree[2])
        return head in LISTABLE and any(self.is_long(part, env) for part in tree[2])

    def top_table(self, body, iterator, env):
        if head_of(iterator) != "List":
            raise Unreadable("a table with the same everywhere")
        parts = iterator[2]
        if parts[0][0] != "name" or len(parts) < 2:
            raise Unreadable("an iterator")
        if len(parts) == 2 and (self.is_long(parts[1], env) or head_of(parts[1]) == "List"):
            source = self.top(parts[1], env) if head_of(parts[1]) != "List" else self.ev(parts[1], env)
        else:
            first = self.ev(parts[1], env) if len(parts) > 2 else num(1)
            source = call("from", first, *([self.ev(parts[3], env)] if len(parts) > 3 else []))
        name = parts[0][1]
        if tree_is_call(body, name) and isinstance(env.get(head_of(body)), Recursive):
            return "recurrence", env[head_of(body)], source, env, head_of(body)
        return call("map", function(lambda x: self.value_of(body, {**env, name: x}), (trees.has_lists(source),)), source)

    def remembering_loop(self, tree, env):
        """The same for any loop, with all that it changes in a state. OUT has what one step adds."""
        head, arguments = head_of(tree), tree[2]
        if head == "For" and len(arguments) == 4:
            return self.after(arguments[0], env, lambda env: self.remembering_loop(
                of("While", arguments[1], sequence([*statements_of(arguments[3]), *statements_of(arguments[2])])), env))
        if head in ("for", "forprime"):
            index, first = arguments[0][2]
            after = of("Plus", index, ("number", 1))
            more = [of("Set", index, after if head == "for" else of("NextPrime", index))]
            body = arguments[2]
        elif head == "Do" and len(arguments) == 2:
            index, first, more = ("name", "$index"), ("number", 1), []
            if head_of(arguments[1]) == "List":
                parts = arguments[1][2]
                index, first = (parts[0], parts[1] if len(parts) > 2 else first) if len(parts) > 1 else (index, first)
            more, body = [of("Set", index, of("Plus", index, ("number", 1)))], arguments[0]
        elif head in ("While", "while"):
            index, first, more, body = ("name", "$index"), ("number", 1), [], arguments[1]
        else:
            raise Unreadable("another loop")
        kept = set()

        def changed(part):  # Print[x] adds to OUT, and so does AppendTo[list, x]
            if not isinstance(part, tuple) or part[0] != "of":
                return part
            head, inside = head_of(part), [changed(one) for one in part[2]]
            if head in ("Print", "print1", "print", "Sow"):
                return sequence([of("AppendTo", OUT, one) for one in inside if one[0] != "text"])
            if head == "Set" and head_of(inside[1]) == "Append" and inside[1][2][0] == inside[0]:
                head, inside = "AppendTo", [inside[0], inside[1][2][1]]
            if head in ("AppendTo", "listput"):
                kept.add(inside[0][1])
                return sequence([of("AppendTo", OUT, inside[1]), of("AppendTo", *inside)])
            return part[0], part[1], inside

        body = changed(body)
        if not contains(body, ("AppendTo",)) or len(kept) > 1:
            raise Unreadable("a loop that adds nothing, or to several lists")

        def only_out(part):  # without the list itself if nothing needs it
            return (part[0], part[1], [only_out(one) for one in part[2] if head_of(one) != "AppendTo" or one[2][0] == OUT]) if part[0] == "of" else part

        if not any(uses_name(only_out(body), name) for name in kept):
            body, kept = only_out(body), set()
        names = [name for name in dict.fromkeys([index[1], *names_set(body), *names_set(more)]) if name != LEFT]
        if DONE in names or LEFT in names_set(body):
            raise Unreadable("a loop that ends")

        def go(env):
            start = {**env, **{name: num(0) for name in names if not isinstance(env.get(name), (tuple, Delayed))}, index[1]: self.ev(first, env), OUT[1]: ("list", [])}
            start = {**start, **{name: self.name(name, start) for name in names}}
            pack = lambda env: ("list", [env[name] for name in names])

            def step(state):
                inside = {**env, **self.unpacked(names, state, start), OUT[1]: ("list", [])}
                return self.after(sequence([*statements_of(body), *more]), inside, pack)
            place = num(names.index(OUT[1]) + 1)
            return call("flat", call("map", function(lambda state: call("at", state, place), (True,)), call("drop", call("iterate", function(step, (True,)), pack(start)), num(1))))
        return go(env)

    def top_loop(self, tree, env):
        """Do[If[c, AppendTo[list, k]], {k, 99}] and the like: what it adds to the list or prints"""
        head, arguments = head_of(tree), tree[2]
        if head == "Do" and len(arguments) == 2:
            body, iterator = arguments
            if head_of(iterator) != "List" or len(iterator[2]) < 2 or iterator[2][0][0] != "name":
                raise Unreadable("a loop over something else")
            name = iterator[2][0][1]
            source = self.top(of("Range", *(iterator[2][1:] if len(iterator[2]) > 2 else iterator[2][1:])), env)
        elif head in ("for", "forprime", "forstep"):
            name, first = arguments[0][2][0][1], self.ev(arguments[0][2][1], env)
            body = arguments[-1]
            source = call("from", first, *([self.ev(arguments[2], env)] if head == "forstep" else []))
            if head == "forprime":
                source = call("filter", function(lambda p: call("isprime", p)), source)
        elif head == "For":
            start, _, step, *bodies = arguments
            if head_of(start) != "Set" or not bodies or step != of("Set", start[2][0], of("Plus", start[2][0], ("number", 1))):
                raise Unreadable("another loop")
            name, body = start[2][0][1], bodies[0]
            source = call("from", self.ev(start[2][1], env))
        else:
            raise Unreadable("another loop")

        def added(tree, env):
            """The list of what the statements add"""
            statements = statements_of(tree)
            if len(statements) > 1:
                first, rest = statements[0], sequence(statements[1:])
                if contains(first, ADDING):
                    if not contains(rest, ADDING):
                        return added(first, env)
                    raise Unreadable("a loop with several lists")
                return self.after(first, env, lambda env: added(rest, env))
            if not statements:
                return "list", []
            head, arguments = head_of(statements[0]), statements[0][2] if statements[0][0] == "of" else []
            if head == "Set" and head_of(arguments[1]) == "Append" and arguments[1][2][0] == arguments[0]:  # a = Append[a, x]
                head, arguments = "AppendTo", arguments[1][2]
            if head in ("AppendTo", "listput"):
                return "list", [self.value_of(arguments[1], env)]
            if head in ("Print", "print1", "print", "Sow"):
                return "list", [self.value_of(part, env) for part in arguments if part[0] != "text"]
            if head in ("If", "if"):
                return self.with_sets(arguments[0], env, lambda condition, env: call(
                    "if", self.ev(condition, env), added(arguments[1], env), added(arguments[2], env) if len(arguments) > 2 else ("list", [])))
            if head in ("Module", "Block"):
                return added(arguments[1], self.with_locals(arguments[0], env))
            raise Unreadable("a loop that adds nothing")

        body = function(lambda x: added(body, {**env, name: x}))
        if body[2][0] == "call" and body[2][1] == "if" and body[2][2][1:] == [("list", [("var", body[1][0])]), ("list", [])]:
            return call("filter", ("fn", body[1], body[2][2][0]), source)
        if body[2][0] == "list" and len(body[2][1]) == 1:
            return call("map", ("fn", body[1], body[2][1][0]), source)
        return call("flat", call("map", body, source))

    def top_statement(self, tree, env):
        """env after a statement of the whole program"""
        if tree[0] == "define":
            return {**env, tree[1]: tree[2]}
        if head_of(tree) == "Set":
            target, value = tree[2]
            if head_of(value) == "Set" and target[0] == value[2][0][0] == "name":
                return self.top_statement(of("Set", target, value[2][1]), self.top_statement(value, env))
            if target[0] == "name":
                if head_of(value) == "Function" or value[0] == "name" and value[1] not in env:
                    return {**env, target[1]: lambda *values: self.applied(value, list(values), env)}
                return {**env, target[1]: Delayed(value, env)}
            if target[0] == "of" and head_of(target) not in ("Part", "List", "Options", "Attributes", None):
                return self.defined(target, value, env)
        return env


def with_last(tree, terms, last):
    """The same with a name for the last one of these terms"""
    if tree in (call("last", terms), call("at", terms, num(-1))):
        return last
    return trees.with_children(tree, [with_last(part, terms, last) for part in trees.children(tree)])


def tree_is_call(tree, name):
    return tree[0] == "of" and tree[1][0] == "name" and tree[2] == [("name", name)]


# ---- from PARI ----

def from_pari(tree):
    """A tree of the Parser of oeis_pari.py as one for the Reader"""
    if tree is None:
        return None
    kind = tree[0]
    if kind in ("number", "text"):
        return tree
    if kind == "name":
        return ("name", tree[1])
    parts = lambda some: [from_pari(part) for part in some]
    if kind == "sequence":
        return sequence(parts(tree[1]))
    if kind == "define":
        return of("Set", ("of", ("name", tree[1]), [("default", name, from_pari(default)) if default else ("blank", name) for name, default in tree[2]]), from_pari(tree[3]))
    if kind == "assign":
        return of("Set", from_pari(tree[1]), from_pari(tree[2]))
    if kind == "closure":
        return of("Function", of("List", *[("name", name) for name in tree[1]]), from_pari(tree[2]))
    if kind == "binary":
        sign, a, b = tree[1], *parts(tree[2:])
        signs = {"+": "Plus", "-": "Subtract", "*": "Times", "/": "Divide", "^": "Power", "%": "Mod", "\\": "Quotient", "&&": "And", "&": "And",
                 "||": "Or", "|": "Or", "==": "==", "===": "==", "!=": "!=", "<>": "!=", "<": "<", "<=": "<=", ">": ">", ">=": ">="}
        if sign == ">>":
            return of("BitShiftRight", a, b)
        if sign == "<<":
            return of("BitShiftLeft", a, b)
        if sign not in signs:
            raise Unreadable(f"a {sign}")
        return of(signs[sign], a, b)
    if kind in ("negative", "not", "length", "factorial", "transposed"):
        names = {"negative": "Minus", "not": "Not", "length": "Length", "factorial": "Factorial", "transposed": "Evaluate"}
        return of(names[kind], from_pari(tree[1]))
    if kind == "index":
        return of("Part", from_pari(tree[1]), *parts(tree[2]))
    if kind == "list":
        return of("List", *parts(tree[1]))
    if kind == "range":
        return of("Range", *parts(tree[1:]))
    if kind == "set":
        return of("set", from_pari(tree[1]), ("name", tree[2]), from_pari(tree[3]), from_pari(tree[4]))
    if kind == "call":
        name, arguments = tree[1], [] if tree[2] == [("sequence", [])] else parts(tree[2])
        if name in ("List", "Vec") and not arguments:
            return of("List")
        return ("of", ("name", {"List": "Evaluate", "Set": "Union", "while": "While"}.get(name, name)), arguments)
    raise Unreadable(f"a {kind} in PARI")


# ---- whole programs ----

def in_n(tree, offset):
    """(first terms, expression) for a list that is a function of each whole number from some place on"""
    first = []
    if tree[0] == "call" and tree[1] == "join" and len(tree[2]) == 2 and tree[2][0][0] == "list" and all(part[0] == "num" for part in tree[2][0][1]):
        first, tree = [part[1] for part in tree[2][0][1]], tree[2][1]
    dropped = 0
    while tree[0] == "call" and tree[1] == "drop" and tree[2][1][0] == "num":
        dropped, tree = dropped + tree[2][1][1], tree[2][0]
    bodies = []
    while tree[0] == "call" and tree[1] == "map" and len(tree[2]) == 2:
        bodies.append(tree[2][0])
        tree = tree[2][1]
    if tree[0] != "call" or tree[1] != "from" or any(part[0] != "num" for part in tree[2]):
        return None
    start, step = tree[2][0][1], tree[2][1][1] if len(tree[2]) > 1 else 1
    value = binary("+", binary("*", num(step), N), num(start + step * (dropped - offset - len(first))))
    for body in reversed(bodies):
        value = let(value, lambda x: trees.replaced(renamed(body[2]), body[1][0], x))
    return first, value


def renamed(tree):
    """The same tree with other names, so that it can be there twice"""
    if tree[0] in ("fn", "let"):
        names = tree[1] if tree[0] == "fn" else [tree[1]]
        parts = [renamed(part) for part in tree[2:]]
        new = [new_name(name in trees.list_names)[1] for name in names]
        for old, other in zip(names, new):
            parts = [trees.replaced(part, old, ("var", other)) for part in parts]
        return (tree[0], new if tree[0] == "fn" else new[0], *parts)
    return trees.with_children(tree, [renamed(part) for part in trees.children(tree)])


def recurrence(reader, whole):
    """(first terms, expression) for a[n_] := ... with earlier terms"""
    _, f, source, env, name = whole
    if f.body is None or source[1] != "from" or len(source[2]) > 1 or source[2][0][0] != "num":
        raise Unreadable("another recurrence")
    start = source[2][0][1]
    first = []
    while start + len(first) in f.first:
        value = trees.simple(f.first[start + len(first)])
        if value[0] != "num":
            raise Unreadable("a first term that isn't a number")
        first.append(value[1])
    place = binary("+", N, num(start - reader.offset))
    tree = reader.bound([f.parameter], [place], f.body, env) if place == N else reader.value_of(f.body, {**env, f.parameter: place})
    return first, trees.replaced(tree, "$shift", num(reader.offset - start))


def texts(reader, tree):
    """The ways to write a list of all terms: [(first terms, text)]"""
    if tree[0] == "recurrence":
        first, tree = recurrence(reader, tree)
        return [(first, trees.written(trees.simple(tree)))]
    tree = trees.simple(tree)
    if not trees.is_stream(tree) and not is_list(tree):
        raise Unreadable("no list of terms")
    if found := in_n(tree, reader.offset):
        return [(found[0], trees.written(trees.simple(found[1])))]
    if trees.has(tree, lambda part: part == N or part[0] == "earlier"):
        raise Unreadable("a name without a value")
    found = [([], trees.written(tree))]
    if trees.has_lists(tree):
        found = [([], trees.written(call("flat", tree)))]
    return found


def definitions(reader, name, env, start):
    """What a function of a PARI program gives: a(n), or the numbers for which it is 1"""
    f = env[name]
    if isinstance(f, Recursive):
        if name == "a" or re.fullmatch(r"A\d{6}", name):
            yield "recurrence", f, call("from", num(reader.offset)), env, name
        return
    if not isinstance(f, Closure) or not f.parameters or any(default is None for _, default in f.parameters[1:]):
        return
    if name.lower().startswith("is") or name in ("ok", "test", "isok"):
        for first in dict.fromkeys((1, 0, start)):
            if first <= max(start, 0):
                yield call("filter", function(lambda x: reader.of_user(name, [x], env)), call("from", num(first)))
    else:
        yield call("map", function(lambda x: reader.of_user(name, [x], env)), call("from", num(reader.offset)))


def suggestions(text, offset, start, errors=None):
    """[(first terms, expression)] for an entry in the OEIS format. start: its first term. errors: gets why programs fail.
    For each program, those of its last line come first, because the ones before are often only functions that it needs"""
    found, groups = [], []

    def keep(make):
        try:
            groups.append(list(make()))
        except (Unreadable, RecursionError, IndexError, KeyError, ValueError, TypeError, AttributeError) as error:
            if errors is not None:
                errors.append(f"{type(error).__name__}: {error}" if not isinstance(error, Unreadable) else str(error))

    for translate, program in programs(text):
        if len(program) > LARGEST_PROGRAM:
            continue
        is_mathematica = translate is mathematica
        env = {}
        groups.clear()
        reader = Reader(offset)
        def loops(statement, env):
            if head_of(statement) in ("Do", "for", "forprime", "For", "While", "while"):
                keep(lambda: texts(reader, reader.remembering_loop(statement, env)))

        for line in (mathematica_lines if is_mathematica else pari_lines)(program if is_mathematica else REMEMBERED.sub(r"(\4)", program)):
            try:
                if is_mathematica:
                    tree = MathematicaParser(line).program()
                else:
                    tree = from_pari(PariParser(line).line())
            except (Unreadable, RecursionError) as error:
                if errors is not None:
                    errors.append(f"parser: {error}")
                continue
            for statement in statements_of(tree):
                before = env
                reader.steps = 0
                try:
                    env = reader.top_statement(statement, env)
                except (Unreadable, RecursionError, IndexError, KeyError) as error:
                    if errors is not None:
                        errors.append(str(error))
                    continue
                if is_mathematica:
                    is_definition = head_of(statement) == "Set" and statement[2][0][0] != "name"
                    if not is_definition and statement[0] == "of":
                        keep(lambda: texts(reader, reader.top(statement, before)))
                        loops(statement, before)
                elif head_of(statement) == "Set" and statement[2][0][0] == "of" and head_of(statement[2][0]) in env:
                    keep(lambda: [one for tree in definitions(reader, head_of(statement[2][0]), env, start) for one in texts(reader, tree)])
                elif head_of(statement) in ("for", "forprime", "forstep", "vector", "select", "apply", "set", "concat", "Evaluate", "while", "While"):
                    keep(lambda: texts(reader, reader.top(statement, before)))
                    loops(statement, before)
        found += [one for group in reversed(groups) for one in group]
    return list(map(lambda one: (list(one[0]), one[1]), dict.fromkeys((tuple(first), text) for first, text in found)))
