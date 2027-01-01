"""The trees of the language of src/native/digit_lists.cpp, and how to write them. Only for list_programs.py and digit_lists.py.

  ("num", 5), ("var", "x"), ("list", [trees]), ("bin", "+", a, b), ("neg", a), ("fact", a), ("fn", ["x"], body),
  ("call", "count", [trees]), ("term", 40, tree) for A000040(tree), ("earlier", tree) for a(tree), ("let", "x", value, body)

Names are unique in a tree, so nothing can be confused when a part of one moves to another place. written() makes short ones.
"""

from itertools import count, product

from formula_trees import Unreadable

TOO_LONG = 1500  # characters of an expression
N = "var", "n"
LISTS = {"digits", "bits", "fixeddigits", "negadigits", "mixeddigits", "balanced", "zeckendorf", "range", "map", "filter", "take", "drop", "join", "flat",
         "diff", "totals", "distinct", "folds", "places", "reverse", "sort", "unique", "runs", "runlengths", "tally", "parts", "blocks",
         "without", "common", "rotate", "transpose", "permutations", "subsets", "tuples", "repeat", "put", "divisors", "factors"}
STREAMS = {"from", "iterate"}
PASSED_ON = {"map": 1, "filter": 1, "take": 0, "drop": 0, "flat": 0, "diff": 0, "totals": 0, "distinct": 0, "folds": 2, "runs": 0, "places": 1}
numbers = count(1)
list_names = set()  # the names that stand for lists


def num(value):
    return "num", value


def call(name, *arguments):
    return "call", name, list(arguments)


def binary(sign, a, b):
    if a[0] == b[0] == "num":
        x, y = a[1], b[1]
        if sign in "+-*":
            return num({"+": x + y, "-": x - y, "*": x * y}[sign])
        if sign == "/" and y and x % y == 0:
            return num(x // y)
        if sign == "%" and y > 0:
            return num(x % y)
        if sign == "^" and 0 <= y < 200:
            return num(x**y)
    if b == num(0) and sign in "+-" or b == num(1) and sign in "*/^":
        return a
    if a == num(0) and sign == "+" or a == num(1) and sign == "*":
        return b
    if sign in "+-" and b[0] == "num" and a[0] == "bin" and a[1] in "+-" and a[3][0] == "num":  # x + 1 - 1
        total = (a[3][1] if a[1] == "+" else -a[3][1]) + (b[1] if sign == "+" else -b[1])
        return binary("+", a[2], num(total)) if total >= 0 else binary("-", a[2], num(-total))
    if sign == "+" and b[0] == "num" and b[1] < 0:
        return binary("-", a, num(-b[1]))
    if sign == "*":  # n*sum(p/q) as sum(n*p/q), because there are no fractions
        for x, total in ((a, b), (b, a)):
            if x[0] in ("num", "var") and total[:2] == ("call", "sum") and total[2][0][:2] == ("call", "map") and len(total[2][0][2]) == 2:
                f, source = total[2][0][2]
                if f[0] == "fn" and f[2][:2] == ("bin", "/"):
                    return call("sum", call("map", ("fn", f[1], binary("/", binary("*", x, f[2][2]), f[2][3])), source))
    return "bin", sign, a, b


def negative(a):
    return num(-a[1]) if a[0] == "num" else ("neg", a)


def equal(a, b):
    return "bin", "=", a, b


def negated(a):
    if a[0] == "num":
        return num(int(not a[1]))
    if a[0] == "call" and a[1] == "not":
        return a[2][0]
    if a[0] == "bin" and a[1] in ("=", "<>"):
        return "bin", "<>" if a[1] == "=" else "=", a[2], a[3]
    return call("not", a)


def new_name(is_list=False):
    name = f"@{next(numbers)}"
    if is_list:
        list_names.add(name)
    return "var", name


def function(body, lists=(False,)):
    """("fn", ...) from a Python function of trees"""
    names = [new_name(is_list) for is_list in lists]
    return "fn", [name[1] for name in names], body(*names)


def is_list(tree):
    kind = tree[0]
    if kind == "list":
        return True
    if kind == "var":
        return tree[1] in list_names
    if kind == "let":
        return is_list(tree[3])
    if kind == "bin":
        return tree[1] in "+-*/%^" and (is_list(tree[2]) or is_list(tree[3]))
    if kind in ("neg", "term"):
        return is_list(tree[-1])
    if kind == "call":
        name, arguments = tree[1:]
        if name == "if":
            return is_list(arguments[1]) or is_list(arguments[2])
        if name in ("first", "last", "at"):
            return has_lists(arguments[0])
        if name == "nest" or name == "fold":
            return is_list(arguments[1])
        if name == "while":
            return is_list(arguments[2])
        if name in ("sum", "max", "min") and name == "sum":
            return has_lists(arguments[0])
        if name in ("quo", "abs", "xor", "bitand", "bitor"):
            return any(map(is_list, arguments))
        return name in LISTS or name in STREAMS
    return False


def has_lists(tree):
    """Is it a list of lists?"""
    if tree[0] == "list":
        return bool(tree[1]) and is_list(tree[1][0])
    if tree[0] == "let":
        return has_lists(tree[3])
    if tree[0] == "call":
        name, arguments = tree[1:]
        if name in ("runs", "parts", "blocks", "permutations", "subsets", "tuples", "tally", "factors", "transpose"):
            return True
        if name in ("digits", "bits"):
            return is_list(arguments[0])
        if name == "map":
            return is_list(arguments[0][2])
        if name in ("iterate", "folds"):
            return is_list(arguments[1])
        if name in ("filter", "take", "drop", "reverse", "sort", "unique", "distinct", "without", "common", "join", "rotate"):
            return has_lists(arguments[1 if name == "filter" else 0])
    return False


def is_stream(tree):
    """Is it a list without an end, or one that is calculated step by step?"""
    if tree[0] == "let":
        return is_stream(tree[3])
    if tree[0] != "call":
        return False
    name, arguments = tree[1:]
    if name in STREAMS:
        return True
    if name == "join":
        return any(map(is_stream, arguments))
    return name in PASSED_ON and is_stream(arguments[PASSED_ON[name]])


def let(value, body):
    """body(value), where the value is only calculated once"""
    if value[0] in ("num", "var", "fn") or is_stream(value):
        return body(value)
    name = new_name(is_list(value))
    return "let", name[1], value, body(name)


def children(tree):
    kind = tree[0]
    if kind in ("num", "var"):
        return []
    if kind == "list":
        return tree[1]
    if kind in ("bin", "let", "call", "fn", "term"):
        return tree[2] if kind == "call" else tree[2:]
    return tree[1:]


def with_children(tree, parts):
    kind = tree[0]
    if kind in ("num", "var"):
        return tree
    if kind == "list":
        return kind, parts
    if kind == "call":
        return kind, tree[1], parts
    if kind in ("bin", "let", "fn", "term"):
        return (*tree[:2], *parts)
    return (kind, *parts)


def replaced(tree, name, value):
    if tree == ("var", name):
        return value
    return with_children(tree, [replaced(part, name, value) for part in children(tree)])


def uses(tree, name, inside=False):
    """How often a name is used. Inside a function, it counts many times."""
    if tree == ("var", name):
        return 2 if inside else 1
    return sum(uses(part, name, inside or tree[0] == "fn") for part in children(tree))


def has(tree, what):
    return what(tree) or any(has(part, what) for part in children(tree))


def simple(tree):
    """Without the names for values that are used at most once"""
    parts = [simple(part) for part in children(tree)]
    tree = with_children(tree, parts)
    if tree[0] == "let" and (uses(tree[3], tree[1]) <= 1 or tree[2][0] in ("num", "var")):
        return simple(replaced(tree[3], tree[1], tree[2]))
    if tree[0] == "bin":
        return binary(*tree[1:])
    if tree[0] == "call":
        name = tree[1]
        if name == "not":
            return negated(parts[0])
        if name == "if" and parts[0][0] == "num":
            return parts[1] if parts[0][1] else parts[2]
        if name == "flat" and is_list(parts[0]) and not is_stream(parts[0]) and parts[0][0] == "call" and parts[0][1] == "digits" and not is_list(parts[0][2][0]):
            return parts[0]
        if name in ("and", "or"):
            kept = []
            for part in parts:
                kept += part[2] if part[0] == "call" and part[1] == name else [part]
            kept = [part for part in kept if part != num(int(name == "and"))]
            if num(int(name == "or")) in kept:
                return num(int(name == "or"))
            return kept[0] if len(kept) == 1 else call(name, *kept) if kept else num(int(name == "and"))
    return tree


LETTERS = [letter for letter in "xyzbcdefghijklmopqrstuvw"] + [a + b for a, b in product("xyz", "bcdefghijklmopqrstuvw")]
ORDER = {"=": 1, "<>": 1, "<": 1, "<=": 1, ">": 1, ">=": 1, "+": 2, "-": 2, "*": 3, "/": 3, "%": 3, "^": 4}


def written(tree):
    names = {"n": "n"}

    def name_of(name):
        if name not in names:
            if len(names) > len(LETTERS):
                raise Unreadable("too many names")
            names[name] = LETTERS[len(names) - 1]
        return names[name]

    def write(tree, least=0):
        kind = tree[0]
        if kind == "num":
            return str(tree[1]) if tree[1] >= 0 else f"({tree[1]})" if least > 2 else str(tree[1])
        if kind == "var":
            return name_of(tree[1])
        if kind == "list":
            return f"[{','.join(map(write, tree[1]))}]"
        if kind == "fn":
            parameters = ",".join(map(name_of, tree[1]))
            return f"({parameters})->{write(tree[2])}" if len(tree[1]) > 1 else f"{parameters}->{write(tree[2])}"
        if kind == "let":
            return f"let({name_of(tree[1])},{write(tree[2])},{write(tree[3])})"
        if kind == "term":
            return f"A{tree[1]:06}({write(tree[2])})"
        if kind == "earlier":
            return f"a({write(tree[1])})"
        if kind == "call":
            return f"{tree[1]}({','.join(map(write, tree[2]))})"
        if kind == "neg":
            text = "-" + write(tree[1], 3)
            return f"({text})" if least > 1 else text
        if kind == "fact":
            return write(tree[1], 5) + "!"
        sign, a, b = tree[1:]
        order = ORDER[sign]
        text = write(a, order + (sign == "^" or order == 1)) + sign + write(b, order + (sign != "^"))
        return f"({text})" if order < least else text

    text = write(tree)
    if len(text) > TOO_LONG:
        raise Unreadable("a long expression")
    return text
