"""Reads programs with helper functions from OEIS entries, such as Maple's

  b:= proc(n, i) option remember; `if`(n=0, 1, `if`(i<1, 0, expand(add(x^j*b(n-i*j, i-1), j=0..n/i)))) end:
  T:= n-> (p-> seq(coeff(p, x, i), i=0..degree(p)))(b(n$2)):
  seq(T(n), n=0..14);

and writes them in the language of src/native/programs.hpp:

  b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^j*b(n-i*j,i-1))));coef(b(n,n),k)

suggestions(text) gives those of an entry, each with the layout that the last line of the program says, such as "rows 0 0
degree(b(n,n))". The program fit_triangle then checks which of them give the terms. program_trees.py reads Maple and
Mathematica. The programs are data, and never run as code. What isn't known here is an Unreadable error, and that program is
left out.
"""

import re

import oeis_triangles
from formula_trees import Unreadable
from oeis_code import COMMENT
from program_trees import Maple, Mathematica

LARGEST = 6000   # characters of a program in an entry
LONGEST = 2500   # of a program that is written
MOST_SUGGESTIONS = 8
SMALLEST_LIMIT = 5   # A number with a name that is at least that, such as nmax = 20, could be the number of terms to print
# sum(i=1,40,...) too, but sum(d=0,9,...) is about digits
WITH_LIMIT = re.compile(r"\b(?:sum|product|list)\(\w+=(?:[^,()]|\([^()]*\))*,\d{2,},")
ERRORS = (Unreadable, RecursionError, IndexError, ValueError, TypeError, KeyError)

# Names that are never the x of polynomials
VALUES = {"infinity", "Infinity", "NULL", "Nothing", "Pi", "E", "I", "Automatic", "FAIL", "true", "false", "True", "False", "%"}

COMPARED, ADDED, TIMES, SIGNED, ATOM = range(5)  # how strongly the outermost sign of a text binds

# What functions are in the language: {0} is an argument, and {a} the same in brackets if it needs them
SAME = "{0}"
MAPLE = {
    "expand": SAME, "simplify": SAME, "normal": SAME, "factor": SAME, "collect": SAME, "unapply": None, "evalf": None, "eval": None,
    "abs": "abs({0})", "signum": "sign({0})", "floor": "floor({0})", "ceil": "ceiling({0})", "trunc": "floor({0})", "round": "floor({a}+1/2)",
    "iquo": "floor({a}/{b})", "irem": "{a}%{b}", "modp": "{a}%{b}", "mod": "{a}%{b}", "igcd": "gcd({*})", "gcd": "gcd({*})",
    "ilcm": "lcm({*})", "lcm": "lcm({*})", "binomial": "binomial({0},{1})", "factorial": "{a}!", "isqrt": "isqrt({0})", "ilog2": "ilog({0},2)",
    "ilog10": "ilog({0},10)", "isprime": "isprime({0})", "ithprime": "A000040({0})", "numbpart": "A000041({0})", "pi": "A000720({0})",
    "phi": "A000010({0})", "tau": "A000005({0})", "mobius": "A008683({0})", "bigomega": "A001222({0})", "bell": "A000110({0})",
    "fibonacci": "A000045({0})", "Stirling2": "stirling2({0},{1})", "Stirling1": "(-1)^({a}-{b})*stirling1({0},{1})",
    "nextprime": "first(p_={0}+1,isprime(p_))", "prevprime": "{a}-first(p_=1,isprime({a}-p_))", "ifactors": "[1,factors({0})]", "stirling2": "stirling2({0},{1})", "nops": "len({0})", "coeff": "coef({0},{2})", "degree": "degree({0})",
    "ldegree": "lowest({0})", "divisors": "divisors({0})", "issqr": "if(isqrt({0})^2={a},1,0)", "numer": "numerator({0})",
    "denom": "denominator({0})", "member": "has({1},{0})", "catalan": "A000108({0})", "factorset": "list(d:factors({0}),d[1])",
}
MATHEMATICA = {
    "Expand": SAME, "Simplify": SAME, "FullSimplify": SAME, "Together": SAME, "Factor": SAME, "Cancel": SAME, "Collect": SAME, "ExpandAll": SAME,
    "Evaluate": SAME, "FunctionExpand": SAME, "PowerExpand": SAME, "Apart": SAME, "Abs": "abs({0})", "Sign": "sign({0})", "Floor": "floor({0})",
    "Ceiling": "ceiling({0})", "IntegerPart": "floor({0})", "Quotient": "floor({a}/{b})", "Mod": "{a}%{b}", "GCD": "gcd({*})", "LCM": "lcm({*})",
    "Binomial": "binomial({0},{1})", "Factorial": "{a}!", "PrimeQ": "isprime({0})", "Prime": "A000040({0})", "PartitionsP": "A000041({0})",
    "PartitionsQ": "A000009({0})", "PrimePi": "A000720({0})", "EulerPhi": "A000010({0})", "MoebiusMu": "A008683({0})",
    "PrimeOmega": "A001222({0})", "PrimeNu": "A001221({0})", "BellB": "A000110({0})", "LucasL": "A000032({0})", "CatalanNumber": "A000108({0})",
    "StirlingS2": "stirling2({0},{1})", "StirlingS1": "(-1)^({a}-{b})*stirling1({0},{1})", "Length": "len({0})", "Coefficient": "coef({0},{2})",
    "Exponent": "degree({0})", "CoefficientList": "coefs({0})", "Divisors": "divisors({0})", "Numerator": "numerator({0})",
    "Denominator": "denominator({0})", "EvenQ": "{a}%2=0", "OddQ": "{a}%2=1", "Divisible": "{a}%{b}=0", "Reverse": "reverse({0})",
    "Sort": "sort({0})", "Union": "set(join({*}))", "DeleteDuplicates": "set({0})", "Join": "join({*})", "Append": "join({0},[{1}])",
    "Prepend": "join([{1}],{0})", "Rest": "slice({0},2,len({0}))", "Most": "slice({0},1,len({0})-1)", "First": "{a}[1]", "Last": "{a}[-1]",
    "MemberQ": "has({0},{1})", "FreeQ": "not(has({0},{1}))", "Total": "sum(d_:{0},d_)", "FactorInteger": "factors({0})",
    "Delete": "remove({0},{1})", "BitXor": "xor({0},{1})", "BitAnd": "bitand({0},{1})", "BitOr": "bitor({0},{1})", "Not": "not({0})",
    "Positive": "{a}>0", "NonNegative": "{a}>=0", "Negative": "{a}<0", "TrueQ": SAME, "Count": "count({0},{1})", "Identity": SAME,
    "NextPrime": "first(p_={0}+1,isprime(p_))", "Round": "floor({a}+1/2)", "IntegerQ": "denominator({0})=1", "DigitSum": "sum(d_:digits({0},10),d_)",
    "Flatten": "flat({0})", "Plus": "sum(d_:[{*}],d_)", "Times": "product(d_:[{*}],d_)", "Divide": "{a}/{b}", "Subtract": "{a}-{b}",
}
WRAPPERS = {"Flatten", "print", "TableForm", "MatrixForm", "Column", "Grid", "Print", "ColumnForm", "op", "Short", "Evaluate", "lprint", "Catenate"}
# They work on each item of a list
EACH_ITEM = {"CoefficientList", "Expand", "ExpandAll", "Factor", "Simplify", "FullSimplify", "Together", "Numerator", "Denominator", "Abs"}
ROWS = {"seq", "Table", "CoefficientList", "Join", "Reverse", "Rest", "Most", "Drop", "Take", "op", "sort", "Sort", "Union", "Append", "Prepend",
        "DeleteCases", "Select", "IntegerDigits", "Differences", "Accumulate", "ConstantArray", "Complement", "Intersection", "Array", "Range", "DeleteDuplicates", "Flatten", "FoldList", "Divisors", "divisors", "map", "Map"}
# Functions that neither language of ours has. They are added to a program that needs them
LIBRARY = {
    "multinomial_": "multinomial_(n,l)=n!/product(d:l,d!)",
    "qbinomial_": "qbinomial_(n,k,q)=if(or(k<0,k>n),0,if(q=1,binomial(n,k),product(i=1,k,(q^(n-k+i)-1))/product(i=1,k,(q^i-1))))",
    "rising_": "rising_(a,n)=product(i=0,n-1,a+i)",
    "falling_": "falling_(a,n)=product(i=0,n-1,a-i)",
    "double_": "double_(n)=if(n<2,1,n*double_(n-2))",
    "fibonacci_": "fibonacci_(n,c)=if(n=0,0,if(n=1,1,c*fibonacci_(n-1,c)+fibonacci_(n-2,c)))",
    "partitions_": "partitions_(n,m)=if(n=0,[[]],let(b=min(n,m),flat(list(i=0,b-1,list(p:partitions_(n-b+i,b-i),join([b-i],p))))))",
    "tuples_": "tuples_(l,n)=if(n=0,[[]],flat(list(a:l,list(p:tuples_(l,n-1),join([a],p)))))",
    "subsets_": "subsets_(l,n)=if(n=0,[[]],if(n>len(l),[],join(list(p:subsets_(slice(l,2,len(l)),n-1),join([l[1]],p)),subsets_(slice(l,2,len(l)),n))))",
    "accumulate_": "accumulate_(l)=list(i=1,len(l),sum(j=1,i,l[j]))",
    "differences_": "differences_(l)=list(i=1,len(l)-1,l[i+1]-l[i])",
    "bernoulli_": "bernoulli_(n)=if(n=0,1,-sum(j=0,n-1,binomial(n+1,j)*bernoulli_(j))/(n+1))",
    "valuation_": "valuation_(n,p)=if(n%p=0,1+valuation_(n/p,p),0)",
    "chebyshevt_": "chebyshevt_(n,c)=if(n=0,1,if(n=1,c,2*c*chebyshevt_(n-1,c)-chebyshevt_(n-2,c)))",
    "chebyshevu_": "chebyshevu_(n,c)=if(n<0,0,if(n=0,1,2*c*chebyshevu_(n-1,c)-chebyshevu_(n-2,c)))",
}
FROM_LIBRARY = {"multinomial": ("multinomial_", None), "QBinomial": ("qbinomial_", 3), "Pochhammer": ("rising_", 2), "pochhammer": ("rising_", 2),
                "FactorialPower": ("falling_", 2), "Factorial2": ("double_", 1), "doublefactorial": ("double_", 1), "Fibonacci": ("fibonacci_", 2),
                "Tuples": ("tuples_", 2), "Accumulate": ("accumulate_", 1), "Differences": ("differences_", 1), "BernoulliB": ("bernoulli_", 1),
                "bernoulli": ("bernoulli_", 1), "IntegerExponent": ("valuation_", 2), "padic_ordp": ("valuation_", 2), "ordp": ("valuation_", 2),
                "ChebyshevT": ("chebyshevt_", 2), "ChebyshevU": ("chebyshevu_", 2)}
OUR_NAMES = set(re.findall(r"[a-z]\w*(?=\()", " ".join([*filter(None, MAPLE.values()), *filter(None, MATHEMATICA.values())]))) | {
    "and", "or", "if", "let", "product", "list", "filter", "first", "min", "max", "poly", "diff", "at", "pad", "digits", "replace", "flat"}


class Function:
    """clauses: [(arguments as trees, condition or None, body)], of which the first that fits counts. outer: the names that it
    uses from the function that it is in"""

    def __init__(self, name, clauses, outer=()):
        self.name, self.clauses, self.outer = name, clauses, list(outer)
        self.symbols = set()  # the places of arguments that are always the x of polynomials


def names_of(tree):
    """All names in a tree"""
    if isinstance(tree, tuple):
        if tree[:1] == ("name",):
            return {tree[1]}
        return set().union(*map(names_of, tree), {tree[1]} if tree[:1] in (("pattern",), ("for",)) else set())
    if isinstance(tree, list):
        return set().union(*map(names_of, tree))
    return set()


def walk(tree):
    if isinstance(tree, (tuple, list)):
        if isinstance(tree, tuple) and tree and isinstance(tree[0], str):
            yield tree
        for part in tree:
            yield from walk(part)


def replaced(tree, old, new):
    if tree == old:
        return new
    if isinstance(tree, (tuple, list)):
        return type(tree)(replaced(part, old, new) for part in tree)
    return tree


def with_simple_indices(tree):
    """The same without steps in tables and sums"""
    if isinstance(tree, list):
        return [with_simple_indices(part) for part in tree]
    if not isinstance(tree, tuple) or not tree:
        return tree
    tree = tuple(with_simple_indices(part) for part in tree)
    if head(tree) in ("Table", "Sum", "Product"):
        body, *indices = tree[2]
        for i in reversed(range(len(indices))):
            inside = [body, *indices[i + 1:]]
            inside, indices[i] = without_steps(inside, indices[i])
            body, indices[i + 1:] = inside[0], inside[1:]
        return "call", tree[1], [body, *indices]
    return tree


def head(tree):
    """The name of the function that is called, also for combinat[numbpart](n)"""
    if tree[0] != "call" or not isinstance(tree[1], tuple):
        return None
    if tree[1][0] == "name":
        return tree[1][1]
    if tree[1][0] == "item" and tree[1][1] in [("name", "combinat"), ("name", "numtheory"), ("name", "PolynomialTools")] and len(tree[1][2]) == 1:
        return tree[1][2][0][1]
    return None


def linear(tree):
    """{name: factor, None: number} for d-k+1, or None"""
    if tree[0] == "number":
        return {None: tree[1]}
    if tree[0] == "name":
        return {tree[1]: 1}
    if tree[0] == "negative":
        inside = linear(tree[1])
        return inside and {name: -factor for name, factor in inside.items()}
    if tree[0] in ("+", "-"):
        a, b = linear(tree[1]), linear(tree[2])
        if a is None or b is None:
            return None
        sign = 1 if tree[0] == "+" else -1
        return {name: a.get(name, 0) + sign * b.get(name, 0) for name in a.keys() | b.keys() if a.get(name, 0) + sign * b.get(name, 0)}
    return None


def plus(tree, number):
    """n for n+1 and -1"""
    if tree[0] in ("+", "-") and tree[2][0] == "number":
        number += tree[2][1] if tree[0] == "+" else -tree[2][1]
        tree = tree[1]
    return ("+" if number > 0 else "-", tree, ("number", abs(number))) if number else tree


def without_steps(body, index):
    """The same with {i, 0, 10} for {k, 20, 0, -2}, and 20 - 2*i for k in the body"""
    if index[0] != "list" or len(index[1]) != 4 or index[1][0][0] != "name":
        return body, index
    name, first, last, step = index[1]
    if linear(step) is None or set(linear(step)) != {None}:
        raise Unreadable("a step")
    size = linear(step)[None]
    other = ("name", name[1] + "s")
    place = ("*", ("number", abs(size)), other) if abs(size) != 1 else other
    low, high = (first, last) if size > 0 else (last, first)
    count = high if low == ("number", 0) else ("-", high, low)
    return (replaced(body, name, ("+" if size > 0 else "-", first, place)),
            ("list", [other, ("number", 0), count if abs(size) == 1 else ("call", ("name", "Floor"), [("/", count, ("number", abs(size)))])]))


def iterator(tree):
    """(name, first, last) for n=0..10 or {n, 0, 10}, and (name, list, None) for one over a list"""
    if tree[0] == "=" and tree[1][0] == "name":
        if tree[2][0] == "range":
            return tree[1][1], tree[2][1], tree[2][2]
        return tree[1][1], tree[2], None
    if tree[0] == "in" and tree[1][0] == "name":
        return tree[1][1], tree[2], None
    if tree[0] == "list" and tree[1] and tree[1][0][0] == "name" and len(tree[1]) in (2, 3):
        items = tree[1]
        if len(items) == 2:
            sides = items[1][1:] if items[1][0] in ("+", "-", "*") else items[1:]  # n - Range[3] is a list too
            if any(side[0] == "list" or head(side) in ROWS | {"FactorInteger", "IntegerPartitions", "Tuples", "Subsets"} for side in sides):
                return items[0][1], items[1], None
            return items[0][1], ("number", 1), items[1]
        return items[0][1], items[1], items[2]
    if tree[0] == "list" and len(tree[1]) == 1:
        return "_", ("number", 1), tree[1][0]
    raise Unreadable("an index")


class Translator:
    def __init__(self, statements, language, title=""):
        self.language, self.title = language, title
        self.functions, self.constants = {}, {}  # {(name, how many arguments): Function}, {name: tree}
        self.written, self.names = {}, {}        # {name in the language: definition}, {(name, arguments): name in the language}
        self.symbol = None                       # the x of the polynomials, as the program calls it
        self.count = 0
        self.outputs = []
        self.sequences = {}                      # {(name, how many arguments): does it give several items?}
        for statement in statements:
            try:
                self.include(with_simple_indices(statement))
            except Unreadable:  # others may not need it
                pass
        for function in self.functions.values():
            function.clauses.sort(key=how_special, reverse=True)
        self.find_symbols()

    # ---- what the program defines ----

    def include(self, tree):
        if tree[0] != "assign":
            if tree[0] in ("call", "item", "for"):
                self.outputs.append(tree)
            return
        left, right = tree[1:]
        while right[0] == "assign":  # f[n_] := f[n] = ...
            right = right[2]
        condition = None
        if left[0] == "when":
            left, condition = left[1:]
        if right[0] == "when":
            right, condition = right[1:]
        if left[0] == "call" and left[1][0] == "name":
            self.add_clause(left[1][1], left[2], condition, right)
        elif left[0] == "name" and (right[0] == "function" or head(right) == "Function"):
            names, body = self.parts_of_function(right)
            self.add_clause(left[1], [("name", name) for name in names], None, body, alone=True)
        elif left[0] == "name":
            self.constants[left[1]] = right
            if head(right) in ("Flatten", "Table", "seq", "Join"):
                self.outputs.append(right)

    def add_clause(self, name, arguments, condition, body, alone=False):
        key, body = (name, len(arguments)), replaced(body, ("name", "procname"), ("name", name))
        if alone or key not in self.functions:
            self.functions[key] = Function(name, [])
        clauses = self.functions[key].clauses
        for i, (other, its_condition, _) in enumerate(clauses):  # a later definition replaces an earlier one
            if its_condition == condition and shape_of(other) == shape_of(arguments):
                clauses[i] = arguments, condition, body
                return
        clauses.append((arguments, condition, body))

    def parts_of_function(self, tree):
        if tree[0] == "function":
            return tree[1], tree[2]
        names, body = tree[2]
        return [name[1] for name in names[1]] if names[0] == "list" else [names[1]], body

    def find_symbols(self):
        """Which arguments are only there to pass on the x of polynomials, such as in p[n_, x_] := x*p[n-1, x]"""
        while True:
            changed = False
            places = [(None, tree) for tree in [*self.outputs, *self.constants.values()]]
            places += [(clause, clause[2]) for function in self.functions.values() for clause in function.clauses]
            for clause, body in places:
                bound = {part[1] for argument in clause[0] for part in walk(argument) if part[0] in ("name", "pattern")} if clause else set()
                if clause:
                    owner = next(function for function in self.functions.values() if clause in function.clauses)
                    bound -= {clause[0][i][1] for i in owner.symbols if clause[0][i][0] in ("name", "pattern")}
                for name in names_bound_in(body):
                    bound.add(name)
                for tree in walk(body):
                    function = self.functions.get((tree[1][1], len(tree[2]))) if tree[0] == "call" and tree[1][0] == "name" else None
                    for i, argument in enumerate(tree[2] if function else []):
                        if argument[0] == "name" and argument[1] not in bound | VALUES and argument[1] not in self.constants and i not in function.symbols:
                            function.symbols.add(i)
                            changed = True
            if not changed:
                return

    # ---- names ----

    def fresh(self, name, taken=()):
        """A name for a variable, that isn't the x of polynomials and that no other one has here"""
        name = "v" + name[1:] if name[0] == "#" else re.sub(r"[^A-Za-z0-9_]", "", name) or "v"
        if name == "x" or name[0] in "0123456789_" or re.match(r"A\d", name):
            name = "v" + name
        while name in taken:
            name += "_"
        return name

    def name_for(self, key):
        if key not in self.names:
            name = key[0]
            name = "f" + name[1:] if re.match(r"A\d", name) else re.sub(r"[^A-Za-z0-9_]", "", name)
            name = name if name[:1].isalpha() else "f" + name
            while name in OUR_NAMES or name in self.names.values() or name in LIBRARY:
                name += "_"
            self.names[key] = name
        return self.names[key]

    # ---- functions ----

    def define(self, key, function, environment):
        """Writes the definition of a function, and returns its name"""
        name = self.name_for(key)
        if name in self.written:
            return name
        self.written[name] = ""  # it can call itself
        count = key[1]
        fitting = [clause for clause in function.clauses if all(clause[0][i][0] in ("name", "pattern") for i in function.symbols)]
        function.clauses = fitting or function.clauses  # p[n_, 0] follows from p[n_, x_]
        general = next((clause for clause in function.clauses if all(argument[0] in ("name", "pattern", "when") for argument in clause[0])),
                       function.clauses[-1])
        names, kept = [], []
        for i in range(count):
            argument = general[0][i]
            argument = argument[1] if argument[0] == "when" else argument
            names.append(self.fresh(argument[1] if argument[0] in ("name", "pattern") and argument[1] != "_" else f"a{i}", names))
            if i not in function.symbols:
                kept.append(names[-1])
        outer = {}
        for other in function.outer:
            outer[other] = self.fresh(other, [*names, *outer.values()])
        written = None
        write = self.items_of if self.functions.get(key) is function and self.gives_sequence(key) else self.text
        for arguments, condition, body in reversed(function.clauses):
            inside = {**{other: text for other, text in environment.items() if isinstance(text, Function)}, **outer}
            conditions = []
            for i, argument in enumerate(arguments):
                if argument[0] == "when":
                    argument, extra = argument[1:]
                    condition = extra if condition is None else ("and", condition, extra)
                if argument[0] in ("name", "pattern"):
                    if i in function.symbols:
                        inside[argument[1]] = None
                    elif argument[1] in inside and argument[1] not in outer and argument[1] != "_":
                        conditions.append(f"{inside[argument[1]]}={names[i]}")
                    else:
                        inside[argument[1]] = names[i]
                    if argument[0] == "pattern" and argument[2]:
                        conditions.append(self.text(("call", argument[2], [("name", argument[1])]), inside))
                elif i in function.symbols:
                    raise Unreadable("a polynomial with another value of x")
                else:
                    conditions.append(f"{names[i]}={self.text(argument, {}, ADDED)}")
            if condition is not None:
                conditions.append(self.text(condition, inside))
            value = write(body, inside)
            if conditions:
                both = conditions[0]
                for other in conditions[1:]:
                    both = f"and({both},{other})"
                value = f"if({both},{value},{'0' if written is None else written})"
            written = value
        self.written[name] = f"{name}({','.join([*kept, *outer.values()])})={written}"
        return name

    def call_function(self, key, function, arguments, environment):
        name = self.define(key, function, environment)
        texts, other_x = [], None
        for i, argument in enumerate(arguments):
            if i not in function.symbols:
                texts.append(self.text(argument, environment))
            elif not (argument[0] == "name" and self.is_symbol(argument[1], environment)):
                other_x = self.text(argument, environment)
        texts += [self.text(("name", other), environment) for other in function.outer]
        text = f"{name}({','.join(texts)})"
        return f"at({text},{other_x})" if other_x is not None else text

    def is_symbol(self, name, environment):
        """Is it the x of polynomials?"""
        if name in environment:
            return environment[name] is None
        if name in VALUES:
            return False
        if name in self.constants or any(name == other for other, _ in self.functions):
            return False
        if self.symbol is None:
            self.symbol = name
        return self.symbol == name

    # ---- expressions ----

    def text(self, tree, environment, least=COMPARED):
        """An expression in the language, in brackets if its outermost sign binds less than that"""
        text, strength = self.written_with(tree, environment)
        return f"({text})" if strength < least else text

    def written_with(self, tree, environment):
        kind = tree[0]
        if kind == "number":
            return str(tree[1]), ATOM
        if kind in ("+", "-", "*", "/", "^", "mod", "<", "<=", ">", ">=", "=", "<>"):
            return self.operation(tree, environment)
        if kind == "name":
            return self.named(tree[1], environment), ATOM
        if kind == "negative":
            return "-" + self.text(tree[1], environment, SIGNED), ADDED
        if kind in ("and", "or"):
            return f"{kind}({self.text(tree[1], environment)},{self.text(tree[2], environment)})", ATOM
        if kind == "not":
            return f"not({self.text(tree[1], environment)})", ATOM
        if kind == "!":
            return self.text(tree[1], environment, ATOM) + "!", ATOM
        if kind == "call":
            return self.call(tree, environment)
        if kind in ("list", "sequence"):
            return self.listed(tree[1], environment), ATOM
        if kind == "set":
            return f"set({self.listed(tree[1], environment)})", ATOM
        if kind == "item":
            return self.item(tree, environment), ATOM
        if kind == "if":
            return self.conditional(tree[1], tree[2], environment), ATOM
        if kind == "typed":
            return self.typed(tree, environment)
        if kind == "in":
            return f"has({self.text(tree[2], environment)},{self.text(tree[1], environment)})", ATOM
        if kind in ("union", "minus", "intersect"):
            a, b = self.text(tree[1], environment), self.text(tree[2], environment)
            other = self.fresh("d", environment.values())
            return f"set(join({a},{b}))" if kind == "union" else f"filter({other}:{a},{f'not(has({b},{other}))' if kind == 'minus' else f'has({b},{other})'})", ATOM
        if kind == "block":
            return self.block(tree[1], environment), ATOM
        if kind in ("return", "quoted"):
            return self.written_with(tree[1], environment)
        if kind == "assign":  # a function that remembers its value by hand
            return self.written_with(tree[2], environment)
        if kind in ("repeat", "range", "all"):
            return self.listed([tree], environment), ATOM
        if kind == "replace" and tree[2][0] == "rule":
            return self.substituted(tree[1], *tree[2][1:], environment), ATOM
        raise Unreadable(kind)

    def operation(self, tree, environment):
        kind, a, b = tree
        if kind == "mod":
            return f"{self.text(a, environment, TIMES)}%{self.text(b, environment, SIGNED)}", TIMES
        if kind == "+":
            return f"{self.text(a, environment, ADDED)}+{self.text(b, environment, TIMES)}", ADDED
        if kind == "-":
            return f"{self.text(a, environment, ADDED)}-{self.text(b, environment, TIMES)}", ADDED
        if kind == "*":
            return f"{self.text(a, environment, TIMES)}*{self.text(b, environment, SIGNED)}", TIMES
        if kind == "/":
            return f"{self.text(a, environment, TIMES)}/{self.text(b, environment, SIGNED)}", TIMES
        if kind == "^":
            if b in (("/", ("number", 1), ("number", 2)),):
                return self.call(("call", ("name", "sqrt"), [a]), environment)
            return f"{self.text(a, environment, ATOM)}^{self.text(b, environment, ATOM)}", SIGNED
        # i <= sqrt(n) is the same as i <= floor(sqrt(n)) for whole numbers, and so is i > sqrt(n)
        if kind in ("<=", ">") and head(b) in ("sqrt", "Sqrt"):
            return f"{self.text(a, environment, ADDED)}{kind}isqrt({self.text(b[2][0], environment)})", COMPARED
        return f"{self.text(a, environment, ADDED)}{kind}{self.text(b, environment, ADDED)}", COMPARED

    def named(self, name, environment):
        if name in environment:
            if isinstance(environment[name], Function):
                raise Unreadable("a function as a value")
            return environment[name] or "x"
        if name in ("true", "True", "false", "False"):
            return str(int(name in ("true", "True")))
        if name in ("infinity", "Infinity"):  # it is only compared
            return str(10 ** 18)
        if name in ("NULL", "Nothing", "Pi", "E", "I", "Automatic", "FAIL"):
            raise Unreadable("the value " + name)
        if name in self.constants:
            value = self.constants[name]
            if name in names_of(value):
                raise Unreadable("a name that is its own value")
            # nmax = 20 may only be enough for the published terms, unless the title says it too
            if value[0] == "number" and value[1] >= SMALLEST_LIMIT and not re.search(rf"\b{re.escape(name)} *= *{value[1]}\b", self.title):
                raise Unreadable("a limit")
            return self.text(value, {}, ATOM)
        if self.is_symbol(name, environment):
            return "x"
        raise Unreadable(f"the name {name}")

    def conditional(self, cases, last, environment):
        text = "0" if last is None else self.text(last, environment)
        for condition, value in reversed(cases):
            text = f"if({self.text(condition, environment)},{self.text(value, environment)},{text})"
        return text

    def typed(self, tree, environment):
        kind = tree[2][1] if tree[2][0] == "name" else None
        a = self.text(tree[1], environment, TIMES)
        if kind in ("even", "odd"):
            return f"{a}%2={int(kind == 'odd')}", COMPARED
        if kind in ("integer", "posint"):
            return f"{a}%1=0" if kind == "integer" else f"and({a}%1=0,{a}>0)", COMPARED if kind == "integer" else ATOM
        raise Unreadable("a type")

    def is_sequence(self, tree):
        """Does it stand for several items in a list, such as seq(i,i=1..n) or l[]?"""
        if self.language != "Maple":
            return tree[0] == "call" and tree[1] == ("name", "Sequence")
        if tree[0] in ("repeat", "all", "sequence") or tree == ("name", "NULL") or tree[0] == "item" and not tree[2]:
            return True
        if tree[0] == "call" and tree[1][0] == "function":
            return self.is_sequence(tree[1][2])
        if tree[0] == "call" and tree[1] == ("name", "if") or tree[0] == "if":
            return any(self.is_sequence(part) for part in (tree[2][1:] if tree[0] == "call" else [value for _, value in tree[1]] + [tree[2] or ("number", 0)]))
        if tree[0] == "block":
            return self.is_sequence(tree[1][-1])
        if tree[0] == "call" and tree[1][0] == "name" and (tree[1][1], len(tree[2])) in self.functions:
            return self.gives_sequence((tree[1][1], len(tree[2])))
        return head(tree) in ("seq", "op") and not (head(tree) == "op" and len(tree[2]) == 2)

    def gives_sequence(self, key):
        """Is that what a function of the whole program gives, at least sometimes?"""
        if key not in self.sequences:
            self.sequences[key] = False  # for when it calls itself
            self.sequences[key] = any(self.is_sequence(body) for _, _, body in self.functions[key].clauses)
        return self.sequences[key]

    def listed(self, items, environment):
        """The text of a list with these items"""
        pieces, single = [], []
        for item in items:
            if not self.is_sequence(item):
                single.append(self.text(item, environment))
                continue
            if single:
                pieces.append(f"[{','.join(single)}]")
                single = []
            pieces.append(self.items_of(item, environment))
        if single or not pieces:
            pieces.append(f"[{','.join(single)}]")
        pieces = [piece for piece in pieces if piece != "[]"] or ["[]"]
        return pieces[0] if len(pieces) == 1 else f"join({','.join(pieces)})"

    def items_of(self, tree, environment):
        """The text of a list with what a sequence stands for"""
        if not self.is_sequence(tree):
            return f"[{self.text(tree, environment)}]"
        if tree == ("name", "NULL"):
            return "[]"
        if tree[0] == "sequence":
            return self.listed(tree[1], environment)
        if tree[0] == "item":
            return self.text(tree[1], environment)
        if tree[0] in ("repeat", "all"):
            value, last = tree[1:] if tree[0] == "repeat" else (None, tree[1])
            index = self.fresh("i", environment.values())
            if last[0] == "range" or value is None:
                if last[0] != "range" or value is not None:
                    raise Unreadable("a $")
                return f"list({index}={self.text(last[1], environment)},{self.text(last[2], environment)},{index})"
            if last[0] == "number" and last[1] <= 4:
                return f"[{','.join([self.text(value, environment)] * last[1])}]"
            if last[0] == "=":  # the same as seq(value, i=1..n)
                return self.items_of(("call", ("name", "seq"), [value, last]), environment)
            if value[0] == "=":
                raise Unreadable("a $")
            return f"list({index}=1,{self.text(last, environment)},{self.text(value, environment)})"
        if tree[0] == "call" and tree[1][0] == "function":
            return self.applied(tree[1][1], tree[1][2], tree[2], environment, self.items_of)
        if tree[0] == "call" and tree[1] == ("name", "if"):
            condition, a, b = tree[2]
            return f"if({self.text(condition, environment)},{self.items_of(a, environment)},{self.items_of(b, environment)})"
        if tree[0] == "if":
            text = "[]" if tree[2] is None else self.items_of(tree[2], environment)
            for condition, value in reversed(tree[1]):
                text = f"if({self.text(condition, environment)},{self.items_of(value, environment)},{text})"
            return text
        if tree[0] == "block":
            return self.block(tree[1], environment, self.items_of)
        if head(tree) == "op":
            return self.text(tree[2][0], environment)
        if head(tree) == "seq":
            body, index = tree[2]
            several = self.is_sequence(body)
            text = self.over("list", index, environment, lambda inside: (self.items_of if several else self.text)(body, inside))
            return f"flat({text})" if several else text
        function = self.functions[tree[1][1], len(tree[2])]  # one that gives several
        arguments, condition, body = function.clauses[0]
        if len(function.clauses) > 1 or condition is not None or tree[1][1] in names_of(body):
            return self.text(tree, environment)
        return self.applied([argument[1] for argument in arguments], body, tree[2], environment, self.items_of)

    def applied(self, names, body, arguments, environment, write):
        """The body of a function with these arguments"""
        arguments = self.spread(arguments)
        if len(arguments) > len(names):
            raise Unreadable("another number of arguments")
        inside, before = dict(environment), []
        for name, argument in zip(names, arguments):
            if argument[0] == "name" and not isinstance(environment.get(argument[1], ""), Function) and argument[1] in environment:
                inside[name] = environment[argument[1]]
                continue
            if argument[0] == "function":
                inside[name] = self.local_function(name, argument, environment)
                continue
            text = self.text(argument, environment)
            if re.fullmatch(r"\d+", text):
                inside[name] = text
                continue
            inside[name] = self.fresh(name, [*map(str, environment.values()), *map(str, inside.values()), "n", "k"])
            before.append((inside[name], text))
        text = write(body, inside)
        for name, value in reversed(before):
            if re.search(rf"(?<!\w){name}(?!\w)", text):
                text = f"let({name}={value},{text})"
        return text

    def spread(self, arguments):
        """b(n$2, 0) has three arguments"""
        found = []
        for argument in arguments:
            if argument[0] == "repeat" and argument[2][0] == "number":
                found += [argument[1]] * argument[2][1]
            elif argument[0] == "sequence":
                found += self.spread(argument[1])
            else:
                found.append(argument)
        return found

    def over(self, name, index, environment, body, start=None):
        """sum(j=0,n,...) and the like"""
        letter, first, last = iterator(index)
        inside = dict(environment)
        inside[letter] = variable = self.fresh(letter, [*map(str, environment.values()), *(["n", "k"] if "n" in environment.values() else [])])
        if last is None:
            return f"{name}({variable}:{self.list_or_range(first, environment)},{body(inside)})"
        return f"{name}({variable}={self.text(first, environment)},{self.text(last, environment)},{body(inside)})"

    def list_or_range(self, tree, environment):
        """What an index goes through, also `if`(k=0, 1..n, divisors(k))"""
        if tree[0] == "range":
            variable = self.fresh("i", environment.values())
            return f"list({variable}={self.text(tree[1], environment)},{self.text(tree[2], environment)},{variable})"
        if head(tree) in ("if", "If", "ifelse") and len(tree[2]) == 3:
            condition, a, b = tree[2]
            return f"if({self.text(condition, environment)},{self.list_or_range(a, environment)},{self.list_or_range(b, environment)})"
        return self.text(tree, environment)

    def substituted(self, tree, name, value, environment):
        """p for another x"""
        if name[0] != "name" or not self.is_symbol(name[1], environment):
            raise Unreadable("a substitution")
        return f"at({self.text(tree, environment)},{self.text(value, environment)})"

    def from_table(self, tree, environment):
        """rows[[n+1,k+1]] for rows = Table[f[n,k], {n,0,10}, {k,0,n}] is f[n,k], without the limit 10. None for other items"""
        value = self.constants.get(tree[1][1]) if tree[1][0] == "name" and tree[1][1] not in environment else None
        if value is None or head(value) != "Table":
            return None
        body, *places = value[2]
        names, arguments = [], []
        for index, place in zip(tree[2], places):
            name, first, last = iterator(place)
            if last is None or linear(first) is None or set(linear(first)) - {None} or index[0] in ("range", "negative") or index == ("name", "All"):
                return None
            names.append(name)
            arguments.append(plus(index, linear(first).get(None, 0) - 1))
        if len(names) < len(places):
            body = "call", ("name", "Table"), [body, *places[len(names):]]
        text = self.applied(names, body, arguments, environment, self.text)
        return f"{text}{''.join(f'[{self.text(index, environment)}]' for index in tree[2][len(names):])}"

    def item(self, tree, environment):
        if (text := self.from_table(tree, environment)) is not None:
            return text
        text, indices = self.text(tree[1], environment, ATOM), tree[2]
        for index in indices:
            if index == ("name", "All"):
                raise Unreadable("a part of all items")
            if index[0] != "range":
                text = f"{text}[{self.text(index, environment)}]"
                continue
            last = index[2]
            high = self.text(last, environment)
            if last[0] == "negative":  # -1 is the last one
                high = f"len({text})+1{high}"
            text = f"slice({text},{self.text(index[1], environment)},{high})"
        if not indices:
            return text
        return text

    # ---- statements ----

    def local_function(self, name, tree, environment):
        names, body = self.parts_of_function(tree)
        used = [other for other, text in environment.items() if other in names_of(body) and other not in names and not isinstance(text, Function)
                and text is not None]
        return Function(name, [([("name", other) for other in names], None, body)], used)

    def block(self, statements, environment, write=None):
        write = write or self.text
        if not statements:
            raise Unreadable("an empty block")
        first, *rest = statements
        if not rest:
            return write(first[2] if first[0] == "assign" else first[1] if first[0] == "return" else first, environment)
        if first[0] == "assign" and (first[1][0] == "call" and first[1][1][0] == "name" or first[1][0] == "when"):
            return self.block_with_function(statements, environment, write)
        if first[0] in ("call", "item", *"+-*/^") and "%" in names_of(rest[0]):
            return self.with_value("%", self.text(first, environment), rest, environment, write)
        if first[0] == "assign" and first[1][0] == "name":
            name, value = first[1][1], first[2]
            while value[0] == "assign":
                value = value[2]
            if value[0] == "function":
                inside = dict(environment)
                self.count += 1
                inside[name] = self.local_function(name, value, environment)
                inside[name].key = f"{name}{self.count}"
                return self.block(rest, inside, write)
            return self.with_value(name, self.text(value, environment), rest, environment, write)
        if first[0] == "if":
            values = [value for _, value in first[1]] + ([first[2]] if first[2] else [])
            if all(value[0] == "return" for value in values) and not first[2]:
                text = self.block(rest, environment, write)
                for condition, value in reversed(first[1]):
                    text = f"if({self.text(condition, environment)},{write(value[1], environment)},{text})"
                return text
            targets = {value[1] for value in values if value[0] == "assign" and value[1][0] == "name"}
            if len(targets) == 1 and all(value[0] == "assign" for value in values):
                name = targets.pop()[1]
                last = first[2][2] if first[2] else ("name", name)
                text = self.conditional([(condition, value[2]) for condition, value in first[1]], last, environment)
                return self.with_value(name, text, rest, environment, write)
        raise Unreadable(f"a {first[0]} in a block")

    def block_with_function(self, statements, environment, write):
        """For a function that is defined inside another one, such as F[0] = 0; F[k_] := F[k] = F[k-1] + 1"""
        def parts(tree):
            left, right = tree[1:]
            condition = None
            if left[0] == "when":
                left, condition = left[1:]
            while right[0] == "assign":
                right = right[2]
            if right[0] == "when":
                right, condition = right[1:]
            return left, condition, right

        def defined(tree):
            if tree[0] != "assign":
                return None
            left = parts(tree)[0]
            return (left[1][1], len(left[2])) if left[0] == "call" and left[1][0] == "name" else None

        name, count = defined(statements[0]) or (None, 0)
        if name is None:
            raise Unreadable("a assign in a block")
        inner = Translator([], self.language)
        others = [other for other in statements if defined(other) != (name, count)]
        for statement in statements:
            if defined(statement) == (name, count):
                left, condition, right = parts(statement)
                inner.add_clause(name, left[2], condition, right)
        function = inner.functions[name, count]
        function.clauses.sort(key=how_special, reverse=True)
        used = set().union(*(names_of(clause[2]) | names_of(clause[1] or ()) - {part[1] for argument in clause[0] for part in walk(argument) if part[0] == "pattern"}
                             for clause in function.clauses))
        used -= {part[1] for clause in function.clauses for argument in clause[0] for part in walk(argument) if part[0] == "pattern"}
        function.outer = [other for other, text in environment.items() if other in used and not isinstance(text, Function) and text is not None]
        self.count += 1
        function.key = f"{name}{self.count}"
        return self.block(others, {**environment, name: function}, write)

    def with_value(self, name, text, rest, environment, write):
        inside = dict(environment)
        inside[name] = self.fresh(name, [*map(str, environment.values()), "n", "k"])
        return f"let({inside[name]}={text},{self.block(rest, inside, write)})"

    # ---- calls ----

    def call(self, tree, environment):
        f, arguments = tree[1:]
        if f[0] == "function" or head(f) == "Function":
            names, body = self.parts_of_function(f)
            return self.applied(names, body, arguments, environment, self.text), ATOM
        name = head(tree)
        if name is None:
            raise Unreadable("a call of something else")
        if self.language == "Maple":
            arguments = self.spread(arguments)
        if isinstance(environment.get(name), Function):
            function = environment[name]
            return self.call_function((getattr(function, "key", name), len(arguments)), function, arguments, environment), ATOM
        function = self.functions.get((name, len(arguments)))
        if function:
            return self.call_function((name, len(arguments)), function, arguments, {}) if not environment else self.call_global(
                name, function, arguments, environment), ATOM
        if name in self.constants and self.constants[name][0] in ("item", "name"):  # an alias
            return self.call(("call", self.constants[name], arguments), environment)
        special = getattr(self, f"call_{name}", None)
        if special and name not in ("function", "global"):
            return special(arguments, environment), ATOM
        if re.fullmatch(r"A\d{6}", name) and len(arguments) in (1, 2):
            return f"{name}({','.join(self.text(argument, environment) for argument in arguments)})", ATOM
        if name in FROM_LIBRARY and FROM_LIBRARY[name][1] in (None, len(arguments)):
            return self.from_library(name, arguments, environment), ATOM
        if name == "Fibonacci" and len(arguments) == 1:
            return f"A000045({self.text(arguments[0], environment)})", ATOM
        template = (MAPLE if self.language == "Maple" else MATHEMATICA).get(name)
        if not template:
            raise Unreadable(f"the function {name}")
        if "{2}" in template and len(arguments) == 2:  # coeff(p, x^k)
            arguments = [arguments[0], ("name", "x"), arguments[1][2] if arguments[1][0] == "^" else ("number", 1)]
            if template.startswith("coef") and self.text(tree[2][1] if tree[2][1][0] != "^" else tree[2][1][1], environment) != "x":
                raise Unreadable("a coefficient of something else")
            arguments[1] = ("number", 0)
        elif "{2}" in template and self.text(arguments[1], environment) != "x":
            raise Unreadable("a coefficient of something else")
        if template == SAME:
            return self.written_with(arguments[0], environment)
        return self.filled(template, arguments, environment)

    def call_global(self, name, function, arguments, environment):
        """Functions of the whole program don't know the names of this place"""
        self.define((name, len(arguments)), function, {})
        return self.call_function((name, len(arguments)), function, arguments, environment)

    def filled(self, template, arguments, environment):
        def value(match):
            what = match[1]
            if what == "*":
                return ",".join(self.text(argument, environment) for argument in arguments)
            if what.isdigit():
                return self.text(arguments[int(what)], environment)
            return self.text(arguments["abc".index(what)], environment, ATOM)
        text = re.sub(r"\{([*\w])\}", value, template)
        outside = re.sub(r"\(.*\)|\[.*\]", "", template)
        return text, (COMPARED if re.search(r"[=<>]", outside) else ADDED if re.search(r"[-+]", outside) else TIMES if re.search(r"[*/%]", outside) else
                      SIGNED if "^" in outside else ATOM)

    def from_library(self, name, arguments, environment):
        ours, _ = FROM_LIBRARY[name]
        if ours not in self.written:
            self.written[ours] = LIBRARY[ours]
        if name == "multinomial":
            return f"{ours}({self.text(arguments[0], environment)},{self.listed(arguments[1:], environment)})"
        return f"{ours}({','.join(self.text(argument, environment) for argument in arguments)})"

    # each of these is for a function with that name

    def call_if(self, a, environment):
        return self.conditional([(a[0], a[1])], a[2] if len(a) > 2 else None, environment)

    call_ifelse = call_If = call_if

    def call_Which(self, a, environment):
        return self.conditional(list(zip(a[::2], a[1::2])), None, environment)

    def call_Switch(self, a, environment):
        cases, last = list(zip(a[1::2], a[2::2])), None
        if cases and cases[-1][0][0] == "pattern":
            last = cases.pop()[1]
        return self.conditional([(("=", a[0], value), result) for value, result in cases], last, environment)

    def call_Boole(self, a, environment):
        return f"if({self.text(a[0], environment)},1,0)"

    def call_KroneckerDelta(self, a, environment):
        return f"if({self.text(a[0], environment, ADDED)}={self.text(a[1], environment, ADDED) if len(a) > 1 else 0},1,0)"

    def summed(self, name, a, environment):
        if len(a) == 1:  # the sum of a list
            variable = self.fresh("d", environment.values())
            return f"{name}({variable}:{self.text(a[0], environment)},{variable})"
        *others, last = a[1:]
        if others:  # Sum[f, {i, 0, n}, {j, 0, i}]: the last one is the innermost
            return self.over(name, others[0], environment, lambda inside: self.summed(name, [a[0], *others[1:], last], inside))
        return self.over(name, last, environment, lambda inside: self.text(a[0], inside))

    def call_add(self, a, environment):
        return self.summed("sum", a, environment)

    call_sum = call_Sum = call_add

    def call_mul(self, a, environment):
        return self.summed("product", a, environment)

    call_product = call_Product = call_mul

    def call_Table(self, a, environment):
        return self.summed("list", a, environment)

    def call_DivisorSum(self, a, environment):
        variable = self.fresh("d", environment.values())
        inside = {**environment, "@": variable}
        body = self.text(("call", a[1], [("name", "@")]), inside)
        if len(a) == 3:
            body = f"if({self.text(('call', a[2], [('name', '@')]), inside)},{body},0)"
        return f"sum({variable}:divisors({self.text(a[0], environment)}),{body})"

    def call_Range(self, a, environment):
        first, last = a if len(a) == 2 else (("number", 1), a[0])
        variable = self.fresh("i", environment.values())
        return f"list({variable}={self.text(first, environment)},{self.text(last, environment)},{variable})"

    def call_ConstantArray(self, a, environment):
        variable = self.fresh("i", environment.values())
        return f"list({variable}=1,{self.text(a[1], environment)},{self.text(a[0], environment)})"

    def call_Array(self, a, environment):
        if len(a) not in (2, 3) or a[1][0] == "list":
            raise Unreadable("an Array")
        variable, first = self.fresh("i", environment.values()), self.text(a[2], environment, ADDED) if len(a) == 3 else "1"
        last = self.text(a[1], environment, ADDED) + ("" if first == "1" else f"+{first}-1")
        return f"list({variable}={first},{last},{self.text(('call', a[0], [('name', '@')]), {**environment, '@': variable})})"

    def call_max(self, a, environment, name="max"):
        texts = [self.items_of(item, environment) if self.is_sequence(item) else self.text(item, environment) for item in a]
        return f"{name}({','.join(texts)})"

    call_Max = call_max

    def call_min(self, a, environment):
        return self.call_max(a, environment, "min")

    call_Min = call_min

    def call_Map(self, a, environment):
        variable = self.fresh("d", environment.values())
        each = "call", a[0], [("name", "@")]
        several, inside = self.is_sequence(each), {**environment, "@": variable}
        text = f"list({variable}:{self.text(a[1], environment)},{(self.items_of if several else self.text)(each, inside)})"
        return f"flat({text})" if several else text

    call_map = call_Map

    def call_Select(self, a, environment):
        variable = self.fresh("d", environment.values())
        body = self.text(("call", a[1], [("name", "@")]), {**environment, "@": variable})
        return f"filter({variable}:{self.text(a[0], environment)},{body})"

    def call_select(self, a, environment):
        return self.call_Select([a[1], a[0]], environment)

    def call_IntegerPartitions(self, a, environment):
        """Mathematica lists those with the largest parts first. The second argument says how many parts"""
        self.written.setdefault("partitions_", LIBRARY["partitions_"])
        n = self.text(a[0], environment)
        text = f"partitions_({n},{n})"
        if len(a) == 1 or a[1] == ("name", "All") and len(a) == 2:
            return text
        if len(a) > 2:
            raise Unreadable("partitions into some parts")
        if a[1][0] != "list":
            return f"filter(p_:{text},len(p_)<={self.text(a[1], environment)})"
        if len(a[1][1]) != 1:
            raise Unreadable("partitions with some lengths")
        return f"filter(p_:{text},len(p_)={self.text(a[1][1][0], environment)})"

    def call_Subsets(self, a, environment):
        if len(a) != 2 or a[1][0] != "list" or len(a[1][1]) != 1:
            raise Unreadable("subsets of all sizes")
        self.written.setdefault("subsets_", LIBRARY["subsets_"])
        return f"subsets_({self.text(a[0], environment)},{self.text(a[1][1][0], environment)})"

    def call_DigitCount(self, a, environment):
        if len(a) != 3:
            raise Unreadable("a count of all digits")
        return f"count(digits({self.text(a[0], environment)},{self.text(a[1], environment)}),{self.text(a[2], environment)})"

    def call_Complement(self, a, environment):
        return self.text(("minus", ("call", ("name", "Union"), [a[0]]), a[1]), environment)

    def call_Intersection(self, a, environment):
        return self.text(("intersect", ("call", ("name", "Union"), [a[0]]), a[1]), environment)

    def call_Apply(self, a, environment):
        name, inside = a[0][1] if a[0][0] == "name" else None, self.text(a[1], environment)
        variable = self.fresh("d", environment.values())
        if name in ("Plus", "Times"):
            return f"{'sum' if name == 'Plus' else 'product'}({variable}:{inside},{variable})"
        if name in ("Max", "Min", "GCD", "LCM", "Join"):
            if name == "Join":
                return f"flat({inside})"
            if name in ("Max", "Min") or a[1][0] != "list":
                return f"{name.lower()}({inside})"
        raise Unreadable("Apply")

    def call_sort(self, a, environment):
        if len(a) == 1:
            return f"sort({self.items_of(a[0], environment) if self.is_sequence(a[0]) else self.text(a[0], environment)})"
        if a[1] in (("name", "`>`"), ("function", ["x", "y"], (">", ("name", "x"), ("name", "y")))):
            return f"reverse(sort({self.text(a[0], environment)}))"
        raise Unreadable("an order")

    def call_op(self, a, environment):
        if len(a) == 2:
            return self.item(("item", a[1], [a[0]]), environment)
        raise Unreadable("op")

    def call_subsop(self, a, environment):
        text = self.text(a[-1], environment)
        for change in a[:-1]:
            if change[0] != "=":
                raise Unreadable("subsop")
            place = self.text(change[1], environment)
            text = f"remove({text},{place})" if change[2] == ("name", "NULL") else f"replace({text},{place},{self.text(change[2], environment)})"
        return text

    def call_ReplacePart(self, a, environment):
        text = self.text(a[0], environment)
        for rule in a[1][1] if a[1][0] == "list" else [a[1]]:
            if rule[0] != "rule" or rule[1][0] == "list":
                raise Unreadable("ReplacePart")
            text = f"replace({text},{self.text(rule[1], environment)},{self.text(rule[2], environment)})"
        return text

    def call_subs(self, a, environment):
        if len(a) != 2 or a[0][0] != "=":
            raise Unreadable("subs")
        return self.substituted(a[1], a[0][1], a[0][2], environment)

    def call_eval(self, a, environment):
        if len(a) == 1:
            return self.text(a[0], environment)
        return self.call_subs([a[1], a[0]], environment)

    def call_diff(self, a, environment):
        if len(a) != 2 or self.text(a[1], environment) != "x":
            raise Unreadable("a derivative")
        return f"diff({self.text(a[0], environment)})"

    call_D = call_diff

    def call_coeftayl(self, a, environment):
        if len(a) != 3 or a[1][0] != "=" or a[1][2] != ("number", 0) or self.text(a[1][1], environment) != "x":
            raise Unreadable("coeftayl")
        return f"coef({self.text(a[0], environment)},{self.text(a[2], environment)})"

    def call_zip(self, a, environment):
        f = a[0]
        if f == ("name", "`+`") or f[0] == "function" and f[2] == ("+", ("name", f[1][0]), ("name", f[1][1])):
            return f"pad({self.text(a[1], environment)},{self.text(a[2], environment)})"
        raise Unreadable("zip")

    def call_convert(self, a, environment):
        if a[1] in (("name", "`+`"), ("name", "`*`")):
            return self.summed("sum" if a[1][1] == "`+`" else "product", a[:1], environment)
        if a[1] == ("name", "base"):
            return f"digits({self.text(a[0], environment)},{self.text(a[2], environment)})"
        if a[1] in (("name", "list"), ("name", "set")):
            return self.text(a[0], environment) if a[1][1] == "list" else f"set({self.text(a[0], environment)})"
        raise Unreadable("convert")

    def call_sigma(self, a, environment):
        k = self.text(a[1], environment) if len(a) == 2 else "1"
        return f"A000203({self.text(a[0], environment)})" if k == "1" else f"sum(d_:divisors({self.text(a[0], environment)}),d_^({k}))"

    def call_DivisorSigma(self, a, environment):
        return self.call_sigma(a[::-1], environment)

    def call_Drop(self, a, environment):
        text, count = self.text(a[0], environment), self.text(a[1], environment, ADDED)
        return f"slice({text},1,len({text}){count})" if a[1][0] == "negative" else f"slice({text},{count}+1,len({text}))"

    def call_Take(self, a, environment):
        text, count = self.text(a[0], environment), self.text(a[1], environment, ADDED)
        return f"slice({text},len({text})+1{count},len({text}))" if a[1][0] == "negative" else f"slice({text},1,{count})"

    def call_IntegerDigits(self, a, environment):
        return f"reverse(digits({self.text(a[0], environment)},{self.text(a[1], environment) if len(a) > 1 else 10}))"

    def call_With(self, a, environment):
        """With[{a = 1}, b], and the same for Module, where a can also get its value later"""
        definitions = [item for item in a[0][1] if item[0] == "assign"]
        body = a[1][1] if a[1][0] == "block" else [a[1]]
        return self.block([*definitions, *body], environment)

    call_Module = call_Block = call_With

    def call_sqrt(self, a, environment):
        raise Unreadable("a root")

    call_Sqrt = call_log = call_Log = call_sqrt

    def call_floor(self, a, environment):
        """Also the floor of roots and logarithms: floor((sqrt(8*n+1)-1)/2) is floor((isqrt(8*n+1)-1)/2)"""
        tree = a[0]
        if head(tree) in ("log", "Log", "ilog") and len(tree[2]) == 2:
            return f"ilog({self.text(tree[2][1], environment)},{self.text(tree[2][0], environment)})"
        if tree[0] == "call" and tree[1][0] == "item" and tree[1][1] in (("name", "log"), ("name", "ilog")):
            return f"ilog({self.text(tree[2][0], environment)},{self.text(tree[1][2][0], environment)})"
        if head(tree) == "log2" or head(tree) == "Log2":
            return f"ilog({self.text(tree[2][0], environment)},2)"
        roots = [part for part in walk(tree) if head(part) in ("sqrt", "Sqrt")]
        if len(roots) == 1:
            shape = replaced(tree, roots[0], ("name", "@"))
            inner = shape[1] if shape[0] == "/" and shape[2][0] == "number" else shape
            steps = linear(inner)
            if steps and steps.get("@") == 1 and set(steps) <= {"@", None, *names_of(inner)}:
                return f"floor({self.text(shape, {**environment, '@': f'isqrt({self.text(roots[0][2][0], environment)})'})})"
        return f"floor({self.text(tree, environment)})"

    call_Floor = call_floor

    # ---- the last line ----

    def rows(self, tree, environment):
        """(first k, last k, T(n,k)) for what is in row n. k is the column in the language"""
        tree = without_wrappers(tree)
        name = head(tree)
        if name in ("seq", "Table") and len(tree[2]) == 2 and not self.is_sequence(tree[2][0]) and not self.is_row(tree[2][0]):
            letter, first, last = iterator(tree[2][1])
            if last is not None:
                return (self.text(first, environment), self.whole_end(last, environment),
                        self.text(tree[2][0], {**environment, letter: "k"}))
        if name == "CoefficientList" and (tree[2][1:] == [] or self.text(tree[2][1], environment) == "x"):
            text = self.text(tree[2][0], environment)
            return "0", f"degree({text})", f"coef({text},k)"
        if name == "Reverse":
            low, high, entry = self.rows(tree[2][0], environment)
            return low, high, re.sub(r"(?<![A-Za-z_])k(?![\w(])", f"({low}+{high}-k)" if low != "0" else f"({high}-k)", entry)
        if name == "Rest" or name == "Drop" and tree[2][1:] in ([("number", 1)], [("list", [("number", 1)])]):
            low, high, entry = self.rows(tree[2][0], environment)
            if re.fullmatch(r"\d+", low):
                return str(int(low) + 1), high, entry
        inside = None
        if tree[0] == "call" and tree[1][0] == "function" or head(tree[1] if tree[0] == "call" else tree) == "Function":
            inside = (*self.parts_of_function(tree[1]), tree[2])
        elif tree[0] == "call" and tree[1][0] == "name" and (function := self.functions.get((tree[1][1], len(tree[2])))) and len(function.clauses) == 1:
            arguments, condition, body = function.clauses[0]
            if condition is None and all(argument[0] in ("name", "pattern") for argument in arguments) and not function.symbols and (
                    tree[1][1] not in names_of(body)) and self.is_row(body):
                inside = [argument[1] for argument in arguments], body, tree[2]
        if inside:
            names, body, arguments = inside
            found = []
            for i in range(3):
                kept = []
                text = self.applied(names, body, arguments, environment, lambda part, where: kept.append(self.rows(part, where)) or kept[0][i])
                found.append(text)
            return tuple(found)
        # anything else is a list. A function keeps it, so that it isn't calculated again for each item
        text = self.items_of(tree, environment) if self.is_sequence(tree) else self.text(tree, environment)
        self.written["row_"] = f"row_(n)={text}"
        return "1", "len(row_(n))", "row_(n)[k]"

    def whole_end(self, tree, environment):
        text = self.text(tree, environment)
        return f"floor({text})" if any(part[0] == "/" for part in walk(tree)) and not text.startswith(("floor(", "ceiling(")) else text

    def is_row(self, tree, seen=()):
        """Is it a list, so that the entry of a table has a row of it?"""
        if tree[0] in ("list", "sequence", "set") or self.is_sequence(tree):
            return True
        if tree[0] == "block":
            return self.is_row(tree[1][-1], seen)
        if tree[0] in ("assign", "return"):
            return self.is_row(tree[-1], seen)
        if tree[0] == "if":
            return any(self.is_row(value, seen) for _, value in tree[1])
        if tree[0] in ("+", "-", "*", "/"):  # of each item
            return self.is_row(tree[1], seen) or self.is_row(tree[2], seen)
        if tree[0] != "call":
            return False
        if tree[1][0] == "function" or head(tree[1]) == "Function":
            return self.is_row(self.parts_of_function(tree[1])[1], seen)
        name = head(tree)
        if name in ("If", "if", "ifelse", "With", "Module", "Block"):
            return any(self.is_row(part, seen) for part in tree[2][1:])
        key = name, len(tree[2])
        if key in self.functions and key not in seen:
            return any(self.is_row(body, (*seen, key)) for _, _, body in self.functions[key].clauses)
        return name in ROWS and key not in self.functions

    def antidiagonals(self, entry, outer, first_row, inner, first, last):
        """"down 0 0" and the tree of A(n,k) for seq(seq(A(n, d-n), n=0..d), d=0..12), or None"""
        if entry[0] != "call" or entry[1][0] != "name" or len(entry[2]) != 2 or outer == inner:
            return None
        sides, ends = [linear(argument) for argument in entry[2]], [linear(first), linear(last)]
        if None in sides or None in ends or set(ends[0]) - {None} or ends[1].get(outer) != 1 or set(ends[1]) - {None, outer}:
            return None
        low = ends[0].get(None, 0)
        if ends[1].get(None, 0) + first_row != low:  # the first one has one entry
            return None
        for i, way in ((0, "down"), (1, "up")):
            along, back = sides[i], sides[1 - i]
            if set(along) - {None} == {inner} and along[inner] == 1 and back.get(inner) == -1 and back.get(outer) == 1 and not (
                    set(back) - {None, inner, outer}):
                starts = [along.get(None, 0) + low, back.get(None, 0) + first_row - low]
                n, k = starts if i == 0 else starts[::-1]
                return f"{way} {n} {k}", ("call", entry[1], [("name", "@n"), ("name", "@k")])
        return None

    def as_table(self, tree):
        """Table[f[g[n]], {n,0,9}] for f /@ Table[g[n], {n,0,9}], and for f[t] with t = Table[g[n], {n,0,9}] if f works on the items of
        lists. Anything else stays as it is"""
        name = head(tree)
        if tree[0] == "name" and head(self.constants.get(tree[1], tree)) in {"Table", *EACH_ITEM}:
            return self.as_table(self.constants[tree[1]])
        if name in ("Map", "map") and len(tree[2]) == 2:
            inside, each = self.as_table(without_wrappers(tree[2][1])), lambda item: ("call", tree[2][0], [item])
        elif name in EACH_ITEM and tree[2]:
            inside, each = self.as_table(without_wrappers(tree[2][0])), lambda item: ("call", tree[1], [item, *tree[2][1:]])
        else:
            return tree
        if head(inside) not in ("Table", "seq") or len(inside[2]) < 2:
            return tree
        body, index, *inner = inside[2]
        return "call", inside[1], [each(("call", ("name", "Table"), [body, *inner]) if inner else body), index]

    def suggestion(self, output):
        """layout|program for the last line of a program"""
        self.written, self.names, self.symbol, self.count = {}, {}, None, 0
        tree = self.as_table(without_wrappers(output))
        if tree[0] == "for":
            _, letter, first, _, step, condition, body = tree
            if step != ("number", 1) or condition or body[0] == "block":
                raise Unreadable("a loop")
            entry = body
        elif head(tree) in ("seq", "Table") and len(tree[2]) >= 2:
            (letter, first, last), inner = iterator(tree[2][1]), tree[2][2:]
            entry = ("call", ("name", "Table"), [tree[2][0], *inner]) if inner else tree[2][0]
            if last is None:
                raise Unreadable("a table of a list")
        elif head(tree) == "Array" and len(tree[2]) in (2, 3) and tree[2][1][0] != "list":
            letter, first, entry = "@n", tree[2][2] if len(tree[2]) == 3 else ("number", 1), ("call", tree[2][0], [("name", "@n")])
        elif head(tree) in ("Map", "map") and len(tree[2]) == 2 and head(tree[2][1]) == "Range" and len(tree[2][1][2]) in (1, 2):
            letter, first = "@n", tree[2][1][2][0] if len(tree[2][1][2]) == 2 else ("number", 1)
            entry = "call", tree[2][0], [("name", "@n")]
        else:
            raise Unreadable("the last line")
        start = linear(first)
        if start is None or set(start) - {None}:
            raise Unreadable("the first row")
        start = start.get(None, 0)
        entry = without_wrappers(entry)
        if head(entry) in ("seq", "Table") and len(entry[2]) == 2:
            inner, low, high = iterator(entry[2][1])
            if high is not None and (found := self.antidiagonals(entry[2][0], letter, start, inner, low, high)):
                layout, tree = found
                return layout, self.program(self.text(tree, {"@n": "n", "@k": "k"}))
        if not self.is_row(entry):
            return f"rows {start} 0 0", self.program(self.text(entry, {letter: "n"}))
        low, high, text = self.rows(entry, {letter: "n"})
        from_start, to_end = (self.program(end) if re.search(r"\b(?!floor|ceiling|min|max|if|and|or)\w+\(", end) else end for end in (low, high))
        return f"rows {start} {from_start} {to_end}", self.program(text)

    def program(self, text):
        """With the definitions that it needs"""
        needed, waiting = set(), [text]
        while waiting:
            for name in re.findall(r"[A-Za-z]\w*(?=\()", waiting.pop()):
                if name in self.written and name not in needed:
                    needed.add(name)
                    waiting.append(self.written[name].partition("=")[2])
        program = "".join(self.written[name] + ";" for name in self.written if name in needed) + text
        if WITH_LIMIT.search(program):
            raise Unreadable("a limit")
        if len(program) > LONGEST:
            raise Unreadable("too long")
        return program if ";" in program else "f_(n)=n;" + program  # so that it is a program, even without functions

    def main_functions(self):
        """Programs for T(n,k) if nothing says how it is printed"""
        for (name, count), function in self.functions.items():
            if count == 2 and re.fullmatch(r"T|A|t|a|A\d{6}|Tnk|[A-Z]\w*", name):
                self.written, self.names, self.symbol, self.count = {}, {}, None, 0
                try:
                    yield self.program(self.text(("call", ("name", name), [("name", "@n"), ("name", "@k")]), {"@n": "n", "@k": "k"}))
                except ERRORS:
                    continue


def shape_of(arguments):
    """The same for f[n_, k_] and f[a_, b_], but not for f[n_, n_]"""
    names = []
    for argument in arguments:
        if argument[0] == "pattern" and argument[1] not in names:
            names.append(argument[1])
    return [("pattern", names.index(argument[1]), argument[2]) if argument[0] == "pattern" else argument for argument in arguments]


def how_special(clause):
    """Mathematica tries the definitions for fewer arguments first"""
    arguments, condition, _ = clause
    names = [argument[1] for argument in arguments if argument[0] in ("pattern", "name")]
    fixed = sum(argument[0] not in ("pattern", "name", "when") for argument in arguments) + len(names) - len(set(names)) - max(names.count("_") - 1, 0)
    tested = condition is not None or any(part[0] == "when" or part[0] == "pattern" and part[2] for argument in arguments for part in walk(argument))
    return fixed + tested / 2


def names_bound_in(tree):
    """The names that sums, lists and functions in a tree use for themselves"""
    for part in walk(tree):
        if part[0] == "function":
            yield from part[1]
        elif part[0] == "call" and head(part) == "Function" and len(part[2]) == 2:
            yield from names_of(part[2][0])
        elif part[0] == "call" and head(part) in ("With", "Module", "Block") and part[2] and part[2][0][0] == "list":
            for item in part[2][0][1]:
                yield from names_of(item[1] if item[0] == "assign" else item)
        elif part[0] == "call" and head(part) in ("seq", "add", "mul", "sum", "product", "Sum", "Product", "Table"):
            for index in part[2][1:]:
                try:
                    yield iterator(index)[0]
                except Unreadable:
                    continue
        elif part[0] == "assign" and part[1][0] == "name":
            yield part[1][1]
        elif part[0] == "for" and part[1]:
            yield part[1]


def without_wrappers(tree):
    """What is printed, without Flatten and the like"""
    while True:
        name = head(tree)
        if name in WRAPPERS and len(tree[2]) in (1, 2) and not (name == "op" and len(tree[2]) == 2):
            tree = tree[2][0]
        elif name == "Apply" and tree[2][0] == ("name", "Join"):
            tree = tree[2][1]
        elif tree[0] == "list" and len(tree[1]) == 1 or tree[0] == "item" and not tree[2]:
            tree = tree[1][0] if tree[0] == "list" else tree[1]
        else:
            return tree


CLEAR = re.compile(r"\bClear(?:All)?\[[^]]*\]\s*;?")  # often without a ; after it
SIGNED_LINE = re.compile(r"_[A-Z][^_\n]*_|^\s*#.*\b(?:[Aa]lternative|[Pp]rogram)|\(\*[^*]*(?:[Aa]lternative|[Pp]rogram)[^*]*\*\)")


def programs_of(text):
    """(language, program) for each one in an entry, and all of a language together. A line with a name ends one"""
    for letter, language in (("%p", "Maple"), ("%t", "Mathematica")):
        pieces, lines = [[]], [line[11:] for line in text.splitlines() if line[:2] == letter]
        for line in lines:
            pieces[-1].append(line)
            if SIGNED_LINE.search(line):
                pieces.append([])
        found = ["\n".join(piece) for piece in pieces if piece]
        for program in dict.fromkeys([*found, *(["\n".join(lines)] if len(found) > 1 else [])]):
            if len(program) <= LARGEST:
                yield language, program


def translators(text):
    title = next((line for line in text.splitlines() if line.startswith("%N")), "")
    for language, program in programs_of(text):
        try:
            reader = Maple(program) if language == "Maple" else Mathematica(CLEAR.sub("\n", COMMENT.sub(" ", program)))
            statements = reader.program()
        except ERRORS:
            continue
        yield Translator(statements, language, title)


def fraction_part(made, part):
    """layout|b(n)=1/n;numerator(b(n)) for layout|b(n)=1/n;b(n)"""
    start, _, last = made.rpartition(";")
    return f"{start};{last if last.startswith(part + '(') else f'{part}({last})'}"


def suggestions(text):
    """(layouts, programs) for an entry in the OEIS format, as fit_triangle wants them"""
    if oeis_triangles.NOT_PROVED.search(text):
        return [], []
    found, others = [], []
    for translator in translators(text):
        for output in translator.outputs:
            try:
                found.append("|".join(translator.suggestion(output)))
            except ERRORS:
                continue
        others += translator.main_functions()
    if re.search(r"^%K .*\bfrac\b", text, re.MULTILINE):  # the program is often only for the fraction
        title = next((line for line in text.splitlines() if line.startswith("%N")), "").lower()
        part = "denominator" if "denominator" in title else "numerator"
        found, others = ([fraction_part(program, part) for program in some] + some for some in (found, others))
    nested = [re.sub(r"row_\(n\)=([^;]*);", r"row_(n)=flat(\1);", program) for program in found if "row_(n)=" in program]
    found = list(dict.fromkeys(found))[:MOST_SUGGESTIONS] + list(dict.fromkeys(nested))[:3]  # a list of lists is also printed as a row
    return oeis_triangles.layouts(text), found + list(dict.fromkeys(others))[:4]
