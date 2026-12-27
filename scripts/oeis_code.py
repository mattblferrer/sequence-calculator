"""Reads expressions for constants from the Mathematica and PARI lines of OEIS entries, such as

  RealDigits[Zeta'[2], 10, 100]       and       zeta'(2)

The programs are data: this only translates the text of an expression into the notation that formula_trees.py reads, and
never runs anything. The program fit_constants then checks if it gives the digits.
"""

import re

from formula_trees import Unreadable, read_whole

LARGEST = 3000  # characters of a program. Longer ones aren't about one expression
COMMENT = re.compile(r"\(\*.*?\*\)", re.DOTALL)
SIGNATURE = re.compile(r" *(?:\\\\.*|- ?_[A-Z][^_]*_.*)$", re.MULTILINE)
LANGUAGE = re.compile(r"^\((\w[\w ./+]*)\)")
ASSIGNED = re.compile(r"^\s*([A-Za-z]\w*)(\[[^\[\]]*\])?\s*:?=(?!=)\s*(.+)$", re.DOTALL)  # lambda[2] = ... too
# What only says how many digits, or how to print them
AROUND = {"N", "Re", "Abs", "Chop", "First", "Flatten", "SetPrecision", "SetAccuracy", "abs", "real", "precision", "Print", "print",
          "RealDigits", "bitprecision", "FullSimplify", "Simplify", "ReleaseHold", "digits", "bestappr", "Rationalize", "Evaluate"}
SUMS = {"Sum": "Sum", "NSum": "Sum", "Product": "Product", "NProduct": "Product"}
PARI_SUMS = {"suminf": "Sum", "sumpos": "Sum", "sumalt": "Sum", "sumnum": "Sum", "sumnummonien": "Sum", "sumnumlagrange": "Sum",
             "prodinf": "Product", "prodnumrat": "Product", "sumnumrat": "Sum"}
OVER_PRIMES = {"sumeulerrat": "Sum", "prodeulerrat": "Product"}


def parts(text, separator=","):
    """What is between the separators that aren't in brackets"""
    found, depth, start = [], 0, 0
    for i, letter in enumerate(text):
        depth += (letter in "([{") - (letter in ")]}")
        if letter in separator and depth == 0:
            found.append(text[start:i])
            start = i + 1
    return [part.strip() for part in [*found, text[start:]]]


def end_of(text, start):
    """The place after the bracket that closes the one at the start"""
    depth = 0
    for i in range(start, len(text)):
        depth += (text[i] in "([{") - (text[i] in ")]}")
        if depth == 0:
            return i + 1
    raise Unreadable("a bracket without an end")


def with_calls(text, change):
    """The same text, where change(name, arguments) can replace each call of a function, from the inside out"""
    result, at = "", 0
    for match in re.finditer(r"\b([A-Za-z]\w*)'*\s*([(\[])", text):
        if match.start() < at:
            continue
        end = end_of(text, match.end() - 1)
        inside = [with_calls(part, change) for part in parts(text[match.end():end - 1])]
        name = text[match.start():match.end() - 1].strip()
        replaced = change(name, inside)
        result += text[at:match.start()] + (f"{name}({','.join(inside)})" if replaced is None else replaced)
        at = end
    return result + text[at:]


def equation(sides, unknown, start):
    """root(f - g, x, start), which oeis_constants.py writes as solve(f-g,start), for f == g"""
    if not re.fullmatch(r"[A-Za-z]\w*", unknown):
        raise Unreadable("an equation")
    left, _, right = sides.partition("==")
    return f"root(({left})-({right or 0}),{unknown},{start})"


def mathematica(name, arguments):
    if name in AROUND and arguments:
        return f"({arguments[0]})"
    if name == "FindRoot" and len(arguments) >= 2:  # x /. FindRoot[Zeta'[x] == 0, {x, -5}]
        bounds = parts(arguments[1].strip("{}"))
        if arguments[1][:1] != "{" or len(bounds) != 2:
            raise Unreadable("an equation with other bounds")
        return equation(arguments[0], *bounds)
    if name in SUMS and len(arguments) >= 2:
        bounds = parts(arguments[1].strip("{}"))
        if arguments[1][:1] != "{" or len(bounds) != 3 or "Infinity" not in bounds[2] and bounds[2] != "\\[Infinity]":
            raise Unreadable("a sum with other bounds")
        if len(arguments) > 2 and arguments[2].startswith("{"):
            raise Unreadable("a sum in a sum")
        return f"({SUMS[name]}_{{{bounds[0]}>={bounds[1]}}} ({arguments[0]}))"
    if name == "With" and len(arguments) == 2 and arguments[0][:1] == "{":  # With[{e = EulerGamma}, 1 + e]
        body = arguments[1]
        for definition in parts(arguments[0][1:-1]):
            letter, _, value = definition.partition("=")
            if not re.fullmatch(r"[A-Za-z]\w*", letter.strip()) or not value.strip():
                raise Unreadable("a With")
            value = value.strip() if re.fullmatch(r"\w+", value.strip()) else f"({value.strip()})"
            body = re.sub(rf"(?<![\w']){letter.strip()}(?![\w'])", value, body)
        return f"({body})"
    if name == "Log" and len(arguments) == 2:
        return f"(log({arguments[1]})/log({arguments[0]}))"
    if name == "Surd" or name == "CubeRoot":
        return f"(({arguments[0]})^(1/({arguments[1] if name == 'Surd' else 3})))"
    if name == "Log2" or name == "Log10":
        return f"(log({arguments[0]})/log({name[3:]}))"
    return None


def pari(name, arguments):
    if name in AROUND and arguments:
        return f"({arguments[0]})"
    if name == "solve" and len(arguments) == 3 and "=" in arguments[0]:  # solve(x = a, b, f), between a and b
        unknown, low = (part.strip() for part in arguments[0].split("=", 1))
        return equation(arguments[2], unknown, f"(({low})+({arguments[1]}))/2")
    if name in PARI_SUMS and len(arguments) >= 2 and "=" in arguments[0]:
        index, first = arguments[0].split("=", 1)
        return f"({PARI_SUMS[name]}_{{{index}>={first.strip('[').split(',')[0]}}} ({arguments[1]}))"
    if name in OVER_PRIMES:
        letter = next(iter(re.findall(r"(?<![A-Za-z])[a-z](?![A-Za-z(])", arguments[0])), None)
        if len(arguments) > 1 and arguments[1] not in ("1", ""):
            raise Unreadable("a sum over primes with a power")
        first = f" >= {arguments[2]}" if len(arguments) > 2 else ""
        inside = re.sub(rf"(?<![A-Za-z]){letter}(?![A-Za-z(])", "p", arguments[0])
        return f"({OVER_PRIMES[name]}_{{p prime{first}}} ({inside}))"
    if name == "sqrtn":
        return f"(({arguments[0]})^(1/({arguments[1]})))"
    if name == "sqr":
        return f"(({arguments[0]})^2)"
    return None


def programs(text):
    """[(translate, program)] for the lines of an entry"""
    blocks, language = [], None
    for line in text.splitlines():
        body = line[11:]
        if line[:2] == "%t":
            if blocks and blocks[-1][0] is mathematica:
                blocks[-1][1].append(body)
            else:
                blocks.append((mathematica, [body]))
        elif line[:2] == "%o":
            if match := LANGUAGE.match(body):
                language, body = match[1], body[match.end():]
                if language == "PARI":
                    blocks.append((pari, []))
            if language == "PARI":
                blocks[-1][1].append(body)
    return [(translate, "\n".join(lines)) for translate, lines in blocks]


def cleaned(text):
    text = re.sub(r"\\\[(\w+)\]", r"\1", text).replace("\\\n", "")
    # Derivative[1, 0][Zeta][s, a] is the first derivative in s, and so is Derivative[1][Zeta][s]
    text = re.sub(r"\(?Derivative\s*\[\s*(\d)\s*(?:,\s*0\s*)?\]\s*\[\s*(\w+)\s*\]\)?", lambda m: m[2] + "'" * int(m[1]), text)
    text = re.sub(r"(?<=\d)`+[\d.]*", "", text)      # 2`100, a number and its precision
    text = re.sub(r"(?<![\w.])(\d+)\.(?![\d.])", r"\1", text)  # 1.
    return re.sub(r"(?<![\w.])(\d*)\.(\d+)(?![\w.])", lambda m: f"({int(m[1] + m[2])}/{10 ** len(m[2])})", text)


def statements(translate, program):
    """The parts of a program: (name or None, expression)"""
    program = SIGNATURE.sub("", COMMENT.sub(" ", program))
    if translate is mathematica:
        program = re.sub(r"\n\s+", " ", program)
        # a space between two factors multiplies, as in Log[4 Pi] or 2 g[1]
        program = re.sub(r"(?<=[\w)\]])[ \t]+(?=[A-Za-z0-9(])", "*", program)
    for statement in parts(program, ";\n:" if translate is pari else ";\n"):
        statement = re.sub(r"^\{|\}$", "", statement.strip())
        if translate is mathematica:
            statement = re.sub(r"\b[A-Za-z]\w*\s*/\.\s*(?=FindRoot\s*\[)", "", statement)  # x /. FindRoot[...] is x
        if translate is mathematica:  # x // N[#, 100]& // RealDigits
            statement = parts(statement.replace("//", "\0"), "\0")[0]
            # {digits, exponent} = RealDigits[...]
            statement = re.sub(r"^\{?[\w, ]*\}\s*=\s*(?=RealDigits)", "", statement)
        match = ASSIGNED.match(statement)
        if match and match[2]:  # the value of a function at a number, which stands for nothing else here
            yield None, match[3]
        else:
            yield (match[1], match[3]) if match else (None, statement)


def trees_in(text):
    """[(tree, {name: tree})]: the expressions, and what the names in them stand for"""
    found = []
    for translate, program in programs(text):
        if len(program) > LARGEST:
            continue
        names = {}
        for part in statements(translate, program):
            name, expression = part
            calls = [expression]
            if translate is mathematica:  # RealDigits can be anywhere, as in Join[{0}, RealDigits[...][[1]]]
                for match in re.finditer(r"\bRealDigits\s*\[", expression):
                    try:
                        calls.append(parts(expression[match.end():end_of(expression, match.end() - 1) - 1])[0])
                    except Unreadable:
                        pass
            for call in calls:
                try:
                    written = with_calls(cleaned(call), translate)
                    tree, rest = read_whole(written)
                    if rest.strip(" .;"):
                        continue
                except (Unreadable, RecursionError, IndexError, ValueError):
                    continue
                if name is not None and call is expression and tree != ("name", name):
                    names[name] = tree
                found.append((tree, dict(names)))
    return found
