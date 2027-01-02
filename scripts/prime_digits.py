"""Turns names of OEIS prime-search (PS) entries with digit conditions into the language of src/native/digit_lists.cpp,
for digit_lists.py (P9.6.7):

  Primes whose base-3 representation is also the base-10 representation of a prime.
  Primes from merging of 4 successive digits in decimal expansion of Pi.
  Palindromic primes with middle digit 4.
"""

import re

PRIMES = "map(k->A000040(k),from(1))"
PALINDROMIC_PRIMES = "map(k->A002385(k),from(1))"
PALINDROMES = {2: 6995, 3: 14190, 4: 14192, 5: 29952, 6: 29953, 7: 29954, 8: 29803, 9: 29955, 10: 2113}

# (regex for constant name, A-number of decimal digits, offset of that A-number)
MERGING_CONSTANTS = [
    (r"Pi", 796, 1),
    (r"e", 1113, 1),
    (r"(?:the )?Euler-Mascheroni [Cc]onstant", 1620, 0),
    (r"sqrt\(2\)", 2193, 1),
    (r"sqrt\(3\)", 2194, 1),
    (r"(?:the )?Golden Ratio(?:, \(1\+sqrt\(5\)\)/2)?", 1622, 1),
    (r"Catalan'?s constant", 6752, 0),
    (r"cos\(1\)", 49469, 0),
    (r"exp\(2\)", 68985, 0),
    (r"exp\(Pi\)", 39661, 2),
    (r"Zeta\(2\)(?: or \(Pi\^2\)/6)?", 13661, 1),
    (r"\(?Pi\^2\)?", 2388, 1),
]

MERGING = re.compile(
    r"Primes (?:from|obtained by) merging of (?P<k>\d+) successive digits in (?:the )?decimal expansion of "
    r"(?P<const>.+?)(?: (?P<mode>allowing|forbidding) leading zeros?)?$",
    re.I,
)

RULES = [(re.compile(pattern, re.I), made if isinstance(made, list) else [made]) for pattern, made in [
    # base conversions and palindromes
    (r"Primes whose base-(?P<b1>\d+) representation (?:also is|is also) the base-(?P<b2>\d+) representation of a prime",
     f"filter(p->isprime(value(digits(p,{{b1}}),{{b2}})),{PRIMES})"),
    (r"Primes that are palindromic in base (?P<b>\d+)(?: \(.*\))?",
     [f"filter(p->isprime(p),map(k->P(k),from(1)))",
      f"filter(p->let(x,digits(p,{{b}}),x=reverse(x)),{PRIMES})"]),
    (r"Palindromic primes in base (?P<b>\d+) \(written in base \d+\)",
     [f"map(p->value(digits(p,{{b}}),10),filter(p->isprime(p),map(k->P(k),from(1))))",
      f"map(p->value(digits(p,{{b}}),10),filter(p->let(x,digits(p,{{b}}),x=reverse(x)),{PRIMES}))"]),
    (r"Palindromic primes with middle digit (?P<d>\d)",
     f"filter(p->let(x,digits(p,10),and(len(x)%2=1,at(x,quo(len(x),2)+1)={{d}})),{PALINDROMIC_PRIMES})"),
    (r"Palindromic primes in which all internal digits are (?P<d>\d)",
     f"filter(p->all(y->y={{d}},drop(drop(digits(p,10),1),-1)),{PALINDROMIC_PRIMES})"),
    (r"Emirps in base (?P<b>\d+)",
     f"filter(p->let(r,value(reverse(digits(p,{{b}})),{{b}}),and(r<>p,isprime(r))),{PRIMES})"),
    (r"Primes whose reversal in base (?P<b>\d+) is also (?:a )?prime.*",
     [f"filter(p->let(r,value(reverse(digits(p,{{b}})),{{b}}),isprime(r)),{PRIMES})",
      f"filter(p->let(r,value(reverse(digits(p,{{b}})),{{b}}),and(r<>p,isprime(r))),{PRIMES})"]),
    # digit sets, frequencies, means, differences, positions
    (r"Primes with digits in nondecreasing order",
     f"filter(p->let(x,digits(p,10),x=sort(x)),{PRIMES})"),
    (r"Primes with digits in nonincreasing order",
     f"filter(p->let(x,digits(p,10),x=reverse(sort(x))),{PRIMES})"),
    (r"Primes consisting only of digits (?P<a>\d) and (?P<b>\d) occurring with equal frequency",
     f"filter(p->let(x,digits(p,10),and(len(without(x,[{{a}},{{b}}]))=0,count({{a}},x)=count({{b}},x))),{PRIMES})"),
    (r"Primes with integer arithmetic mean of digits ?= ?(?P<k>\d+) in base (?P<b>\d+)",
     f"filter(p->let(x,digits(p,{{b}}),sum(x)={{k}}*len(x)),{PRIMES})"),
    (r"Primes with consecutive digits that differ exactly by (?P<k>\d+)",
     f"filter(p->all(x->abs(x)={{k}},diff(digits(p,10))),{PRIMES})"),
    (r"Primes whose consecutive digits differ by (?P<a>\d+) or (?P<b>\d+)",
     f"filter(p->all(x->or(abs(x)={{a}},abs(x)={{b}}),diff(digits(p,10))),{PRIMES})"),
    (r"Primes with either no internal digits or all internal digits are (?P<d>\d)",
     f"filter(p->all(y->y={{d}},drop(drop(digits(p,10),1),-1)),{PRIMES})"),
    (r"Primes with first digit (?P<d>\d)",
     f"filter(p->first(digits(p,10))={{d}},{PRIMES})"),
    (r"Primes with maximum digit ?= ?(?P<d>\d)",
     f"filter(p->max(digits(p,10))={{d}},{PRIMES})"),
    (r"Primes that remain prime when a single \"(?P<d>\d)\" digit is inserted between any two (?:adjacent |consecutive )?digits.*",
     [f"filter(p->let(x,digits(p,10),and(len(x)>1,all(i->isprime(value(join(take(x,i),[{{d}}],drop(x,i)),10)),range(1,len(x)-1)))),{PRIMES})",
      f"filter(p->let(x,digits(p,10),all(i->isprime(value(join(take(x,i),[{{d}}],drop(x,i)),10)),range(1,len(x)-1))),{PRIMES})"]),
    (r"Primes p such that the p-th digit in the decimal expansion of Pi is (?P<d>\d)",
     f"filter(p->A000796(p)={{d}},{PRIMES})"),
    (r"Primes with digits \(0,\.\.\.,(?P<m>\d)\) taken as base (?P<b>\d+) and converted to base 10",
     f"map(p->value(digits(p,10),{{b}}),filter(p->all(d->d<{{b}},digits(p,10)),{PRIMES}))"),
]]

ENDING_IN = re.compile(r"Prime(?: number)?s ending in (?:the prime number )?(?P<k>\d+)$", re.I)
CONTAINING = re.compile(r"Prime(?: number)?s containing the string (?P<k>\d+)$", re.I)


def suggestions(name):
    """[(first terms, expression)] for the name of a PS entry with digit conditions."""
    name = re.sub(r"\s+", " ", name.strip()).rstrip(".")
    found = []
    if m := MERGING.fullmatch(name):
        k = int(m["k"])
        const_text = m["const"].strip()
        mode = (m["mode"] or "").lower()
        if 1 <= k <= 18:
            for pat, aid, start in MERGING_CONSTANTS:
                if re.fullmatch(pat, const_text, re.I):
                    stream = f"map(i->value(map(j->A{aid:06}(i+j),range(0,{k - 1})),10),from({start}))"
                    no_lead = f"filter(x->and(x>={10 ** (k - 1)},isprime(x)),{stream})"
                    allow_lead = f"filter(x->isprime(x),{stream})"
                    if mode == "allowing":
                        found.append(([], allow_lead))
                    elif mode == "forbidding":
                        found.append(([], no_lead))
                    else:
                        found.append(([], no_lead))
                        found.append(([], allow_lead))
                    break
    if m := ENDING_IN.fullmatch(name):
        k = m["k"]
        found.append(([], f"filter(p->p%{10 ** len(k)}={int(k)},{PRIMES})"))
    if m := CONTAINING.fullmatch(name):
        digits_list = ",".join(m["k"])
        found.append(([], f"filter(p->matches(digits(p,10),[{digits_list}])>0,{PRIMES})"))
    for pattern, expressions in RULES:
        if match := pattern.fullmatch(name):
            given = {key: value for key, value in match.groupdict().items() if value is not None}
            if any(int(given[k]) < 2 for k in ("b", "b1", "b2") if k in given):
                continue
            for expr in expressions:
                if "P(" in expr:
                    base = int(given["b"])
                    if base not in PALINDROMES:
                        continue
                    expr = expr.replace("P(", f"A{PALINDROMES[base]:06}(")
                found.append(([], re.sub(r"\{(\w+)\}", lambda part: given[part[1]], expr)))
    return found
