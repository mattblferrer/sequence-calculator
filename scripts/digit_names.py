"""Turns names of OEIS entries about digits into the language of src/native/digit_lists.cpp, for digit_lists.py:

  Number of digits >= 7 in decimal representation of n.                          as count(x->x>=7,digits(n,10))
  Number of i such that d(i) <= d(i-1), where Sum_{i=0..m} d(i)*2^i is ...       as count(x->x>=0,diff(digits(n,2)))

Each rule is a regular expression for the whole name, with one or more expressions, where {1} is the first group and so on. In
these, D stands for the digits of n in base {b}, and K for those of k. d(0) is the last digit, as in the entries. A group with a
name of a number, such as "two", becomes the number. Where the name doesn't say if 0 counts, both ways are there, and the
published terms decide.
"""

import re

WORDS = {word: i for i, word in enumerate("zero one two three four five six seven eight nine ten eleven twelve".split())}
BASES = {"binary": 2, "ternary": 3, "quaternary": 4, "octal": 8, "decimal": 10, "hexadecimal": 16}
PALINDROMES = {2: 6995, 3: 14190, 4: 14192, 5: 29952, 6: 29953, 7: 29954, 8: 29803, 9: 29955, 10: 2113}
WHERE = r",? ?where .*?d\(i\)\*(?P<b>\d+)\^i.*? representation of n"
SIGNS = {"<": ">", "<=": ">=", ">": "<", ">=": "<=", "=": "="}  # d(i) < d(i-1) means that the digits rise from left to right
HALF = r"\(1/2\)\*Sum ?_?(?:\{i\} ?)?\{?\|d\(i\) ?- ?e\(i\)\|\}?" + WHERE + r",? and .*? in "
FROM = ("from(0)", "from(1)")
BIJECTIVE = "value(at(while(x->at(x,1)>0,x->let(y,quo(at(x,1)-1,{b}),[y,join([at(x,1)-{b}*y],at(x,2))]),[{x},[]]),2),10)"


def numbers(condition):
    """The numbers k with a condition, from 0 or 1 on"""
    return [f"filter(k->{condition},{start})" for start in FROM]


RULES = [(re.compile(pattern, re.I), made if isinstance(made, list) else [made]) for pattern, made in [
    # digits read in another base, or changed one by one
    (r"Sum_?\{(?:i ?= ?0 ?\.\. ?m\} )?d\(i\)\*(?P<c>\d+)\^i[^w]*?" + WHERE, "value(D,{c})"),
    (r"Replace (?P<b>\d+)\^k with \(?(?P<c>-?\d+)\)?\^k in (?:binary|ternary|base[- ]\d+) expansion of n", "value(D,{c})"),
    (r"(?:.*\. )?Replace 3\^k with \(?(?P<c>-?\d+)\)?\^k in balanced ternary expansion of n", "value(balanced(n,3),{c})"),
    (r"Base-(?P<b>\d+) complement of n.*negative\)", "value(map(x->({b}-x)%{b},D),{b})"),
    (r"Write in base k, complement, reverse\. Case k ?= ?(?P<b>\d+)", "value(reverse({b}-1-D),{b})"),
    (r"(?:Generalized nim sum .*; )?Carryless multiplication (?P<c>\d) X n base (?P<b>10)", "value(map(x->{c}*x%10,D),10)"),
    (r"A binary encoding of (?P<d>\d)-digits in base-(?P<b>\d+) representation of n", "value(map(x->x={d},D),2)"),
    (r"a\(n\) = n represented in bijective base-(?P<b>\d) numeration", BIJECTIVE.replace("{x}", "n")),
    (r"a\(n\) = Fibonacci\(n\) represented in bijective base-(?P<b>\d) numeration", BIJECTIVE.replace("{x}", "A000045(n)")),
    (r"(?:Remove|Omit) digits (?P<l>\d(?:, \d)+) from n", "value(filter(x->not(has([{l}],x)),digits(n,10)),10)"),
    # what is between neighbors
    (r"Number of i such that d\(i\) ?(?P<s>[<>]=?|=) ?d\(i-1\)" + WHERE, "count(x->x{s}0,diff(D))"),
    (r"Number of i such that \|d\(i\) ?- ?d\(i-1\)\| ?= ?(?P<k>\d+)" + WHERE, "count(x->abs(x)={k},diff(D))"),
    (r"Sum_?\{.*?\|d\(i\) ?- ?d\(i-1\)\|.*?" + WHERE, "sum(map(x->abs(x),diff(D)))"),
    (r"Sum_?\{.*?d\(i\) ?> ?d\(i-1\).*?" + WHERE, "sum(map(x->max(0,-x),diff(D)))"),
    (r"Sum_?\{.*?d\(i\) ?< ?d\(i-1\).*?" + WHERE, "sum(map(x->max(0,x),diff(D)))"),
    (r"If d,e are consecutive digits of n in base (?P<b>\d+), then \|d-e\|>=(?P<k>\d+)", numbers("all(x->abs(x)>={k},diff(K))")),
    # against the digits in another order
    (HALF + r"nondecreasing order.*", ["sum(abs(D-reverse(sort(D))))/2", "sum(abs(D-sort(D)))/2"]),
    (HALF + r"nonincreasing order.*", ["sum(abs(D-sort(D)))/2", "sum(abs(D-reverse(sort(D))))/2"]),
    (HALF + r"reverse order.*", "sum(abs(D-reverse(D)))/2"),
    # counts
    (r"Number of digits (?P<t>[<>]=?) (?P<k>\d) in (?:the )?(?P<w>decimal) representation of n", "count(x->x{t}{k},D)"),
    (r"Number of digits (?P<t>[<>]=?) (?P<k>\d) in the (?P<w>decimal) representations of all integers from 0 to n",
     "totals(map(k->count(x->x{t}{k},K),from(0)))"),
    (r"\(number of digits <=(?P<k>\d)\)-\(number of digits >\d\) in base (?P<b>\d+) representation of n", "sum(map(x->if(x<={k},1,-1),D))"),
    (r"Number of integers m such that m \+ \(sum of digits in base-(?P<b>\d+) representation of m\) = (?P<c>\d*)n",
     "count(k->k+sum(K)={c}*n,range(max(0,{c}*n-({b}-1)*len(digits({c}*n,{b}))),{c}*n))"),
    (r"Number of base (?P<b>\d+) n-digit numbers with adjacent digits differing by (?P<d>\w+) or less",
     "join([1],map(x->sum(x),iterate(x->map(y->sum(drop(take(x,min({b},y+{d})),max(0,y-1-{d}))),range(1,{b})),repeat(1,{b}))))"),
    (r"Number of distinct anagrams of digits of n without leading zeros", "count(x->first(x)>0,permutations(digits(n,10)))"),
    (r"Number of distinct even numbers formed from the digits of n", "count(x->last(x)%2=0,permutations(digits(n,10)))"),
    (r"Total number of holes in decimal expansion of the number n, assuming 4 has 1 hole", "sum(map(x->at([1,0,0,0,1,0,1,0,2,1],x+1),digits(n,10)))"),
    (r"Number of palindromes in all base b representations for n, for 2<=b<=n", "count(b->let(x,digits(n,b),x=reverse(x)),range(2,n))"),
    # sums
    (r"Sum of (?:the )?(?:binary )?digits of (?:the )?n-th base[- ](?P<b>\d+) palindrome", ["sum(digits(P(n),{b}))", "sum(digits(P(n+1),{b}))"]),
    (r"\|First digit - second digit \+ third digit - fourth digit \.\.\.\| = (?P<k>\d+)", numbers("abs(value(digits(k,10),-1))={k}")),
    (r"First \(leftmost\) digit - second digit \+ third digit - fourth digit \.\.\.\. = (?P<k>\d+)", numbers("value(reverse(digits(k,10)),-1)={k}")),
    (r"Sum of digits = (?P<k>\d+) times number of digits", numbers("sum(digits(k,10))={k}*len(digits(k,10))")),
    (r"Difference between sums of alternate digits of n starting with the last.*", "value(digits(n,10),-1)"),
    (r"Absolute value of first digit of n minus sum of other digits of n", "let(x,digits(n,10),abs(2*first(x)-sum(x)))"),
    (r"\(Sum of digits of n\)\^n", "sum(digits(n,10))^n"),
    (r"\(1/2\)\*\(\(Sum of digits of n\)\^2 \+ \(Sum of digits\^2 of n\)\)", "let(x,digits(n,10),(sum(x)^2+sum(x^2))/2)"),
    (r"GCD of all the numbers obtained by permuting the digits of n", "gcd(map(x->value(x,10),permutations(digits(n,10))))"),
    (r"Product of all numbers formed by permuting the digits of n", "product(map(x->value(x,10),permutations(digits(n,10))))"),
    # runs and blocks
    (r"(?:a\(n\) ?= ?)?so ?- ?se, where so\(se\) ?= ?sum of odd\(even\) base[- ](?P<b>\d+) run lengths of n", "sum(map(x->if(x%2=1,x,-x),runlengths(D)))"),
    (r"(?:Number of )?Runs of (?P<o>odd|even) length in the base[- ](?P<b>\d+) representation of n", "count(x->x%2={o},runlengths(D))"),
    (r"Base[- ](?P<b>\d+) run lengths alternate: (?P<o>odd|even), (?:odd|even), (?:odd|even), ?\.*",
     numbers("let(x,runlengths(K),all(y->(at(x,y)+y)%2=1-{o},range(1,len(x))))")),
    (r"Base[- ](?P<b>\d+) run lengths form a palindrome", numbers("let(x,runlengths(K),x=reverse(x))")),
    (r"Reading (?:a\(n\)|n|base-(?P<b>\d+)) expansion from left to right, run lengths strictly (?P<r>decrease|increase)",
     numbers("all(x->x{r}0,diff(runlengths(K)))")),
    (r"a\(n\) = \(1/2\)\*\(n-th number whose base-(?P<b>\d+) representation has exactly (?P<k>\d+) runs\)", "map(x->x/2,filter(k->len(runlengths(K))={k},from(1)))"),
    (r"Length of longest palindromic subword of \(n base (?P<b>\d+)\)", "max(map(x->len(x),filter(x->x=reverse(x),blocks(D))))"),
    (r"Length of longest contiguous block of (?P<d>\d)'s in binary expansion of n\^2", "max([0],map(x->len(x),filter(x->first(x)={d},runs(digits(n^2,2)))))"),
    (r"Length of n-th run of digit (?P<d>\d+) in A(?P<id>\d{6})", [f"map(x->len(x),filter(x->first(x)={{d}},runs(map(k->A{{id}}(k),{start}))))" for start in FROM]),
    (r"Reading binary expansion from right to left, run lengths strictly (?P<r>decrease|increase)",
     numbers("all(x->x{r}0,diff(reverse(runlengths(K))))")),
    (r"In base (?P<b>\d+), \(sum of even run lengths\) ?= ?\(sum of odd run lengths\)", numbers("sum(map(x->if(x%2=1,x,-x),runlengths(K)))=0")),
    (r"Base (?P<b>\d+) numbers d\(1\)\.\.\.d\(j\) such that d\(i\) ?(?P<e>!?=) ?d\(j\+1-i\) for all but (?P<k>\d+) values of i",
     [f"map(k->value(K,10),{text})" for text in numbers("count(x->not(x{e}0),K-reverse(K))={k}")] + numbers("count(x->not(x{e}0),K-reverse(K))={k}")),
    (r"Inserting a digit '(?P<d>\d)' between (?:all )?adjacent digits of [nk] makes a prime",
     ["filter(k->isprime(value(drop(flat(map(x->[{d},x],digits(k,10))),1),10)),from(%d))" % start for start in (0, 10)]),
    (r"Intrinsic (?P<k>\d+)-palindromes: n is an intrinsic k-palindrome if it is a k-digit palindrome in some base",
     "filter(k->any(b->let(x,digits(k,b),and(len(x)={k},x=reverse(x))),range(2,isqrt(k)+1)),from(1))"),
    (r"In the list of divisors of n \(in base (?P<b>\d+)\), each digit 0-\d+ appears equally often",
     "filter(k->let(y,flat(map(d->digits(d,{b}),divisors(k))),all(x->count(z->z=x,y)*{b}=len(y),range(0,{b}-1))),from(1))"),
    (r"Base[- ](?P<b>\d+) perfect digital invariants.*for some k", numbers("any(p->sum(K^p)=k,range(1,if(k<2,1,log(2,k)+1)))")),
    (r"a\(n\) = image of n under the base-(?P<b>\d+) Kaprekar map.*", "let(x,sort(D),value(reverse(x),{b})-value(x,{b}))"),
    (r"LCM of run lengths in binary representation of n", "lcm(runlengths(digits(n,2)))"),
    (r"Product of run lengths in Zeckendorf representation of n", "product(runlengths(zeckendorf(n)))"),
    (r"(?P<k>\d+)\^a\(n\) is (?:the )?smallest power of \d+ beginning with n",
     ["let(y,digits(n,10),least(m->take(digits({k}^m,10),len(y))=y,%d))" % start for start in (0, 1)]),
    # digits in two bases
    (r"Every base (?P<b>\d+) digit of n is a base (?P<c>\d+) digit of n", numbers("len(without(K,digits(k,{c})))=0")),
    (r"The decimal representation of n is a substring of its base (?P<b>\d+) representation", numbers("matches(K,digits(k,10))>0")),
    # the first digit, and how many there are
    (r"Initial decimal digit of n\^(?P<k>\d+)", "first(digits(n^{k},10))"),
    (r"Initial (?:decimal )?digit of (?P<k>\d+)\^n", "first(digits({k}^n,10))"),
    (r"Number of digits in (?P<k>\d+)\^\(n!\)", "if({k}^n!<10,1,log(10,{k}^n!)+1)"),
    (r"Parity of (?:the )?(?:sum of )?digits of n", "sum(digits(n,10))%2"),
]]


def suggestions(name, offset, start):
    """[(first terms, expression)] for the name of an entry"""
    name = re.sub(r"^a\(n\) ?=(?! ?(?:so\b|n rep|Fib|image|\(1/2\)\*\(n-th)) ?", "", re.sub(r"\s+", " ", name.strip()).rstrip("."))
    found = []
    for pattern, expressions in RULES:
        match = pattern.fullmatch(name)
        if not match:
            continue
        given = {key: value for key, value in match.groupdict().items() if value is not None}
        for key, value in given.items():
            if value.lower() in WORDS:
                given[key] = str(WORDS[value.lower()])
        base = given.setdefault("b", str(BASES.get(given.get("w", "").lower(), 2)))
        if "s" in given:
            given["s"] = SIGNS[given["s"]]
        if given.get("e") == "!=":
            given["e"] = "<>"
        if "o" in given:
            given["o"] = str(int(given["o"].lower() == "odd"))
        if "r" in given:
            given["r"] = "<" if given["r"] == "decrease" else ">"
        if given.get("c") == "":  # the 1 in "= n"
            given["c"] = "1"
        if int(base) < 2:
            continue
        for text in expressions:
            if "P(" in text:
                if int(base) not in PALINDROMES:
                    continue
                text = text.replace("P(", f"A{PALINDROMES[int(base)]:06}(")
            text = re.sub(r"\bD\b", "digits(n,{b})", re.sub(r"\bK\b", "digits(k,{b})", text))
            text = re.sub(r"\{(\w+)\}", lambda part: given[part[1]].replace(" ", ""), text)
            found.append(([], text))
    return found
