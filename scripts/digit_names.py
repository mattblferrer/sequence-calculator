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
BASES = {
    "binary": 2, "ternary": 3, "quaternary": 4, "quinary": 5, "senary": 6,
    "septenary": 7, "octal": 8, "nonary": 9, "decimal": 10, "duodecimal": 12, "hexadecimal": 16,
}
PALINDROMES = {2: 6995, 3: 14190, 4: 14192, 5: 29952, 6: 29953, 7: 29954, 8: 29803, 9: 29955, 10: 2113}
WHERE = r",? ?where .*?d\(i\)\*(?P<b>\d+)\^i.*? representation of n"
SIGNS = {"<": ">", "<=": ">=", ">": "<", ">=": "<=", "=": "="}  # d(i) < d(i-1) means that the digits rise from left to right
HALF = r"\(1/2\)\*Sum ?_?(?:\{i\} ?)?\{?\|d\(i\) ?- ?e\(i\)\|\}?" + WHERE + r",? and .*? in "
FROM = ("from(0)", "from(1)")
BIJECTIVE = "value(at(while(x->at(x,1)>0,x->let(y,quo(at(x,1)-1,{b}),[y,join([at(x,1)-{b}*y],at(x,2))]),[{x},[]]),2),10)"
BASE_WORD = r"binary|ternary|quaternary|quinary|senary|septenary|octal|nonary|decimal|duodecimal|hexadecimal"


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
    (r"Sums of distinct powers of (?P<c>\d+)", "value(digits(n,2),{c})"),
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
    (r"Length of longest contiguous block of (?P<d>\d)'s in binary expansion of n-th triangular number",
     "max([0],map(x->len(x),filter(x->first(x)={d},runs(digits(n*(n+1)/2,2)))))"),
    (r"(?:Run length|Length) of (?:the )?n-th run of (?:the )?digit (?P<d>\d+) in A(?P<id>\d{6})",
     [f"map(x->len(x),filter(x->first(x)={{d}},runs(map(k->A{{id}}(k),{start}))))" for start in FROM]),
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
    # digit functions of other sequences (P9.5.10)
    (rf"(?:Sequence |Terms of )?(?:[^()]+ \()?A(?P<id>\d{{6}})\)?(?:\(n\))? (?:as )?(?:written |shown |expressed |represented )?in (?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD}))",
     ["value(digits(A{id}(n),{b10}),10)", *[f"value(digits(A{{id}}(n),10),{b})" for b in (2, 3, 4, 8, 5, 6, 7, 9)]]),
    (rf"(?P<w10>{BASE_WORD}) equivalents? of (?:sequence )?A(?P<id>\d{{6}})",
     ["value(digits(A{id}(n),{b10}),10)", *[f"value(digits(A{{id}}(n),10),{b})" for b in (2, 3, 4, 8, 5, 6, 7, 9)]]),
    (r"Base[- ](?P<b10>\d+) representation of (?:the )?(?:terms of |primes at )?A(?P<id>\d{6})(?:\(n\))?",
     "value(digits(A{id}(n),{b10}),10)"),
    (r"Base[- ](?P<b10>\d+) representation of (?P<k>\d+) and the primes at A(?P<id>\d{6})",
     [f"join([value(digits({{k}},{{b10}}),10)],map(k->value(digits(A{{id}}(k),{{b10}}),10),{start}))" for start in FROM]),
    (rf"(?:Sum of (?:the )?(?:(?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD})) )?digits|Digit(?:al)? sum) (?:of|in) (?:the )?(?:n-th term of )?(?:sequence )?A(?P<id>\d{{6}})(?:\(n\))?",
     "sum(digits(A{id}(n),{b10}))"),
    (rf"Number of (?:(?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD})) )?digits (?:of|in) (?:the )?(?:n-th term of )?(?:sequence )?A(?P<id>\d{{6}})(?:\(n\))?(?: (?:written )?in (?:base[- ](?P<b2>\d+)|(?P<w2>{BASE_WORD})))?",
     "len(digits(A{id}(n),{b10}))"),
    (r"Product of (?:the )?non-?zero digits of (?:the )?(?:n-th term of )?A(?P<id>\d{6})(?:\(n\))?",
     "product(filter(x->x>0,digits(A{id}(n),10)))"),
    (r"Product of (?:the )?digits of (?:the )?(?:n-th term of )?A(?P<id>\d{6})(?:\(n\))?",
     "product(digits(A{id}(n),10))"),
    (rf"(?:A )?Binary encoding of (?P<d>\d)-digits in (?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD})) representation of A(?P<id>\d{{6}})(?:\(n\))?",
     "value(map(x->x={d},digits(A{id}(n),{b10})),2)"),
    (rf"Number of (?P<d>\d)'?s in (?:the )?(?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD})) (?:expansion|representation) of A(?P<id>\d{{6}})(?:\(n\))?",
     "count({d},digits(A{id}(n),{b10}))"),
    (rf"(?:Reversal|Reverse) of A(?P<id>\d{{6}})(?:\(n\))?(?: in (?:base[- ](?P<b10>\d+)|(?P<w10>{BASE_WORD})))?",
     "value(reverse(digits(A{id}(n),{b10})),{b10})"),
    (r"(?:First|Leading|Initial) (?:decimal )?digit of A(?P<id>\d{6})(?:\(n\))?", "first(digits(A{id}(n),10))"),
    (r"(?:Last|Final) (?:decimal )?digit of A(?P<id>\d{6})(?:\(n\))?", "last(digits(A{id}(n),10))"),
    (r"(?:Largest|Maximal|Maximum) (?:decimal )?digit of A(?P<id>\d{6})(?:\(n\))?", "max(digits(A{id}(n),10))"),
    (r"(?:Smallest|Minimal|Minimum) (?:decimal )?digit of A(?P<id>\d{6})(?:\(n\))?", "min(digits(A{id}(n),10))"),
    (r"Number of 1's minus number of 0's in first n terms of A(?P<id>\d{6})",
     [f"totals(map(k->if(A{{id}}(k)=1,1,if(A{{id}}(k)=0,-1,0)),{start}))" for start in FROM]),
    (r"(?P<k>\d+)-adic valuation of (?:the )?(?:n-th term of )?A(?P<id>\d{6})(?:\(n\))?", "valuation(A{id}(n),{k})"),
    (r"Fixed points of (?:the )?(?:[^()]+ )?A(?P<id>\d{6})", [f"filter(k->A{{id}}(k)=k,{start})" for start in FROM]),
    (r"Indices of terms in A(?P<id>\d{6}) with value (?P<k>-?\d+)", [f"filter(k->A{{id}}(k)={{k}},{start})" for start in FROM]),
    (r"Inverse(?: permutation)? (?:to|of) A(?P<id>\d{6})", ["least(k->A{id}(k)=n,0)", "least(k->A{id}(k)=n,1)"]),
    (r"(?:a\(n\) is (?:the )?)?Square root of A(?P<id>\d{6})(?:\(n\))?", "sqrt(A{id}(n))"),
    (r"Digit '(?P<d>\d)' concatenated with (?:a\(n\)|n) is a prime",
     [f"filter(k->isprime(value(join([{{d}}],digits(k,10)),10)),{start})" for start in FROM]),
    (r"Concatenation of n and n ?\+ ?(?P<k>\d+)(?: or \{n,n\+\d+\})?", "value(join(digits(n,10),digits(n+{k},10)),10)"),
    (r"Concatenation of n-th prime(?: number)? and n-th lucky number", "value(join(digits(A000040(n),10),digits(A000959(n),10)),10)"),
    (r"(?:Decimal )?Concatenation of n-th lucky number and n-th prime(?: number)?", "value(join(digits(A000959(n),10),digits(A000040(n),10)),10)"),
    (r"(?P<k>\d+)-automorphic numbers(?:: final digits of \d+\*n\^2 agree with n)?",
     numbers("({k}*k^2)%10^len(digits(k,10))=k")),
    # concatenations and numbers made of given digits (P9.5.11)
    (r"(?P<k>\d+)-automorphic numbers ending in (?P<d>\d)(?:: final digits of \d+\*?n\^2 agree with n)?",
     ["distinct(map(s->at(s,1),iterate(s->let(x,at(s,1),let(p,at(s,2),[x+least(c->({k}*(x+c*p)^2)%(10*p)=x+c*p,0)*p,10*p])),[{d},10])))",
      "map(s->at(s,1),iterate(s->let(x,at(s,1),let(p,at(s,2),[x+least(c->({k}*(x+c*p)^2)%(10*p)=x+c*p,0)*p,10*p])),[{d},10]))"]),
    (r"(?:a\(n\) ?= ?)?0\+1\+2\+\.\.\.\+n in lunar arithmetic in base (?P<b>\d+) written in base \d+",
     "if(n<{b},n,value(join([first(digits(n,{b}))],repeat({b}-1,len(digits(n,{b}))-1)),10))"),
    (r"Digit '(?P<d>\d)' concatenated with (?:a\(n\)|n) is a lucky number",
     "map(x->value(drop(x,1),10),filter(x->and(first(x)={d},and(len(x)>1,at(x,2)>0)),map(k->digits(A000959(k),10),from(1))))"),
    (r"Numbers formed by concatenating (?P<k>\d+) consecutive prime numbers",
     "value(flat(map(i->digits(A000040(n+i),10),range(0,{k}-1))),10)"),
    (r"The first n digits of the juxtaposition of the base-(?P<b>\d+) numbers converted to decimal",
     ["value(take(flat(map(k->digits(k,{b}),from(1))),n),{b})", "value(take(flat(map(k->digits(k,{b}),from(0))),n),{b})"]),
    (r"(?P<k>\d+) 'Reverse and Add' steps are needed to reach a palindrome",
     "filter(m->let(s,take(iterate(x->x+value(reverse(digits(x,10)),10),m),{k}+1),and(all(y->let(d,digits(y,10),d<>reverse(d)),take(s,{k})),let(z,digits(last(s),10),z=reverse(z)))),from(0))"),
    (r"Numbers requiring (?P<k>\d+) steps to reach a prime under the prime factor concatenation procedure",
     "filter(m->and(not(isprime(m)),let(s,take(iterate(x->value(flat(map(p->flat(repeat(digits(at(p,1),10),at(p,2))),factors(x))),10),m),{k}+1),and(all(y->not(isprime(y)),take(s,{k})),isprime(last(s))))),from(4))"),
    (r"[ap]\(n\+1\) is (?:the )?next smallest prime beginning with [ap]\(n\), initial (?:prime|term) is (?P<k>\d+)",
     "iterate(x->at(while(s->at(s,1)=0,s->let(p,10*at(s,2),let(r,filter(k->isprime(k),range(p*x,p*(x+1)-1)),if(len(r)>0,[first(r),p],[0,p]))),[0,1]),1),{k})"),
    (r"a\(n\+1\) is (?:the )?next smallest (?:nontrivial )?square(?: not divisible by 10)? beginning with a\(n\), initial (?:square|term) is (?P<k>\d+)",
     ["iterate(x->at(while(s->at(s,1)=0,s->let(p,10*at(s,2),let(r,isqrt(p*x-1)+1,let(q,if(r%10=0,r+1,r),if(q^2<p*(x+1),[q^2,p],[0,p])))),[0,1]),1),{k})",
      "iterate(x->at(while(s->at(s,1)=0,s->let(p,10*at(s,2),let(r,isqrt(p*x-1)+1,if(r^2<p*(x+1),[r^2,p],[0,p]))),[0,1]),1),{k})"]),
    (r"Sum of (?:the )?digits of (?:the )?n-th base[- ](?P<b>1[1-9]|[2-9]\d) palindrome",
     "map(x->sum(digits(x,{b})),filter(k->let(d,digits(k,{b}),d=reverse(d)),from(0)))"),
    # lexicographically earliest sequences and permutations about digits (P9.5.12)
    (r"Permutation of (?:nonnegative|positive) integers: A(?P<c>\d{6})-conjugate of A(?P<id>\d{6})",
     "A{c}(A{id}(A{c}(n)))"),
    (r"Lexicographically earliest sequence of distinct positive terms such that, for any n > 0, n \* a\(n\) does not contain the digit (?P<d>\d) in decimal base",
     "lex(s->not(has(digits(at(s,4)*at(s,1),10),{d})),1,[])"),
    (r"Lexicographically earliest sequence of distinct positive terms such that the sum of two consecutive terms has Hamming weight >= (?P<k>\d+)",
     "lex(s->sum(digits(at(s,2)+at(s,1),2))>={k},1,[1])"),
    (r"Lexicographically earliest sequence of distinct positive terms such that for any n > 0, a\(n\) XOR a\(n\+1\) XOR a\(n\+2\) is prime.*",
     "lex(s->isprime(xor(xor(at(s,3),at(s,2)),at(s,1))),1,[1,2])"),
    (r"Lexicographically earliest sequence of distinct positive integers such that the first digit of a\(n\) is visible in a\(n\) \* a\(n\+1\)",
     "lex(s->has(digits(at(s,2)*at(s,1),10),first(digits(at(s,2),10))),1,[1])"),
]]

# Outer A-numbers rewritten into BigInt-safe digit_lists expressions so composition works beyond 64-bit n.
BIGINT_FUNCS = {
    "A007953": "sum(digits({x},10))",
    "A000120": "sum(digits({x},2))",
    "A010888": "let(y,{x},if(y=0,0,1+(y-1)%9))",
    "A007954": "product(digits({x},10))",
    "A051801": "product(filter(d->d>0,digits({x},10)))",
    "A055642": "len(digits({x},10))",
    "A070939": "len(digits({x},2))",
    "A004086": "value(reverse(digits({x},10)),10)",
    "A030101": "value(reverse(digits({x},2)),2)",
    "A000030": "first(digits({x},10))",
    "A010879": "({x})%10",
    "A054055": "max(digits({x},10))",
    "A054054": "min(digits({x},10))",
    "A007814": "valuation({x},2)",
    "A007949": "valuation({x},3)",
    "A023416": "count(0,digits({x},2))",
    "A053735": "sum(digits({x},3))",
    "A053737": "sum(digits({x},4))",
    "A053824": "sum(digits({x},5))",
    "A000217": "let(y,{x},y*(y+1)/2)",
    "A000290": "({x})^2",
    "A000578": "({x})^3",
    "A000142": "({x})!",
    **{f"A{7086 + b:06}": f"value(digits({{x}},{b}),10)" for b in range(2, 10)},
}

_ARG = r"n(?: ?[+-] ?\d+)?"
_CALL = rf"(A\d{{6}})\(({_ARG})\)"
_FORMULA_PATTERNS = [
    # a(n) = Axxxxxx(Ayyyyyy(n+-c))
    (re.compile(rf"a\(n\) ?= ?(A\d{{6}})\({_CALL}\)(?:\s*[.,;]|$|\s+-)"), "comp"),
    # a(n) = Axxxxxx(n+-c) op Ayyyyyy(n+-d)
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?([+\-*/]) ?{_CALL}(?:\s*[.,;]|$|\s+-)"), "bin_aa"),
    # a(n) = floor(Axxxxxx(n+-c) / (n|k))
    (re.compile(rf"a\(n\) ?= ?floor\({_CALL} ?/ ?(n|\d+)\)(?:\s*[.,;]|$|\s+-)"), "floor_div"),
    # a(n) = Axxxxxx(n+-c) / (n|k) or a(n)*n = Axxxxxx(n+-c)
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?/ ?(n|\d+)(?:\s*[.,;]|$|\s+-)"), "div"),
    (re.compile(rf"a\(n\) ?\* ?n ?= ?{_CALL}(?:\s*[.,;]|$|\s+-)"), "div_n"),
    # a(n) = Axxxxxx(n+-c)^k or k^Axxxxxx(n+-c) or Axxxxxx(n+-c)^(1/2)
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?\^ ?\(1/2\)(?:\s*[.,;]|$|\s+-)"), "sqrt"),
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?\^ ?(\d+)(?:\s*[.,;]|$|\s+-)"), "pow_k"),
    (re.compile(rf"a\(n\) ?= ?(\d+) ?\^ ?{_CALL}(?:\s*[.,;]|$|\s+-)"), "k_pow"),
    # a(n) = Axxxxxx(n+-c) mod k
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?(?:mod|%) ?(\d+)(?:\s*[.,;]|$|\s+-)"), "mod"),
    # a(n) = c*Axxxxxx(n+-c) +- d, or d +- Axxxxxx(n+-c), or Axxxxxx(n+-c) +- d
    (re.compile(rf"a\(n\) ?= ?(\d+) ?\* ?{_CALL} ?([+-]) ?(\d+)(?:\s*[.,;]|$|\s+-)"), "lin"),
    (re.compile(rf"a\(n\) ?= ?(\d+) ?\* ?{_CALL}(?:\s*[.,;]|$|\s+-)"), "mul"),
    (re.compile(rf"a\(n\) ?= ?(\d+) ?([+-]) ?{_CALL}(?:\s*[.,;]|$|\s+-)"), "c_op_a"),
    (re.compile(rf"a\(n\) ?= ?{_CALL} ?([+-]) ?(\d+|n)(?:\s*[.,;]|$|\s+-)"), "a_op_c"),
]


def _arg(text):
    return text.replace(" ", "")


def formula_suggestions(text, offset):
    """[(first terms, expression)] from factual %N and %F formulas referencing other sequences."""
    from oeis_formulas import split_lines
    facts, _, _ = split_lines(text)
    found = []
    for line in facts:
        line = re.sub(r"\s+", " ", line.strip())
        for pattern, kind in _FORMULA_PATTERNS:
            for m in pattern.finditer(line):
                if kind == "comp":
                    outer, inner, arg = m[1], m[2], _arg(m[3])
                    inner_expr = f"{inner}({arg})"
                    if outer in BIGINT_FUNCS:
                        found.append(([], BIGINT_FUNCS[outer].format(x=inner_expr)))
                    found.append(([], f"{outer}({inner_expr})"))
                elif kind == "bin_aa":
                    found.append(([], f"{m[1]}({_arg(m[2])}){m[3]}{m[4]}({_arg(m[5])})"))
                elif kind == "floor_div":
                    found.append(([], f"quo({m[1]}({_arg(m[2])}),{m[3]})"))
                elif kind == "div":
                    found.append(([], f"{m[1]}({_arg(m[2])})/{m[3]}"))
                    found.append(([], f"quo({m[1]}({_arg(m[2])}),{m[3]})"))
                elif kind == "div_n":
                    found.append(([], f"{m[1]}({_arg(m[2])})/n"))
                elif kind == "sqrt":
                    found.append(([], f"sqrt({m[1]}({_arg(m[2])}))"))
                elif kind == "pow_k":
                    found.append(([], f"{m[1]}({_arg(m[2])})^{m[3]}"))
                elif kind == "k_pow":
                    found.append(([], f"{m[1]}^{m[2]}({_arg(m[3])})"))
                elif kind == "mod":
                    found.append(([], f"{m[1]}({_arg(m[2])})%{m[3]}"))
                elif kind == "lin":
                    found.append(([], f"{m[1]}*{m[2]}({_arg(m[3])}){m[4]}{m[5]}"))
                elif kind == "mul":
                    found.append(([], f"{m[1]}*{m[2]}({_arg(m[3])})"))
                elif kind == "c_op_a":
                    found.append(([], f"{m[1]}{m[2]}{m[3]}({_arg(m[4])})"))
                elif kind == "a_op_c":
                    found.append(([], f"{m[1]}({_arg(m[2])}){m[3]}{m[4]}"))
    return found


_PADIC_ROOT = re.compile(
    r"Digits of (?:the |one of the (?:two|three|four|five|\d+) )?(?P<b>\d+)-adic integers? "
    r"(?P<expr>(?:\([^)]+\)|-?\d+)\^\(1/\d+\)|sqrt\([^)]+\))(?:\s+that\b.*|\s*\(.*)?$",
    re.I,
)
_PADIC_IDEMPOTENT = re.compile(r"Digits of an idempotent (?P<b>\d+)-adic number$", re.I)
_PADIC_POWER = re.compile(r"(?:The )?(?P<b>\d+)-adic integer x\s*=\s*\.+\d+ satisfying x\^(?P<k>\d+) = x(?:[;,].*)?$", re.I)
_PADIC_EQ = re.compile(
    r"(?:The )?(?P<b>\d+)-adic integer x(?:\s*=\s*\.+\d+)? (?:such that|satisfying) x\^(?P<k>\d+) = (?P<p>-?\d+)(?:/(?P<q>-?\d+))?$",
    re.I,
)


def padic_suggestions(name, start):
    """[(first terms, expression)] for b-adic Hensel lifting of roots and x^k = x."""
    found = []
    if m := _PADIC_IDEMPOTENT.fullmatch(name):
        b = int(m["b"])
        if 2 <= b <= 100 and 0 <= start < b:
            found.append(([], f"padicpower({b},2,{start})"))
    if m := _PADIC_POWER.fullmatch(name):
        b, k = int(m["b"]), int(m["k"])
        if 2 <= b <= 100 and 2 <= k <= 12 and 0 <= start < b:
            found.append(([], f"padicpower({b},{k},{start})"))
            if b % 4 == 2 and k % 2 == 1 and start % 2 == 1:
                found.append(([], f"padicpower({b},{k},{start + b})"))
    if m := _PADIC_EQ.fullmatch(name):
        b, k, p, q = int(m["b"]), int(m["k"]), int(m["p"]), int(m["q"] or 1)
        if 2 <= b <= 100 and 2 <= k <= 12 and q != 0 and 0 <= start < b:
            if b == 2 and k == 2:
                found.append(([], f"padicroot(2,2,{p},{q},1)"))
                found.append(([], f"padicroot(2,2,{p},{q},3)"))
            else:
                found.append(([], f"padicroot({b},{k},{p},{q},{start})"))
    if m := _PADIC_ROOT.fullmatch(name):
        b, expr = int(m["b"]), m["expr"].replace(" ", "")
        p = q = k = None
        if r := re.fullmatch(r"(-?\d+)\^\(1/(\d+)\)", expr):
            p, q, k = int(r[1]), 1, int(r[2])
        elif r := re.fullmatch(r"\((-?\d+)/(-?\d+)\)\^\(1/(\d+)\)", expr):
            p, q, k = int(r[1]), int(r[2]), int(r[3])
        elif r := re.fullmatch(r"\((-?\d+)/\(1-(\d+)\^(\d+)\)\)\^\(1/(\d+)\)", expr):
            p, q, k = int(r[1]), 1 - int(r[2]) ** int(r[3]), int(r[4])
        elif r := re.fullmatch(r"sqrt\((-?\d+)\)", expr):
            p, q, k = int(r[1]), 1, 2
        elif r := re.fullmatch(r"sqrt\((-?\d+)/(-?\d+)\)", expr):
            p, q, k = int(r[1]), int(r[2]), 2
        if p is not None and 2 <= b <= 100 and 2 <= k <= 12 and q != 0 and 0 <= start < b:
            if b == 2 and k == 2:
                found.append(([], f"padicroot(2,2,{p},{q},1)"))
                found.append(([], f"padicroot(2,2,{p},{q},3)"))
            else:
                found.append(([], f"padicroot({b},{k},{p},{q},{start})"))
    return found


def suggestions(name, offset, start):
    """[(first terms, expression)] for the name of an entry"""
    name = re.sub(r"^a\(n\) ?=(?! ?(?:so\b|n rep|Fib|image|\(1/2\)\*\(n-th)) ?", "", re.sub(r"\s+", " ", name.strip()).rstrip("."))
    found = padic_suggestions(name, start)
    for pattern, expressions in RULES:
        match = pattern.fullmatch(name)
        if not match:
            continue
        given = {key: value for key, value in match.groupdict().items() if value is not None}
        for key, value in given.items():
            if value.lower() in WORDS:
                given[key] = str(WORDS[value.lower()])
        base = given.setdefault("b", str(BASES.get(given.get("w", "").lower(), 2)))
        if "b2" in given:
            given["b10"] = given["b2"]
        elif "w2" in given:
            given["b10"] = str(BASES[given["w2"].lower()])
        else:
            given.setdefault("b10", str(BASES.get(given.get("w10", "").lower(), 10)))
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
        if int(base) < 2 or int(given["b10"]) < 2:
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
