"""Tests scripts/list_programs.py and scripts/digit_names.py, which turn programs and names of OEIS entries into expressions."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import digit_names  # noqa: E402
from digit_lists import gives_up, stops  # noqa: E402
import list_programs  # noqa: E402


def read(program, offset=0, language="o"):
    """The expressions for an entry with one program, which starts with 0 or 1, like its offset"""
    lines = "".join(f"%{language} A999999 {line}\n" for line in program.split("\n"))
    entry = f"%I A999999\n%S A999999 {offset},1,2\n%N A999999 A test.\n{lines}%O A999999 {offset},3\n"
    return [text for _, text in list_programs.suggestions(entry, offset, offset)]


def test_mathematica():
    for program, offset, expected in [
        ("Table[Count[IntegerDigits[n], _?(# > 4 &)], {n, 0, 120}]", 0, "count(x->x>4,digits(n,10))"),
        ("Select[Range[300], Length[Union[Length /@ Split[IntegerDigits[#, 2]]]] == 1 &]", 1,
         "filter(x->len(unique(map(y->len(y),runs(digits(x,2)))))=1,from(1))"),
        ("f[n_] := FromDigits[Reverse[IntegerDigits[n, 3]], 3]; Array[f, 80, 0]", 0, "value(reverse(digits(n,3)),3)"),
        ("NestList[# + Total[IntegerDigits[#]] &, 1, 50]", 1, "iterate(x->x+sum(digits(x,10)),1)"),
        ("a[n_] := Module[{s = 0, m = n}, While[m > 0, s = s + Mod[m, 7]; m = Floor[m/7]]; s]; Table[a[n], {n, 0, 60}]", 0,
         "at(while(x->at(x,2)>0,y->[at(y,1)+at(y,2)%7,quo(at(y,2),7)],[0,n]),1)"),
        ('Table[StringCount[IntegerString[n, 2], "11"], {n, 0, 60}]', 0, "apart(digits(n,2),[1,1])"),
        ("Accumulate[Rest[RealDigits[Pi, 10, 120][[1]]]]", 1, "totals(drop(map(x->A000796(x),from(1)),1))"),
        ("Mod[First[RealDigits[N[E, 100]]], 2]", 1, "A001113(n)%2"),
    ]:
        assert read(program, offset, "t")[0] == expected, program


def test_pari():
    for program, offset, expected in [
        ("(PARI) a(n) = vecsum(digits(n, 5));", 0, "sum(bits(n,5))"),
        ("(PARI) isok(k) = #Set(digits(k, 3)) == 1;", 1, "filter(x->len(unique(bits(x,3)))=1,from(1))"),
        ("(PARI) a(n) = my(d=digits(n), s=0); for(i=1, #d, if(d[i]%2, s+=d[i])); s;", 0,
         "let(x,bits(n,10),fold((y,z)->if(at(x,z)%2,y+at(x,z),y),0,range(1,len(x))))"),
        ("(PARI) a(n) = {my(c=0); while(n>9, n=vecprod(digits(n)); c++); c}", 0,
         "at(while(x->at(x,1)>9,y->[product(bits(at(y,1),10)),at(y,2)+1],[n,0]),2)"),
        ("(PARI) for(n=0,99,d=digits(n);p=prod(i=1,#d,d[i]);if(p>5,print1(n,\", \")))", 0, None),
        ("(PARI) a(n) = if(n%2, 1, n%3, 2, 5);", 0, "if(n%2,1,if(n%3,2,5))"),
        ("(PARI) A003415(n) = my(f=factor(n)); n*sum(i=1, #f~, f[i, 2]/f[i, 1]);", 1,
         "let(x,factors(n),sum(map(y->n*at(at(x,y),2)/at(at(x,y),1),range(1,len(x)))))"),
        ("(PARI) memo = Map();\na(n) = if(n<2,n,my(v); if(mapisdefined(memo,n,&v), v, v = a(n-1)+hammingweight(n); mapput(memo,n,v); (v)));", 0,
         "if(n<2,n,a(n-1)+sum(bits(n,2)))"),
        # the last function is the one for the sequence
        ("(PARI) b(n) = sumdigits(n);\na(n) = b(n)^2;", 0, "sum(bits(n,10))^2"),
    ]:
        found = read(program, offset)
        assert found if expected is None else found[0] == expected, (program, found)


def test_unreadable():
    for program in ('(PARI) a(n) = system("ls");', "(PARI) a(n) = unknown(n);", "(PARI) a(n) = while(n", "(Python) def a(n): return n"):
        assert read(program) == [], program


def test_names():
    for name, expected in [
        ("Number of digits >= 7 in decimal representation of n.", ["count(x->x>=7,digits(n,10))"]),
        ("Number of i such that d(i) >= d(i-1), where Sum_{i=0..m} d(i)*2^i is the base-2 representation of n.",
         ["count(x->x<=0,diff(digits(n,2)))"]),
        ("a(n)=Sum{d(i)*3^i: i=0,1,...,m}, where Sum{d(i)*5^i: i=0,1,...,m} is the base 5 representation of n.", ["value(digits(n,5),3)"]),
        ("If d,e are consecutive digits of n in base 7, then |d-e|>=4.",
         ["filter(k->all(x->abs(x)>=4,diff(digits(k,7))),from(0))", "filter(k->all(x->abs(x)>=4,diff(digits(k,7))),from(1))"]),
        ("a(n) = so - se, where so(se) = sum of odd(even) base-2 run lengths of n.", ["sum(map(x->if(x%2=1,x,-x),runlengths(digits(n,2))))"]),
        ("Sum of the digits of the n-th base 3 palindrome.", ["sum(digits(A014190(n),3))", "sum(digits(A014190(n+1),3))"]),
        ("Base-4 representation of A014486.", ["value(digits(A014486(n),4),10)"]),
        ("Sum of binary digits of A000045(n).", ["sum(digits(A000045(n),2))"]),
        ("Number of digits of A077722(n) written in base 8.", ["len(digits(A077722(n),8))"]),
        ("Run length of n-th run of digit 0 in A030548.",
         ["map(x->len(x),filter(x->first(x)=0,runs(map(k->A030548(k),from(0)))))",
          "map(x->len(x),filter(x->first(x)=0,runs(map(k->A030548(k),from(1)))))"]),
        ("2-adic valuation of A000045.", ["valuation(A000045(n),2)"]),
        ("Inverse permutation to A057889.", ["least(k->A057889(k)=n,0)", "least(k->A057889(k)=n,1)"]),
        ("Sums of distinct powers of 9.", ["value(digits(n,2),9)"]),
        ("3-automorphic numbers ending in 2: final digits of 3*n^2 agree with n.",
         ["distinct(map(s->at(s,1),iterate(s->let(x,at(s,1),let(p,at(s,2),[x+least(c->(3*(x+c*p)^2)%(10*p)=x+c*p,0)*p,10*p])),[2,10])))",
          "map(s->at(s,1),iterate(s->let(x,at(s,1),let(p,at(s,2),[x+least(c->(3*(x+c*p)^2)%(10*p)=x+c*p,0)*p,10*p])),[2,10]))"]),
        ("a(n) = 0+1+2+...+n in lunar arithmetic in base 2 written in base 2.",
         ["if(n<2,n,value(join([first(digits(n,2))],repeat(2-1,len(digits(n,2))-1)),10))"]),
        ("Digit '1' concatenated with a(n) is a lucky number.",
         ["map(x->value(drop(x,1),10),filter(x->and(first(x)=1,and(len(x)>1,at(x,2)>0)),map(k->digits(A000959(k),10),from(1))))"]),
        ("Numbers formed by concatenating 11 consecutive prime numbers.",
         ["value(flat(map(i->digits(A000040(n+i),10),range(0,11-1))),10)"]),
        ("The first n digits of the juxtaposition of the base-3 numbers converted to decimal.",
         ["value(take(flat(map(k->digits(k,3),from(1))),n),3)", "value(take(flat(map(k->digits(k,3),from(0))),n),3)"]),
        ("Permutation of nonnegative integers: A059893-conjugate of A153151.", ["A059893(A153151(A059893(n)))"]),
        ("Number of primes below n with many digits.", []),
    ]:
        assert [text for _, text in digit_names.suggestions(name, 0, 0)] == expected, name
    assert "value(digits(A036284(n),8),10)" in [text for _, text in digit_names.suggestions("Sequence A036284 written in octal.", 0, 0)]
    assert [text for _, text in digit_names.suggestions("Digits of the 4-adic integer 3^(1/3).", 0, 3)] == [
        "padicroot(4,3,3,1,3)"
    ]
    assert [text for _, text in digit_names.suggestions("Digits of an idempotent 6-adic number.", 0, 3)] == [
        "padicpower(6,2,3)"
    ]
    assert [text for _, text in digit_names.suggestions("Digits of one of the two 2-adic integers sqrt(-7) that ends in 01.", 0, 1)] == [
        "padicroot(2,2,-7,1,1)",
        "padicroot(2,2,-7,1,3)",
    ]
    assert [text for _, text in digit_names.suggestions("10-adic integer x = ...5807 satisfying x^5 = x.", 0, 7)] == [
        "padicpower(10,5,7)",
        "padicpower(10,5,17)",
    ]
    assert [text for _, text in digit_names.suggestions("10-adic integer x such that x^3 = -7/9.", 0, 3)] == [
        "padicroot(10,3,-7,9,3)"
    ]


def test_formulas():
    entry = (
        "%N A004099 Sum of digits of Euler numbers.\n"
        "%F A004099 a(n) = A007953(A000111(n)).\n"
        "%F A004099 Conjecture: a(n) = A000120(A000045(n)).\n"
    )
    got = [text for _, text in digit_names.formula_suggestions(entry, 0)]
    assert got[0] == "sum(digits(A000111(n),10))", got
    assert "A007953(A000111(n))" in got, got
    assert not any("A000045" in expr for expr in got), got

    entry2 = "%N A999999 a(n) = 1 - A030190(n).\n%F A999999 a(n) = A033002(n)/5.\n%F A999999 a(n) = 2^A031140(n).\n"
    got2 = [text for _, text in digit_names.formula_suggestions(entry2, 0)]
    assert "1-A030190(n)" in got2 and "A033002(n)/5" in got2 and "2^A031140(n)" in got2, got2


def test_stops():
    """A program that only looks up to a fixed number can't be used further than the published terms"""
    for text, expected in [
        ("len(filter(x->sum(digits(2^x,10))=n,range(1,1000)))", True),
        ("len(range(1,10^6))", True),
        ("value(fixeddigits(n,2,8),2)", True),
        ("value(take(range(1,90),n),10)", True),
        ("count(x->x>4,digits(n,10))", False),
        ("sum(map(x->count(x,digits(n,13)),range(0,12)))", False),  # all digits of base 13
        ("sum(range(0,n))", False),
        ("nest(x->x+1,n,2)", False),
        ("take(digits(n,2),-20)", False),
    ]:
        assert stops(text) == expected, text
    assert gives_up("at(while(x->and(at(x,1)<>1,at(x,2)<1000),y->[at(y,1)/2,at(y,2)+1],[n,0]),1)")
    assert not gives_up("while(x->x>999,x->sum(digits(x,10)),n)")


def test_prime_digits():
    import prime_digits
    for name, expected in [
        ("Primes whose base-3 representation is also the base-10 representation of a prime.",
         ["filter(p->isprime(value(digits(p,3),10)),map(k->A000040(k),from(1)))"]),
        ("Primes that are palindromic in base 2 (but written here in base 10).",
         ["filter(p->isprime(p),map(k->A006995(k),from(1)))",
          "filter(p->let(x,digits(p,2),x=reverse(x)),map(k->A000040(k),from(1)))"]),
        ("Palindromic primes with middle digit 4.",
         ["filter(p->let(x,digits(p,10),and(len(x)%2=1,at(x,quo(len(x),2)+1)=4)),map(k->A002385(k),from(1)))"]),
        ("Primes from merging of 4 successive digits in decimal expansion of Pi.",
         ["filter(x->and(x>=1000,isprime(x)),map(i->value(map(j->A000796(i+j),range(0,3)),10),from(1)))",
          "filter(x->isprime(x),map(i->value(map(j->A000796(i+j),range(0,3)),10),from(1)))"]),
        ("Prime numbers ending in the prime number 13.",
         ["filter(p->p%100=13,map(k->A000040(k),from(1)))"]),
        ("Prime numbers containing the string 123.",
         ["filter(p->matches(digits(p,10),[1,2,3])>0,map(k->A000040(k),from(1)))"]),
        ("Primes with integer arithmetic mean of digits = 2 in base 10.",
         ["filter(p->let(x,digits(p,10),sum(x)=2*len(x)),map(k->A000040(k),from(1)))"]),
    ]:
        assert [text for _, text in prime_digits.suggestions(name)] == expected, name


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all passed")
