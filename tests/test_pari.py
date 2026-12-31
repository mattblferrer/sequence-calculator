"""Tests how oeis_pari.py reads formulas from the PARI programs of OEIS entries, and how they get into the tables.

usage: python test_pari.py path/to/fit_formula path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
from formulas import all_kinds, rows_for  # noqa: E402
from oeis_pari import suggestions  # noqa: E402
from recurrences import write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formulas.longer_list = lambda *_: None


def entry(program, terms="1,2,3,4,5,6", offset=1):
    lines = [f"%S A999999 {terms}", "%N A999999 A test.", f"%O A999999 {offset},2"]
    program = program.split("\n")
    return "\n".join([*lines, f"%o A999999 (PARI) {program[0]}", *(f"%o A999999 {line}" for line in program[1:])])


def found(program, native=(), **others):
    return suggestions(entry(program, **others), 999999, set(native).__contains__)


def check(program, *expected, **others):
    assert found(program, **others) == list(expected), (program, found(program, **others))


# ---- reading ----


def test_tables_of_factors():
    check("a(n) = my(f = factor(n)); sum(i = 1, #f~, f[i, 1] * f[i, 2]);", "sumprimes(n,p*e)")
    check("a(n) = {my(f=factor(n)); prod(k=1, #f~, f[k, 2] + 1)}", "prodprimes(n,e+1)")
    check("a(n) = my(f=factor(n)~); sum(i=1, length(f), f[2,i]^2)", "sumprimes(n,e^2)")
    check("a(n) = vecmax(factor(n)[, 2]);", "maxprimes(n,e)")
    check("a(n) = factor(n)[1, 1]", "minprimes(n,p)")
    check("a(n) = gcd(factor(n)[, 2])", "gcdprimes(n,e)")
    check("a(n) = my(f = factor(n)[, 1]); #select(x -> x % 4 == 1, f);", "sumprimes(n,if(p%4=1,1,0))")
    check("a(n) = norml2(factor(n)[, 1])", "sumprimes(n,p^2)")
    check("A999999(n) = { my(f = factor(n)); for (i=1, #f~, f[i, 1] = primepi(f[i, 1])); factorback(f); };",
          "prodprimes(n,A000720(p)^e)")


def test_loops():
    check("a(n) = my(f=factor(n), s=0); for(i=1, #f~, if(f[i,2] == 1, s += f[i,1])); s", "sumprimes(n,if(e=1,p,0))")
    check("a(n) = my(m=1); fordiv(n, d, if(isprime(d+1), m *= d+1)); m", "proddiv(k,n,if(isprime(k+1),k+1,1))")
    check("a(n) = for(k=1, oo, if(isprime(k*n+1), return(k)))", "least(k=1,isprime(k*n+1))")
    # a value that only one round needs, although its name comes from outside
    check("a(n) = my(s=0, p); fordiv(n, d, p = d+1; s += p*d); s", "sumdiv(k,n,(k+1)*k)")
    # a flag
    check("a(n) = my(e = factor(n)[, 2], is = 1); for(i = 1, #e, if(e[i] > 2, is = 0; break)); is", "if(sumprimes(n,e>2)>0,0,1)")


def test_lists():
    check("isok(k) = bigomega(k) == 2;", "nth(k=1,n,A001222(k)=2)", terms="1,4,6")
    # one that starts later than the program does also gets a list from its first term on
    check("isok(k) = omega(k) == 2;", "nth(k=1,n,A001221(k)=2)", "nth(k=6,n,A001221(k)=2)", terms="6,10,12")
    check("isok(k) = k % 2;", "nth(k=1,n+1,k%2)", offset=0)
    check('for(n=1, 100, if(n % 3 == 1, print1(n^2, ", ")))', "nth(k=1,n,k%3=1)^2")
    check('forprime(p=2, 100, if(p % 4 == 1, print1(p, ", ")))', "nth(k=2,n,and(isprime(k),k%4=1))")
    check('forstep(n=1, 99, 2, if(isprime(n+2), print1(n, ", ")))', "nth(k=1,n,and((k-1)%2=0,isprime(k+2)))")
    check('lista(nn) = {my(s = 0); for(k = 1, nn, s += k^2; print1(s, ", "));}', "sum(k=1,n,k^2)")
    check('for(n=1, 100, if(isprime(n), next); print1(n, ", "))', "nth(k=1,n,not(isprime(k)))")


def test_other_sequences():
    program = "A000593(n) = sumdiv(n, d, (d%2)*d);\na(n) = A000593(n)^2;"
    check(program, "A000593(n)^2", native=[593])
    check(program, "sumdiv(k,n,k%2*k)^2")  # its definition, as it isn't native
    check("a(n) = omega(n) + bigomega(n^2)", "A001221(n)+sumprimes(n^2,e)", native=[1221, 1222])


def test_square_roots():
    """k <= sqrt(n) is exact as k^2 <= n"""
    check("a(n) = sumdiv(n, d, d <= sqrt(n))", "sumdiv(k,n,k^2<=n)")
    check("a(n) = sumdiv(n, d, sqrt(n/2) < d)", "sumdiv(k,n,n/2<k^2)")


def test_orders_and_remainders():
    check("a(n) = znorder(Mod(2, 2*n+1))", "order(2,2*n+1)")
    check("a(n) = if(gcd(n,10)==1, znorder(Mod(10,n)), 0)", "if(gcd(n,10)=1,order(10,n),0)")
    check("a(n) = lift(Mod(2,n)^n)", "2^n%n")
    check("a(n) = lcm(znstar(n)[2])", "A002322(n)", native=[2322])


def test_totients():
    """invphi(n) is the list of all k with phi(k) = n"""
    check("a(n) = #invphi(n)", "sumtotient(k,n,1)")
    check("a(n) = vecmax(invphi(n))", "maxtotient(k,n,k)")
    check("a(n) = istotient(n)", "sumtotient(k,n,1)>0")


def test_gcds_and_lcms():
    check("a(n) = lcm(vector(n, k, k^2+1))", "lcmof(k=1,n,k^2+1)")
    check("a(n) = my(g=0); for(k=1, n, g = gcd(g, k^2-1)); g", "gcdof(k=1,n,k^2-1)")
    check("a(n) = lcm(apply(x->x+1, divisors(n)))", "lcmdiv(k,n,k+1)")


def test_searches():
    check("a(n) = my(k=1); while(gcd(k,n) > 1, k++); k", "least(k=1,gcd(k,n)<=1)")
    check("a(n) = my(k=0); until(eulerphi(k)%n==0, k++); k", "least(k=1,A000010(k)%n=0)", native=[10])


def test_left_out():
    """What it can't read has to give nothing, rather than something else"""
    for program in ("a(n) = my(s = 0, t = 1); for(k = 1, n, s += t; t = 2*k); s",  # t is from the round before
                    "a(n) = my(k = 1); while(k < n, k *= 2); k",
                    "a(n) = my(s = 0); for(k = 1, n, if(k^2 > n, break); s += k); s",
                    "a(n) = my(s = 1); for(k = 1, n, s += k; s *= 2); s",
                    "a(n) = my(s=0); while(n > 1, s += n; n = eulerphi(n)); s",
                    "a(n) = f(n) + 1",
                    "a(n) = system(\"ls\")",
                    "f(n) = f(n-1) + 1\na(n) = f(n)"):
        check(program)


# ---- to a table ----


def factors(n):
    found = {}
    for p in range(2, n + 1):
        while n % p == 0:
            found[p] = found.get(p, 0) + 1
            n //= p
    return found


def test_script():
    """From programs to rows, and to the calculator."""
    values = [prod(p + e for p, e in factors(n).items()) for n in range(1, 201)]
    cubefull = [n for n in range(2, 5000) if min(factors(n).values()) > 2]
    entries = [(999991, entry("a(n) = my(f=factor(n)); prod(i=1, #f~, f[i,1] + f[i,2])", ",".join(map(str, values[:40])))),
               (999992, entry("isok(k) = vecmin(factor(k)[,2]) > 2;", ",".join(map(str, cubefull[:12])))),
               (999993, entry("a(n) = my(f=factor(n)); sum(i=1, #f~, f[i,1] + f[i,2])", ",".join(map(str, values[:40]))))]
    lines, left_out = rows_for(sys.argv[1], entries, all_kinds)
    assert [id for id, _ in lines] == [999991, 999992] and list(left_out) == [999993], (lines, left_out)
    slow = min(formulas.TOO_SLOW_TO_CHECK)
    assert rows_for(sys.argv[1], [(slow, entries[0][1])], all_kinds) == ([], {slow: "takes too long to check"})
    with tempfile.TemporaryDirectory() as name:
        write_table(Path(name) / "tables", lines, stays=lambda row: True)
        for id, n, expected in (("A999991", 200, values[199]), ("A999992", 20, cubefull[19])):
            result = subprocess.run([sys.argv[2], id, str(n), "--data", name], capture_output=True, text=True)
            assert result.stdout.strip() == str(expected), (id, result)


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("PARI tests passed")


if __name__ == "__main__":
    main()
