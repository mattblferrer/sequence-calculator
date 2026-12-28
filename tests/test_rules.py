"""Tests how rules in words get from OEIS entries into the tables: oeis_rules.py reads them, and formulas.py writes the
rows of RC.

usage: python test_rules.py path/to/fit_formula path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
from formulas import rows_for  # noqa: E402
from oeis_rules import suggestions  # noqa: E402
from recurrences import write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formulas.longer_list = lambda *_: None


def entry(name, offset=1, terms="0"):
    return f"%S A999999 {terms}\n%N A999999 {name}\n%O A999999 {offset},1\n"


READ = {
    # cases
    "a(1) = 7; a(n) = a(n-1)/2 if a(n-1) is even, otherwise a(n) = 3*a(n-1)+1.":
        "if(a(n-1)%2=0,a(n-1)/2,3*a(n-1)+1)",
    "a(n+1) = a(n)+n if n is prime, else a(n)-1.": "if(isprime(n-1),a(n-1)+(n-1),a(n-1)-1)",
    "a(n) = a(n-1)-n if that number is positive and not already in the sequence, otherwise a(n) = a(n-1)+n.":
        "if(and(a(n-1)-n>0,not(used(a(n-1)-n))),a(n-1)-n,a(n-1)+n)",
    "a(n) = floor(a(n-1)/2) if this is not among 0, a(1), ..., a(n-1), otherwise a(n) = 5*n.":
        "if(not(used(floor(a(n-1)/2))),floor(a(n-1)/2),5*n)",
    "a(1)=1; if n is even, a(n) = 2*a(n/2), if n is odd, a(n) = a(n-1)+1.": "if(n%2=0,2*a(n/2),a(n-1)+1)",
    # with a third case that the entry doesn't mention, it is an error and not a wrong term
    "a(1)=1; a(n) = a(n-1)*n if n is prime, a(n) = a(n-1)+n if n is composite.":
        "if(isprime(n),a(n-1)*n,if(and(n>1,not(isprime(n))),a(n-1)+n,1/0))",
    "a(n)=7*a(n/2) for n=2,4,6,..., a(n)=6*a((n-1)/2)+1 for n=3,5,7,....": "if(n%2=0,7*a(n/2),6*a(n/2-1/2)+1)",
    "a(n) = 9*a(n/2) for even n >= 2, and a(n) = a((n-1)/2) + n for odd n >= 3.": "if(n%2=0,9*a(n/2),a(n/2-1/2)+n)",
    "a(2*n) = 3*a(n), a(2*n+1) = a(n)+1.": "3*a(n/2)|a((n-1)/2)+1",
    "a(n) = if n<16 then n else a(floor(n/16)) XOR (n mod 16).": "if(n<16,n,xor(a(floor(n/16)),n%16))",
    # searches
    "a(1) = 1; for n>1, a(n) = smallest number not already used such that a(n) and a(n-1) are coprime.":
        "least(k=1,and(not(used(k)),gcd(k,a(n-1))=1))",
    "a(n) = least prime p > a(n-1) such that p - a(n-1) is a square, with a(1) = 2.":
        "least(k=a(n-1)+1,and(isprime(k),floor(sqrt(k-a(n-1)))^2=k-a(n-1)))",
    "a(n) = smallest number > a(n-1) such that a(1) + a(2) + ... + a(n) is a prime.":
        "least(k=a(n-1)+1,isprime(sum(j=1,n-1,a(j))+k))",
    "a(n) = the smallest integer > a(n-1) that is coprime to every previous term.":
        "least(k=a(n-1)+1,sum(j=1,n-1,not(gcd(k,a(j))=1))=0)",
    "a(n) = least positive integer > a(n-1) and not a(i)*a(j)-1 for 1<=i<j<=n, with initial terms 3,4.":
        "least(k=a(n-1)+1,not(ways(k,j<m,a(j)*a(m)-1)>0))",
    "a(n) = the n-th integer from among those positive integers which are coprime to a(n-1).":
        "nth(k=1,n,gcd(k,a(n-1))=1)",
    "a(n) = smallest number not yet in the sequence such that a(n) == a(n-1) (mod n).":
        "least(k=1,and(not(used(k)),(k-a(n-1))%n=0))",
    "a(n) = largest squarefree number dividing n*a(n-1).":
        "greatest(k=n*a(n-1),and(A008683(k)<>0,(n*a(n-1))%k=0))",
    # counts of earlier terms
    "a(1)=0; a(n+1) = number of times a(n) has appeared so far.": "count(a(n-1))",
    "a(1)=1. a(n) = number of earlier terms that are coprime to n.": "sum(k=1,n-1,(gcd(a(k),n)=1))",
    "a(n) = number of k with 1 <= k <= n-1 such that a(k) = a(n-k).": "sum(k=1,n-1,and(and(1<=k,k<=n-1),a(k)=a(n-k)))",
    "a(1)=1; a(n) = a(n-1) + max{ a(k)*a(n-k) | 1 <= k <= n/2 }.": "a(n-1)+maxof(k=1,floor(n/2),a(k)*a(n-k))",
    # sums
    "a(n) = a(1)*a(n-1) + a(2)*a(n-2) + ... + a(n-1)*a(1).": "sum(k=0,n-2,a(1+k)*a(n-1-k))",
    "a(n) = 2*a(floor(n/2)) + 3*a(floor(n/3)) + ... + n*a(floor(n/n)).": "sum(k=0,n-2,(2+k)*a(floor(n/(2+k))))",
    "a(1) = 1; a(n) = Sum_{d|n, d<n} a(d)^2.": "sumdiv(k,n,if(k<n,a(k)^2,0))",
    "a(n+1) = sum{k=1 to n} k*a(k).": "sum(k=1,n-1,k*a(k))",
    # digits
    "a(n) = a(n-1) + sum of digits of a(n-1).": "a(n-1)+digitsum(a(n-1),10)",
    "a(n+1) = a(n) + sum of digits in base 7 representation of a(n).": "a(n-1)+digitsum(a(n-1),7)",
    "a(n+1) = a(n) converted to base 7 from base 3 (written in base 10).": "rebase(a(n-1),3,7)",
    "a(n) = concatenation of a(n-1) and n.": "concat(a(n-1),n)",
    "a(n) = the reversal of a(n-1)+4.": "A004086(a(n-1)+4)",
    # what names mean
    "Solution of the complementary equation a(n) = a(n-1) + b(n-2), where a(0) = 1, b(0) = 2, b(1) = 3.":
        "a(n-1)+complement(n-2+1)",
    "a(n) = a(n-1) + a(m) for n >= 4, where m = n - 1 - 2^p and p is the unique integer such that "
    "2^p < n - 1 <= 2^(p+1), starting with a(1) = a(2) = a(3) = 1.": "a(n-1)+a(n-1-2^A000523(n-2))",
    "a(n+1) = sum(a(p)*a(n-p)+k,p=0..n)+l for n>=1, with here a(0)=1, a(1)=1, k=1 and l=-2.":
        "sum(k=0,n-1,a(k)*a(n-1-k)+1)+(-2)",
    "a(n) = a(n-1) + p, where p is the least prime that divides a(n-1).": "a(n-1)+A020639(a(n-1))",
    "a(1)=2; a(n) = a(n-1) + psi(n), where psi is the Dedekind psi function (A001615).": "a(n-1)+A001615(n)",
}
# Only a part of these can be read, or they have only one of several cases. Without the rest, a rule would give wrong terms.
NOT_READ = [
    "a(n) = smallest number > a(n-1) such that the product of a(1) to a(n) has more digits than before.",
    "a(n) = a(n-1) + 1 if a(n-1) is even.",
    "If a(n-1) is a lucky number, then a(n) = 7*n+a(n-1), otherwise a(n) = a(n-1)-1.",
    "a(n) = a(n-1)+2 if n is evil, a(n) = a(n-1)+3 otherwise.",
    "Conjecture: a(n) = a(n-1)-1 if n is prime, otherwise a(n) = n.",
]


def test_reading():
    for name, expected in READ.items():
        read = suggestions(entry(name))
        assert expected in read, (name, read)
    for name in NOT_READ:
        read = suggestions(entry(name))
        assert not read, (name, read)


def test_script():
    """From the entries to a table, and to the calculator, compared with a direct calculation that goes further."""
    collatz, recaman, coprime = [7], [0], [1]
    for n in range(1, 200):
        collatz.append(collatz[-1] // 2 if collatz[-1] % 2 == 0 else 3 * collatz[-1] + 1)
        down = recaman[-1] - n
        recaman.append(down if down > 0 and down not in recaman else recaman[-1] + n)
        coprime.append(next(k for k in range(1, 1000) if k not in coprime and gcd(k, coprime[-1]) == 1))
    samples = {
        999991: ("a(1) = 7; a(n) = a(n-1)/2 if a(n-1) is even, otherwise a(n) = 3*a(n-1)+1.", 1, collatz),
        999992: ("a(0) = 0; for n > 0, a(n) = a(n-1)-n if positive and not already in the sequence, otherwise "
                 "a(n) = a(n-1)+n.", 0, recaman),
        999993: ("a(1) = 1; a(n) = smallest number not already used which is coprime to a(n-1).", 1, coprime),
    }
    entries = [(id, entry(name, offset, ",".join(map(str, terms[:40])))) for id, (name, offset, terms) in samples.items()]
    lines, left_out = rows_for(sys.argv[1], entries, recurrences=True)
    assert [id for id, _ in lines] == list(samples) and not left_out, left_out
    with tempfile.TemporaryDirectory() as name:
        write_table(Path(name) / "tables", lines, stays=lambda row: True)
        for id, (_, offset, terms) in samples.items():
            result = subprocess.run([sys.argv[2], f"A{id}", str(offset + 199), "--data", name], capture_output=True, text=True)
            assert result.stdout.strip() == str(terms[199]), (id, result)


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("rule tests passed")


if __name__ == "__main__":
    main()
