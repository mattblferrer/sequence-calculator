"""Makes the lines of web/data/tables for searches for primes, from OEIS entries.

usage: python scripts/primes.py path/to/oeisdata path/to/seqcalc path/to/check_native PS-1 [output folder]

It reads the entries of one batch from the current commit of a local clone, or of PS for the whole family, or of a list such
as A000353,A001122. Sequences that are in the C++ code are left out. oeis_primes.py and prime_forms.py turn a name into one or
more searches in the language of src/native/prime_table.cpp, prime_programs.py reads the programs of an entry, which are never
run, and BY_HAND has the searches that neither gives.

The program fit_search, from the same build as seqcalc, takes the first one that gives all known terms, so run
fetch_bfiles.py for the batch first. It also looks for the largest n that is practical, and writes it at the end, as
in "last 20000", if it is less than usual for such a search. Primes above 3.3 * 10^24 need a proof, which takes time.
If the known terms take too much work with proofs, but not without, the status is "unproven". At last, check_native
compares every published term. Lines of other sequences stay as they are.

If a run of the whole family is interrupted, the same command goes on where it stopped, as for power series. Searches in
other sequences, such as "terms A002113", need those to be native, in C++ or in web/data/tables.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  000.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A000353,1,prime,,,,primes; mod 40 7 19 23; prime (p-1)/2
"""

import re

import oeis_primes
import prime_forms
import prime_programs
import search_tables
from import_oeis import read_entry

# Names that don't say how to search, or not in a way that oeis_primes.py can read. {A-number: search}
BY_HAND = {
    57: "primes; symbol 5 -1; rank 1 -1 1",  # the entry: the first m with p | F(m) is p + 1
    2036: "primes; give round(p/log(p))",
    2313: "primes; mod 4 1 2",
    2383: "values 1 k^2+k+1",
    2385: "terms A002113",
    2407: "values 1 3*k^2+3*k+1",
    2515: "primes; mod 4 3; prime 2*p+1",
    2646: "form pos 2 1 0 0 0 1",
    2647: "form pos 1 1 0 -1 0 1",  # (x^6 + y^6) / (x^2 + y^2)
    2649: "form pos 1 1 1 1 1 1",  # (x^5 - y^5) / (x - y)
    2650: "form pos 1 1 -1 1 -1 1",  # (x^5 + y^5) / (x + y)
    4087: "primes; give A004086(p)",
    4139: "primes; mod 10 1 3 7 9",
    59287: "primes; power 8 2; nopower 16 2",  # composite numbers, such as 25761, can pass the PARI program
    89194: "primes; if maxprimes(p-1,e)<3; if maxprimes(p+1,e)<3",
}


def searches(text, id, native):
    """All searches for an entry in the OEIS format, those from its name first"""
    name = read_entry(text)["name"]
    found = [*oeis_primes.searches(name), *prime_forms.searches(name), *prime_programs.searches(text, id, native)]
    return [search for search in dict.fromkeys(found) if all(native(int(other)) for other in re.findall(r"A(\d{6})[(@]", search))]


if __name__ == "__main__":
    search_tables.main(__doc__, search_tables.Kind("prime", "prime-search", "PS", BY_HAND, searches))
