"""Makes the lines of web/data/tables for searches for numbers with a property, from OEIS entries.

usage: python scripts/number_searches.py path/to/oeisdata path/to/seqcalc path/to/check_native NS-1 [output folder]

It does the same as primes.py, for a batch of NS, NS for the whole family, or a list such as A000068,A001494. See there.
oeis_numbers.py turns the name and the programs of an entry into searches in the language of src/native/number_table.cpp, and
BY_HAND has those for entries that it can't read.

Output, split by thousands of A-numbers, in web/data/tables if no other folder is given:
  001.csv  sequence,offset,kind,status,coefficients,first_terms,formula
           A001494,1,number,,,,numbers 1; if A000010(k)=A000010(k+2)
"""

import factors_by_hand
import oeis_numbers
import search_tables

# Names that don't say how to search, or not in a way that oeis_numbers.py can read. {A-number: search}
BY_HAND = {
    379: "numbers 1; if sumprimes(k,digitsum(e,2))%2=0",
    415: "sums 2 any 1 - 1 n^2; if A010052(k)=0",
    419: "sums 3 any 1 - 1 n^2; if A010052(k)=0; nosums 2 any 1 - 1 n^2",
    # Fermat and Jacobi: n^2 is the sum of two squares above 0 if a prime 1 mod 4 divides n
    548: "numbers 1; if prodprimes(k,p%4<>1); give k^2",
    549: "sums 2 any 1 - 0 n^2; if k>0; nosums 3 any 1 - 1 n^2",
    797: "numbers 0; nosums 4 any 1 - 0 n*(n+1)*(n+2)/6; last 241",
    977: "numbers 1; if A001221(k)>2",
    1074: "numbers 1; if prodprimes(k,or(p%3=1,e%3<>1))",
    1101: "numbers 1; prime k/digitsum(k,10)",
    1235: "sums 2 any 2 - 1 n^3",
    1245: "sums 4 any 2 - 0 n^3",
    1284: "numbers 1; if sumdiv(j,k,and(j*j<k,2*j*j>k))",
    1633: "numbers 0; if A055642(k)%2=1",
    1637: "numbers 0; if A055642(k)%2=0",
    1682: "numbers 0; if if(k=0,1,floor((k+2)*log(3)/log(10))=floor(k*log(3)/log(10)))",
    1742: "digits 10 1 2 3 5 7",
    1743: "digits 10 0 6 8 9",
    1744: "digits 10 0 4 6 8 9",
    1745: "anydigit 10 0 4 6 8 9",
    1944: "sums 4 distinct 1 - 0 n^2",
    1974: "sums 3 distinct 1 - 0 n^2",
    1983: "sums 2 distinct 1 - 0 n^2",
    1995: "sums 5 distinct 1 - 0 n^2",
    # The programs in the entry also accept the digits 0000, first for k = 5000^2 + 1
    73585: "numbers 1; if floor(sqrt(k*10^8))%10000>0; if floor(sqrt(k*10^8))%10000%1111=0",
}


if __name__ == "__main__":
    search_tables.main(__doc__, search_tables.Kind("number", "number-search", "NS", BY_HAND | factors_by_hand.SEARCHES, oeis_numbers.searches_in_entry))
