# Least and largest (VS)

## Commands

The table of least and largest numbers, such as the least prime power >= n or the least k with exactly n divisors, for
one batch, a list, or `VS` for the whole family. VS-1 takes 10 seconds. `src/native/value_table.cpp` explains how a
search is written:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata VS-1
python scripts/values.py path\to\oeisdata build\native\seqcalc build\native\check_native VS-1    # writes web/data/tables/. A folder at the end makes it a trial
```

## Notes

- **VS-1: 56 of the 99 are native.** A003418 was already there. Of the 55 new ones, 34 are a line of text in the table
  (3.1 KB), and 21 have an algorithm of their own in `value_sequences.cpp`. All published terms match, except for two in the
  b-file of A003102, which are wrong (D39).
- **A search says where k goes, the conditions on k, and sometimes a formula for the term,** such as
  `least prime k >= 3; prime 2*n-k` for A002373. The top of `src/native/value_table.cpp` has the whole language:

  | Search | In VS-1 | Such as |
  |---|---|---|
  | `least k >= x` | 4 | A000015 the least prime power >= n, A001918 the least primitive root of prime(n) |
  | `least prime k >= x`, `greatest prime k <= x` | 2 | A002373 and A002374, the least and largest prime p where 2n - p is prime |
  | `first f from x` | 1 | A000437, the least k with A000164(k) = n |
  | `primes; ...` from the table of PS, with a formula for the term | 4 | A002334, the x in prime(n) = x^2 - 2 y^2 |
  | a formula (kind `formula`), also with earlier terms | 23 | A003558 to A003567, the suborder of b mod b n + 1, from `least(...)`, and A002938 the distance from n^3 to the nearest square |

  `first` goes through k once and gives all terms up to n. The others search for each n alone, as far as n = 100,000.
- **`formulas.cpp` has two new functions for these:** `powmod(x,e,m)` and `issquare(x)`. `order(x,m)` came with FF: it is an
  error when x and m have a common factor, so a search where that can happen needs `if(gcd(x,m)=1,...)` around it. `pow_mod` and `order_of` moved to `tools.hpp`, as `digit_tools` and `prime_table`
  had one each.
- **`scripts/oeis_values.py` reads the names,** and `values.py` writes the first search that gives every published term.
  In VS-1, it reads none of the names that pass: all 34 rows are in `BY_HAND`
  in `values.py`, with the part of the entry they come from where that isn't the name. It takes 10 seconds. Of the 17,212 names in the family, it reads 373 so far: 171 are a `first`,
  130 a search over primes and 72 another `least`. P9.11.2 and later need more kinds of names.
- **A002123: its name and its terms have different signs.** The terms are a(n) = n [n is prime] - sum a(n - p) over the
  odd primes p < n, as in its program, and that is what the row has.
- **The 21 in C++,** each with the source of its method:

  | Sequence | Method |
  |---|---|
  | A000446, A000448 least numbers that are sums of 2 squares in exactly or at least n ways | Jacobi's formula for the number of ways, and the least product of primes 1 mod 4 with those exponents |
  | A000451 least number that is a sum of 3 squares in at least n ways | counts the ways for all numbers up to a bound |
  | A000927 h- of Q(ζ_p) | Kummer's formula: the product of the B(1, χ) over the odd χ is a resultant, which comes from its values modulo primes near 2^62 |
  | A001000 the least m with fractions k/m between the Farey fractions of order n | Aidagulov: only 0, 1/n, ..., 1/2 and 1 have to be separated |
  | A001172 the least even number that is a sum of 2 odd primes in exactly n ways | one convolution (NTT) for all even numbers up to a bound |
  | A001275, A001276 where the product of p/(p - 1) from prime(n) on goes above 2 | sums of logarithms in long doubles, and an exact product where that is within 10^-10 of log 2 |
  | A001857, A002859 Ulam's sequences from 2, 3 and from 1, 3 | the number of ways for each sum, up to 2 |
  | A002053 where Liouville's sum is -n for the first time | a sieve in blocks |
  | A002181, A002192 the least k with phi(k) or sigma(k) equal to the n-th value | a sieve up to 7 times the largest value for phi, as k/phi(k) < 7 below 43# |
  | A002314 the least square root of -1 mod the n-th prime that is 1 mod 4 | c^((p - 1)/4) for a c that isn't a square |
  | A002376, A002377 the least number of positive cubes or 4th powers that add up to n | dynamic programming |
  | A002387 the least k with H(k) > n | Euler-Maclaurin with a bound for the rest, in exact intervals, and H(k) exactly up to k = 1000 |
  | A002491 Tchoukaillon solitaire | the definition |
  | A002828 the least number of squares that add up to n | Legendre's three-square theorem, for every 64-bit n |
  | A003066 problimes | the product as an exact fraction |
  | A003102 the largest number divisible by all numbers below its n-th root | for each r, the largest multiple of lcm(1, ..., r) up to (r + 1)^n, and Nair's bound lcm(1, ..., r) >= 2^r to stop |

- **The b-file of A003102 is wrong at n = 41 and 48 (D39),** so it is in `tools/wrong_bfiles.csv`. For n = 41, both our
  value and the b-file's are multiples of lcm(1, ..., 226) between 226^41 and 227^41, so both are divisible by all numbers
  below their 41st root. Ours is larger, 3951798133603564202990... against 3602643278425739253328... n = 48 is similar, with
  r = 268 for ours and 267 for the b-file's. A separate Python program that tries every r up to 1,499 gives our terms.
- **Second methods** in `tests/test_value_sequences.cpp`, further than the published terms where they can be: counts of
  the ways one by one up to 10^13 for A000446 and A000448, Kummer's criterion (p divides h- exactly when p is irregular)
  up to prime(125) = 691 for A000927, complex characters for small p, the theorems of Wieferich, Kempner and
  Balasubramanian-Deshouillers-Dress (only 23 and 239 need 9 cubes, and only 79, ..., 559 need 19 4th powers) up to
  10^6, Gyorgy's formula for A002491, the brute force over the Farey fractions for A001000, and the definitions for the
  others.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000173, A003416 | searches for cycles of sociable and unitary sociable numbers, too slow for the b-files |
  | A000229, A001986, A001992, A002223, A002224 | pseudosquares and the like: the b-files go to 10^13 and further |
  | A001988, A001990 | no b-file. A sweep to 10^10 might give the entries, later |
  | A000954 | only a conjecture says that these are the largest |
  | A001166, A001167, A001502, A001503, A002810 | about English names of numbers |
  | A001578, A002184, A002185, A002582 to A002592, A003020, A003021, A003060, A003260 | need the factors of huge numbers |
  | A001632 | the b-file goes to gaps near 8 * 10^16 |
  | A002146 to A002149 | class numbers of fields up to 9 * 10^8 |
  | A002964 | Roman numerals: the b-file goes past 3999, with symbols that aren't standard |
  | A002998 | a search that is too slow for the b-file |
  | A003032, A003033 | Størmer's problem |
  | A003321 | perfect digital invariants with up to 105 digits |
