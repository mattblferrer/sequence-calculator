# Numbers with a property (NS)

## Commands

The table of searches for numbers with a property, such as phi(k) = phi(k + 2), works like that of PS, see `PS.md`. NS-1
takes half a minute. `src/native/number_table.cpp` explains how these are written:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata NS-1
python scripts/number_searches.py path\to\oeisdata build\native\seqcalc build\native\check_native NS-1    # writes web/data/tables/. A folder at the end makes it a trial
```

With `NS` in place of `NS-1`, it does the whole family. That takes almost 6 hours with 4 cores, and goes on where it stopped,
unless `fit_search` was built from other code. The searches come from the names, and from the PARI and Mathematica
programs in the entries, which are never run.

## Notes

- **NS-1: 80 of the 98 are native.** 5 were already there. Of the 75 new ones, 42 are a line of text in the table
  (`kind = "number"`, 2.4 KB), 17 are formulas in `formula_table.cpp`, and 16 have an algorithm of their own, in
  `number_sequences.cpp` and `square_sums.cpp`. All published terms match.
- **A search is a source, conditions, and sometimes a formula for the term,** as for primes, such as
  `sums 2 any 1 - 0 n^2; if k>0; nosums 3 any 1 - 1 n^2`. The top of `src/native/number_table.cpp` has the whole language:

  | Source | In NS-1 | Such as |
  |---|---|---|
  | `numbers` | 24 | A001494, phi(k) = phi(k + 2) |
  | `sums` | 14 | A001235, the taxicab numbers |
  | `digits`, `anydigit` | 4 | A001742, only the digits 1, 2, 3, 5 and 7 |

  `values`, for numbers of a form such as n^2, isn't used yet. The conditions are `if`, `prime`, `composite`, `sums`,
  `nosums` and `spelled`. This is a different kind than `prime`, because those searches go through primes one at a time, with
  numbers of any size. Here, k has at most 64 bits, but the formulas in `prime` can give larger numbers.
- **Numbers are tested in blocks of up to 32,768.** `column_formulas.cpp` calculates a formula for a whole block. It sieves the
  block once for all functions of prime factors in it, also of a k + b. phi(k) = phi(k + 2) takes about 25 ns for each k,
  instead of 1 microsecond, up to about 10^9. A value that doesn't fit in 64 bits, or an unknown function, goes to
  `formulas.cpp`, only for that number. Large primes are tested last, and only until there are enough terms.
- **Sums of squares, cubes and other terms** are in `sums_of_terms.cpp`. It goes through all sums in a window if they are
  rare, and counts the ways as for giving change if they are common. It takes 1.4 seconds for the 30,000 taxicab numbers of the
  b-file, up to 5.2 * 10^11.
- **`scripts/oeis_numbers.py` reads the names,** and `number_searches.py` writes the first search that gives every published term.
  Both kinds of searches share `search_tables.py` and `fit_search`. The names of 19 of the 42 can be read. The others are in
  `BY_HAND`, 5 of them with another form of the definition that has a test of its own: A000379, A000548, A001074, A001284 and
  A001682.
- **The pass over the family (P9.6.4): 7,908 of the 35,132 sequences that aren't compiled in are a line in the table** (650 KB),
  7,866 of them new since NS-1. 7,053 go through all numbers, 666 through sums, 173 through values such as n^2, and 16 through
  numbers with some digits. 173 are Unproven, because their primes get too large. P9.6.4 is about sigma, phi, tau and
  prime factors, but the programs also say what many others are, so P9.6.11 to P9.6.16 have less left.
- **What is read:** `oeis_numbers.py` reads names, also with "is squarefree", "has exactly 3 prime factors", "divides" and the
  names of functions. `oeis_pari.py` reads PARI programs, and `oeis_conditions.py` Mathematica ones, such as
  `Select[Range[100], EulerPhi[#] == EulerPhi[# + 2] &]`. `oeis_mathematica.py`, from P9.5.6, reads formulas for a(n) from such
  programs, not conditions, and has a parser of its own. The two could share one.
- **Programs can be wrong beyond the published terms,** which no comparison notices. So these aren't used: programs with a sum
  or product up to a fixed number, which only works for the first terms, and conditions without k. A few hundred searches
  were compared with their names by hand, first those with the fewest terms. One was wrong: the programs of A073585 also
  accept the digits 0000, from k = 5000^2 + 1 on, so its search is in `BY_HAND`.
- **What the pass left out:**

  | Sequences | Why |
  |---|---|
  | about 23,300 | neither the name nor a program can be read |
  | 2,629 | too much work, mostly because the terms get large |
  | about 490 | the search gives other terms. Those looked at were records, or programs for something else |
  | about 770 | a formula fails, such as with a term below the offset of another sequence, a number that is too large to factor, or a real number that needs floor |
  | 13 | the formula can't be read: `A000203k*k` and `-(+1)`, which are bugs of the reader (7), or a function that isn't there |

  Not read yet: records ("f(k) > f(m) for all m < k", about 160 names), Heinz numbers (P9.6.17), and remainders of 2^k and
  other large powers (P9.6.16).
- **4,753 have a smaller largest n** than such a search has by default. The median is 70,000, and 169 stay below 100.
- **How far they go:** as for primes, up to 5 * 10^9 units of work, about 5 seconds. That is n = 1,000,000 or more for most of
  NS-1.
- **Algorithms of their own:**
  - **A001032 and A001033,** where k consecutive squares can add up to a square: this is a generalized Pell equation for each
    k. The smallest solution can have thousands of digits, but whether there is one only depends on cycles of quadratic forms.
    Both match their b-files up to k = 250,000. The direct test can only find runs that start early.
  - **A000350,** where F(k) ends with k: the residues mod 3 * 10^d come from those mod 3 * 10^(d-1), so it gets to 6 * 10^16.
  - **A000696,** de Bruijn's good pairs (1, k). The entry says that every number has to be M s - N t in exactly one way,
    but its terms only fit with 2N in place of N, so s - 2k t.
  - **A002311,** tetrahedral numbers that are the sum of two others: it solves a quadratic equation for each divisor of
    z^3 - z. The b-file goes to k = 990,298.
  - **A002263,** primes 25 * 4^k + 1: the primes 2 and 5 of 25 * 4^k give a proof. All 25 terms take 7 seconds.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A002150 to A002159, ranks of elliptic curves | see P9.6.18 |
  | A001985, A001987, A001989 class numbers | of the terms of A002223, A001986 and A001988, which aren't native, and get large |
  | A001103, A001104 k divided by the product of its digits | the b-files go to 10^12 and 1.7 * 10^19. That needs a search by the product, see P9.6.13 |
  | A001229 phi(sigma(k)) = k | the entry goes to 6.7 * 10^11 |
  | A001274 phi(k) = phi(k + 1) | the b-file goes to 10^15. The search itself works |
  | A001549 about Gilbreath's conjecture | the entry goes to 5 * 10^13 |
