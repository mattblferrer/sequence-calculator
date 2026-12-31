# Primes with a property (PS)

## Commands

The table of searches for primes, such as the primes p where 2p + 1 is also prime, for one batch, a list, or `PS` for
the whole family. It uses `fit_search` from the same folder as `seqcalc`. If a run of the family is interrupted, the
same command goes on where it stopped, as for power series. `src/native/prime_table.cpp` explains how a search is
written:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata PS-1
python scripts/primes.py path\to\oeisdata build\native\seqcalc build\native\check_native PS-1    # writes web/data/tables/. A folder at the end makes it a trial
```

## Notes

- **PS-1: 94 of the 100 are native.** 10 were already there. Of the 84 new ones, 64 are a line of text in the table
  (`kind = "prime"`, 2.4 KB), and 20 have an algorithm of their own in `prime_sequences.cpp`. All published terms match.
- **A search is a source, conditions, and sometimes a formula for the term,** such as
  `primes; mod 40 7 19 23; prime (p-1)/2`. The top of `src/native/prime_table.cpp` has the whole language. Each condition
  is a separate function with its own direct test, so a row can combine them freely:

  | Source | In PS-1 | Such as |
  |---|---|---|
  | `primes` | 41 | A000353, A001122 with primitive root 2, A002144, A004676 written in base 2 |
  | `made` | 13 | A004611, divisible only by primes that are 1 mod 3 |
  | `form` | 5 | A002645, primes x^4 + y^4 |
  | `values` | 4 | A002383, primes k^2 + k + 1 |
  | `terms` | 1 | A002385, primes in the palindromes |

- **`scripts/oeis_primes.py` reads the names,** and gives several searches where one leaves something open, such as whether x
  and y can be 0. `primes.py` writes the first one that gives every published term. It never runs anything from a name:
  formulas are read with Python's parser, and only + - * / ^ is calculated. 13 names in PS-1 have to be read by hand.
- **How far they go:** n = 10^11 for a function of the n-th prime alone, 10^7 for conditions that only need p modulo m or a
  Kronecker symbol, 300,000 for the other conditions, and 100,000 for forms, digits and terms of another sequence. The
  slowest take about 7 seconds there, natively.
- **Large primes.** Up to 3.3 * 10^24, Miller-Rabin with 13 bases is certain. Above that, a number is only certain to be
  prime if the primes that divide n - 1 are known, as for A002200. Others only pass the Baillie-PSW test, which no composite
  number is known to pass. So a search stops there with an error, unless its row has the status `unproven`. `primes.py`
  gives it that status if the published terms need it. In PS-1, only A004051 (primes 2^a + 3^b) is Unproven. A000979 and
  A004022 stop at the last term that others have proven to be prime. A general proof is left for P9.6.5.
- **`is_prime` for 64 bits is faster,** with products modulo n that need no division (Montgomery). It takes about 0.14
  microseconds for an average number.
- **Second methods** in `tests/test_prime_sequences.cpp`, further than the published terms: Dirichlet's formula for the
  class numbers in A002142, cycles of quadratic forms for A002052, zigzag numbers for A000747, the sieve against the count
  without a list for A000879, and Fermat's test for A002200 and A004051. A000979 and A004022 are only
  compared with the exponents that are known, as far as the published terms go.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000101, A002386 record gaps between primes | the b-files go to primes near 10^20 |
  | A000928 irregular primes | the b-file goes to p = 294,001. Each prime takes p log p steps or more, so all of them take minutes |
  | A002230 primes with a record least primitive root | the b-file goes to 6.5 * 10^15 |
  | A002235, A002256 exponents n of primes 3 * 2^n - 1 and 9 * 2^n + 1 | the entries go to numbers with millions of digits |

- **The pass over the family (P9.6.2): 4,617 of the 16,336 without C++ code,** 64 of them from PS-1. `oeis_primes.py` finds a
  search for 5,131 names. The sources are `primes` 2,799, `values` 818, `form` 585, `digits` 353, `terms` 49 and `made` 13.
  - **`tools/fit_search.cpp` picks the search,** instead of `seqcalc` with a limit of 5 seconds. It counts work, not time, so
    the result is the same on every computer. The whole family takes about half an hour on 4 cores.
  - **The largest n** is lower than usual for 1,054 searches, written as `last 20000`. It is where the work reaches 5 * 10^9,
    about 5 to 7 seconds. The work is measured up to 10^8, and estimated from its growth after that. If the numbers grow fast,
    such as 2^k + 17^k, this is often the last known term.
  - **412 are Unproven,** because their published terms go above 3.3 * 10^24. Most are values such as 6 * 10^k - 1. See P9.6.5.
  - **`terms` can use sequences in the tables,** and not only those in C++. The page then loads their tables too.
  - **Squares mod p:** entries differ in whether they count p = 2 and the p that divide the number, so there are several
    searches for these names, and the published terms decide.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | 11,205 | No search for the name. See P9.6.6 to P9.6.10 |
  | 232 | Primes in a sequence that isn't native yet. Run `primes.py` again when more are |
  | 184 | Too much work: the b-files go to primes of 10^9 to 10^17, such as those that stay prime through 5 iterations of 3x + 4, or with the digit sum 8 |
  | 81 | The search gives other terms. The names have a condition that isn't read, such as "where k is nonprime", or k can be negative (A005471, A080020) |
  | 13 | 12 forms that aren't positive everywhere, such as x^2 + 12xy - y^2, and A214360 with a modulus above 10^8 |
  | 4 | Indices of primes in A000219 and others, where the known terms go further than the other sequence does |
