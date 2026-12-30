# Primes with a property (PS)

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

- **Trials for P9.6.2,** without adding anything: PS-2 gives 19 of 98, PS-40 1 of 100, PS-90 8 of 100, and PS-140 14 of 100.
  In the whole family, `oeis_primes.py` finds a search for 5,070 of the 16,370 names, but many of those are likely to fail:
  they are wrong, too slow, or need a sequence that isn't native. Names that it can't read yet: k!3 and other multifactorials, "p such that f(prime(p)) is prime", emirps and other changes of digits, twin
  primes, the next prime q, numbers k where a formula is prime, and "Primes of form" without "the".
