# Divisors and factors (FF)

## Commands

`formulas.py` makes the rows of FF as for FM, but also from the PARI and Mathematica programs in the entries.
`scripts/oeis_pari.py` and `scripts/oeis_mathematica.py` translate these into formulas, such as `sumprimes(n,p*e)` for
the sum of the prime factors of n, and never run them. The whole family takes about an hour and a half, and an
interrupted run goes on where it stopped:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata FF
python scripts/formulas.py path\to\oeisdata build\native\fit_formula FF
python scripts/transforms.py path\to\oeisdata build\native\fit_formula FF
```

`transforms.py` goes last. It only does the sequences without a row from `formulas.py`, which deletes its rows when it runs
again. Its own rows can use all sequences that are native, also those in the tables.
All of FF takes it about two hours. It can also do a list, such as `A007431,A046692`. The step of P9.5.7 for the full check
is one, with only those that fit.

`scripts/factors_by_hand.py` has the formulas and searches of P9.5.8, written from the names. `transforms.py` and
`number_searches.py` use them, for a list of A-numbers. Both have to run after `formulas.py FF` too:

```powershell
python scripts/number_searches.py path\to\oeisdata build\native\seqcalc build\native\check_native A072774,A083207
python scripts/transforms.py path\to\oeisdata build\native\fit_formula A045778,A144316
```

## Notes

- **FF-1: 82 of the 93 to do are native,** so 87 of the 98 in the batch. All 425,551 published terms match, 421,440 of
  them in b-files.
- **Three files, so that `formulas.cpp` stays as it is:**
  - `src/native/factor_formulas.cpp`: 33 formulas as text, such as `n!*A003418(n+1)`, and four generating functions for
    MacMahon's generalized sums of divisors, A002127 to A002132. Newton's identities write them with sums of powers of
    x^m / (1 - x^m)^2.
  - `src/native/factor_sequences.cpp`: 25 functions for one term at a time: divisors in residue classes, products and
    counts of numbers coprime to n, the sums of phi and mu with a sieve up to n^(2/3), Wallis's numerators, Cotes's
    denominators, the longest runs of quadratic residues, Kummer's theorem for the rows of Pascal's triangle, class
    numbers and genera of quadratic fields, coprime chains, and prime tournaments.
  - `src/native/factor_searches.cpp`: 20 searches and lists: sweeps with a sieve that factors block by block, Størmer's
    numbers, the values of phi, sigma, lambda and m - phi(m), superabundant numbers, and superior highly composite and
    colossally abundant numbers.
- **Formulas from the entries:** A000441, A000477 and A000499 are sums of k^e sigma(k) sigma(n - k). They use the closed
  forms with sigma and sigma_3 (Oudra), so they reach 2^63 instead of about 10^6. A002716 uses the recursion in its
  "Formula" section (Somos), and A002638 Irvine's formula with the number of tournaments. They are marked as from the
  OEIS.
- **Records:** superabundant numbers use the search of A002182 with sigma(n) / n. The same argument bounds the
  exponents, as the comment in the code shows. Superior highly composite and colossally abundant numbers multiply the
  primes of the critical values of epsilon in order. If two of these were too close to tell apart, it would stop with an
  error. Up to n = 30,000 that doesn't happen.
- **Lists:** most searches have a list of all terms too, and the lists that start over for each term are marked
  `slow_alone`. Without that, `check_native` swept once for each term: A005236 alone took over a minute.
- **Time:** at the largest n, under 6 seconds for every row on a cloud machine, most under 1. The searches stop at n =
  10^5 to 2 x 10^7, the factorials where a number passes 10^6 digits, and A002088 and A002321 at n = 10^10, because the
  sieve up to n^(2/3) takes memory.
- **Direct calculations** are in `tests/test_factor_sequences.cpp`, in 22 parts. Second methods: Dirichlet's class
  number formula, Zagier's reduced forms for real quadratic fields, Gaussian elimination for the Newton-Cotes weights,
  Neder's sums for coprime chains, all tournaments on up to 6 nodes, and known values of the sums of phi and of
  Mertens's function up to 10^10.
- **A lesson:** a global `struct Fraction` in a test broke the engine, because `expressions.hpp` has one too, and the
  linker kept one of the two constructors. Helpers in tests go in an anonymous namespace.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000946 Euclid-Mullin | needs the factors of numbers with over 100 digits |
  | A001599, A001600 harmonic numbers | the b-file goes to 6 x 10^19 |
  | A002025 amicable pairs | the b-file goes to 10^17 |
  | A002093 highly abundant numbers | the b-file goes to 7 x 10^27, and their primes don't have to be the first ones |
  | A002189 pseudosquares | the b-file goes to 2 x 10^26 |
  | A002975 primitive weird numbers | the b-file goes to 1.6 x 10^12 |
  | A003421 records of L(1) | needs L-functions to high precision; the entry says its table is incomplete after 1654 |
  | A003458 Erdős-Selfridge function | the b-file goes to 6 x 10^31 |
  | A005326 permanents of the coprime matrix | needs the structure that Sah and Sawhney found, up to n = 74 |
  | A005670 Mrs. Perkins's quilt | needs an exhaustive search of dissections |

## FF-2

- **91 of the 98 to do are native,** so 93 of the 100 in the batch. All 975,765 published terms match, 970,042 of them
  in b-files.
- **Where:**
  - `factor_formulas.cpp`: 32 more formulas, such as `A000005(A000040(n)-1)` and the Moebius transform of A000670. Four
    are from the "Formula" sections: A005681 (Irvine), A006580, A007817 and A013928.
  - `factor_values.cpp`, new: the gcd and lcm of two of n, d(n), sigma(n) and phi(n), the numerators and denominators
    of sigma_{-k}(n), other functions of the prime factors, recursions over divisors, three squarefree words from
    substitutions, and A016021, the orders of 1 to n in which each number comes after its divisors.
  - `factor_searches.cpp`: 15 sweeps, lists and least numbers, and the highly powerful numbers, A005934.
  - `factor_sequences.cpp`: A006643, a class number.
- **Highly powerful numbers** use the search of A002182 with the product of the exponents. A record has no exponent 1,
  and if r is the smallest prime it lacks and p^j > r^2, the exponent of p is at most 2j - 1: otherwise p^(e - j) r^2
  would be smaller with a product at least as large.
- **The values of phi with repeats** (A007614, A014197) come from a count for all values at once: one odd prime after
  the other, it adds count(v) to count(v (p - 1) p^(e - 1)), going down through v. Then the powers of 2.
- **A016021** goes through the sets of numbers up to n / 2 that hold the divisors of each member. The larger numbers
  divide none, so it only keeps how many of them are placed: each one can come at any time after its divisors. n = 45,
  the end of the b-file, takes 0.8 seconds.
- **Time:** under 6 seconds for each row at its largest n. The slowest are A013928 at n = 2 x 10^12, 5.5 seconds, and
  A015975 at n = 48, 5 seconds, where the least k is 34,591,207. Recursions with 128-bit numbers stop where the terms
  pass 2^120: A007551 at 200,000 and A007557 at 180,000.
- **Direct calculations** are in `tests/test_factor_values.cpp`, in 11 parts. Second methods: Dirichlet's class number
  formula, a Dirichlet series multiplied out factor by factor for A007896, the orders of all subsets for A016021, and
  the words letter by letter through the lengths of the images. Long lists are compared all at once, because
  `check_function` computes each term alone, which builds the list again.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A005680 a squarefree ternary word | no definition: the entry only says it is "apparently essentially the same" as A036582 |
  | A006145, A006146 Ruth-Aaron numbers | the b-file goes to 2 x 10^9, too far for a sweep |
  | A007592 hyperperfect numbers | the b-file goes to 10^13, and a search would need a proof that it misses none |
  | A007626 sigma of superabundant numbers | the b-file needs those of up to 1,000 digits: over a minute |
  | A007691 multiply-perfect numbers | the b-file goes to 10^300 |
  | A015705 odd n with phi(n) sigma(n) a square | the b-file goes to 5.5 x 10^8: a sweep takes 24 seconds |

## Formulas across all batches

- **1,845 of the 12,201 to do in FF** are in `formulas.txt` (98,477 bytes), from running `scripts/formulas.py` across
  all 126 batches (closed-form formulas only, skipping compiled-in `FF-1` and `FF-2` sequences).
- **Reader additions (`scripts/oeis_closed_forms.py`):** added native sequence names commonly used in divisor and factor
  entries: `PrimeNu` (A001221), `PrimeOmega` (A001222), `CatalanNumber` (A000108), `sopf` (A008472), `sopfr` (A001414),
  `CarmichaelLambda` (A002322), `usigma` (A034448), `pod` (A007955), `issquarefree` (A008966), and `isprime` (A010051).
- **Work accounting (`src/native/divisors.cpp`, `src/native/primes.cpp`):** `factorize()` and the Miller-Rabin helpers
  (`is_it_prime`, `prime_after`, `index_if_prime`) previously did not tick `Limits` for trial division or `is_prime()`,
  causing `find_largest` in `fit_formula` to overestimate `largest` on sums over `phi(k)` or `isprime(k)` (such as
  `A049690` and `A063960`) and stall worker threads. Ticking `Limits` for trial division, `is_prime()`, and Pollard's
  rho steps brought those sums to realistic bounds and kept all worker threads balanced.
- **Left out:** 5,895 suggested formulas didn't match the terms, 4,297 entries had no readable formula for `a(n)`, 141
  took too much work, 22 matched only the first terms, and 1 had too few terms to compare with.

## PARI programs, and sums over the prime factors (P9.5.5)

- **About 5,160 of the 12,201 to do in FF** now have a formula, instead of 1,845. 1,453 of them are about the prime factors of n
  and their exponents, which P9.5.5 is for. The others are mostly about divisors, gcds and phi, so P9.5.6, P9.5.7 and P9.5.14
  have less left to do: look at the sequences that are still open first.
- **Four functions in the formula language:** `sumprimes(x,y)`, `prodprimes(x,y)`, `maxprimes(x,y)` and `minprimes(x,y)`
  go through the primes in x. In y, `p` is the prime, `e` its exponent, and `r` its rank, from 1 for the smallest. So
  `sumprimes(n,p*e)` is the sum of the prime factors with multiplicity. The primes in a product, a factorial, a binomial
  coefficient or a primorial come from those of its parts, so `sumprimes(n!,e)` never factors n!.
- **Searches remember:** `nth(k=1,n,...)`, the nth k with a condition, goes on from the one found for n - 1.
- **`scripts/oeis_pari.py` reads PARI programs,** because an entry often only has words and a program, such as
  `a(n) = my(f=factor(n)); sum(i=1, #f~, f[i,1]*f[i,2])`. It parses the program and writes it as a formula, and never runs
  it. It knows loops that add up, multiply, count or search, flags with `break`, lists of terms, `sumdiv`, `vecmax`,
  `select` and `apply`, and helper functions, whose definitions it puts in. Everything else is an error, so it gives no
  formula instead of a wrong one.
- **What it got wrong at first,** found by reading a sample of the results: `k <= sqrt(n)` with rounding, the gcd of no
  exponents for n = 1, and variables that keep their value from the round before. The tests in `tests/test_pari.py` have
  these now.
- **Only compiled-in sequences can be in a formula,** because those in the tables may be made after it. For the others, it
  uses the definition in the program.
- **Many terms matter:** of the formulas that the reader from before gives, 10 fit the first 1,500 terms, but not the whole
  b-file or not with a reasonable amount of work. One is A339815.
- **Two runs can differ in a few rows.** Factoring large numbers uses random numbers that go on from one sequence to the
  next, so the measured work depends on the order. For 7 sequences, that changed the largest n or which of two correct
  formulas was taken.
- **Time:** the run takes a bit over an hour on a cloud machine with 4 cores, fitting two groups of sequences at once.
  `check_native` needs up to 25 seconds for a sequence with earlier terms, such as A130700. Don't run it next to other work:
  the time limit is on the clock, so these fail then.
- **Left out:**

  | How many | Why |
  |---|---|
  | About 3,700 | The formulas that can be read don't give the terms. Many are for another sequence in the same entry, or are read without a condition |
  | 2,887 | Nothing that can be read: only words or Mathematica, or programs with `while`, helpers that call themselves, `Mod`, `znorder`, `polcyclo`, `istotient` or `invphi` |
  | About 400 | Too much work, such as the factors of 2^n - 1 and of Fibonacci numbers, or searches that go far |
  | 35 | Only right for the first terms |
  | 3 | A063667, A120610 and A398751 fit, but `check_native` takes about a minute or more for a part of their b-files, which is its limit |
  | 2 | A082734 needs too many given terms, and A094505 has too few to compare with |

## Totients, orders, gcds and lcms, and Mathematica programs (P9.5.6)

- **About 6,010 of the 12,201 to do in FF** now have a formula, instead of 5,160. Of the about 3,660 that mention a totient, an
  order, a gcd or an lcm, 1,950 have one. The others are mostly searches and sums over divisors, so P9.5.7 and P9.5.14 have less
  left to do: look at the sequences that are still open first.
- **New functions in the formula language:**
  - `gcdof(k=1,n,y)` and `lcmof(k=1,n,y)` go over a range, `gcddiv`, `lcmdiv`, `maxdiv` and `mindiv` over the divisors of n, and
    `gcdprimes` and `lcmprimes` over its primes, with `p`, `e` and `r` as in `sumprimes`.
  - `sumtotient(k,x,y)`, `maxtotient` and `mintotient` go over the k with phi(k) = x.
  - `order(x,m)` is the multiplicative order of x modulo m.
  - `x^y%m` never calculates the power, so y can be large.
  - `isprime` also takes numbers above 64 bits. If such a number is only probably prime, that is an error, not an answer.
- **`scripts/oeis_mathematica.py` reads Mathematica programs,** like `oeis_pari.py` does for PARI: it parses them, never runs
  them, and gives no formula for anything that it doesn't know. Lists that grow, with `AppendTo`, `Nest` or `NestList`, become
  recurrences.
- **`oeis_pari.py` now also reads** `znorder`, `Mod`, `invphi`, `istotient` and more kinds of searches. The other readers know
  sums and products over the primes in n, such as `Sum_{p|n, p prime}`.
- **What it got wrong at first:** a program that makes a list of lists, A038456, stopped the reader. Such lists are left out now.
- **Fits on the terms in the entries are too optimistic:** they gave 6,606 formulas, and the b-files left 6,007 of these. Two
  thirds of the others need too much work for the later terms.
- **Left out:**

  | How many | Why |
  |---|---|
  | 3,202 | The formulas that can be read don't give the terms |
  | 2,276 | Nothing that can be read |
  | 673 | Too much work |
  | 36 | Only right for the first terms |
  | 3 | They fit, but `check_native` takes too long: the same as in P9.5.5 |
  | 3 | A082734 needs too many given terms, and A094505 and A116048 have too few to compare with |

## Dirichlet convolutions, restricted growth and terms of other sequences (P9.5.7)

- **About 460 of the 6,193 that were still open** have a row now, from `transforms.py FF`. About half are transforms, such as
  `inverse_dirichlet(A252463)` and `restricted_growth(terms(1,A046523(n)),terms(1,A009194(n)))`. The others are formulas with
  terms of other sequences, such as `A038548(A025487(n))`. `formulas.py` can't have most of these, because it only uses
  sequences in C++.
- **New transforms, explained in `src/native/transforms.cpp`:** `dirichlet`, `inverse_dirichlet`, `dirichlet_root` with its
  denominators, `moebius_transform`, `restricted_growth`, `ordinal`, `plus`, `minus` and `modulo`.
  - Those about divisors go from each d to its multiples, so they never factor n. They start at n = 1, also if the other
    sequence has a term 0.
  - The Dirichlet root has fractions, but 4^w c(n) is whole if n has w prime factors, so it calculates with these.
- **`scripts/oeis_pari_lists.py` reads PARI programs that make a whole list,** with helpers such as `rgs_transform`,
  `DirInverse` and `DirSqrt`, and functions that call themselves for the Dirichlet inverse or root. `oeis_transforms.py` reads
  the names, such as "a(i) = a(j) => f(i) = f(j), where f(n) = [A003557(n), A048250(n)]".
- **Fits on the terms in the entries are too optimistic here too:** a sample of 200 gave 47, so about 830 for all, but with
  the b-files it was 472.
- **Left out:**

  | How many | Why |
  |---|---|
  | 2,583 | Nothing that can be read |
  | 1,349 | Need a sequence that isn't native yet. Another run after more of NS, VS, TF and DF gives more of these |
  | 1,168 | What can be read doesn't give the terms |
  | 531 | Too much work, mostly for the later terms in the b-file |
  | 80 | Only right for the first terms, or the other sequence doesn't go far enough: the parity of A359773 has a b-file to n = 100,000, and A359773 stops at 65,537 |
  | 10 | Too few terms to compare with, a root that doesn't start with 1, or a number that isn't whole or got too large |

  A063667, A120610 and A398751 stay out as in P9.5.5, because `check_native` could take too long for them.

## The last groups that share an algorithm, and the cutoff (P9.5.8)

- **302 of the 5,721 that were still open** have a row now, 169 searches and 133 formulas. `check_native` compared all of them
  with every published term.
- **New in the formula language,** see the top of `src/native/formulas.cpp`: `factorizations`, `strictfactorizations`,
  `orderedfactorizations` and `fittingfactorizations` count the ways to write a number as a product, with a weight or a
  condition for each factor. `divisorsets` and `divisorsums` count sets of divisors by their sum, and the different sums, such
  as for Zumkeller and practical numbers.
- **New sources of searches,** see the top of `src/native/number_table.cpp`: `powers`, `powerful` and `smooth` list only these
  numbers. Most of the powers k^m took too much work before, because the 10,000th is near 10^8. A search can also end with
  `record` or `lowrecord`.
- **New transforms:** `multiplicative_records` finds the records of a multiplicative function, one prime after the other, so
  they can have hundreds of digits. `shifted_by_dirichlet` goes on with a Dirichlet power of itself.
- **44 of the searches were read from the programs in the entries** by the reader that P9.6.4 is making for NS. They are
  written by hand here, so that this doesn't depend on it, and each was compared with the name of its entry.
- **To decide: A318749 and A319786.** The names say "no two factors are relatively prime", so 900 = 6 * 10 * 15 has a
  factorization like that without a prime that divides all factors. The programs and the b-files only count factorizations
  where all factors have a common divisor, so they differ from the name from about n = 900 on. Both are left out until the
  developer decides which one is right.
- **A larger group got its own step:** about 500 lexicographically earliest sequences and others where each term depends on the
  gcd with the ones before, P9.5.15.
- **The cutoff:** 956 sequences move to `UN`, because no script can read them, and they don't belong to a group that shares an
  algorithm. Examples are amicable pairs with a property, Pythagorean triangles, and fundamental units.
- **What stays in FF,** apart from P9.5.14 and P9.5.15:

  | Why | Examples |
  |---|---|
  | They have formulas or programs that can be read, but these don't give the terms, or take too much work. See the tables for the steps above | |
  | They need another sequence that isn't native yet | A100827 |
  | The method is there, but it is too much work to get to the last published term | A335397 to A335399, A333021 to A333024, A348077 to A348079, A348099 to A348101 (long runs), A268333, A268334, A369238, A369521, A120316 to A120318, A120320 to A120322, A214305, A215672, A307114, A307115, A249263, A334118, A334902, A335144, A335217, A339983, A063947, A319745, A119239, A308618 |
  | The terms get above 4 * 10^18, where a search stops | A059960, A389226, A389394, A389397, A389682, A264164, A264165 |
  | Only right for the first terms, because A003586 doesn't go far enough | A033031, A069352, A086412, A086416, A086417, A086419, A086420 |
