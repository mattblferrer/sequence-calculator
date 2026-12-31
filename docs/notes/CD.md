# Digits of constants (CD)

## Commands

The table of constants, such as `2*pi/sqrt(3)`, comes from the clone of `oeisdata`, for the whole family at once. It
takes 7 minutes, almost all of it to compare digits:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata CD
python scripts/constants.py path\to\oeisdata build\native\fit_constants    # writes web/data/tables/. A folder at the end makes it a trial
```

The Engel, Pierce and Egyptian expansions in CD come from `continued_fractions.py`, with `expansions` in place of the
batch, see `CF.md`.

## Notes

- **CD-1: 94 of its 100 sequences are native,** 8 from before and 86 new. All of their terms match the OEIS, b-files
  included.
- **6 are left out:**

  | Sequences | Why |
  |---|---|
  | A003671 Bohr radius, A003672 electron mass, A003673 fine-structure constant, A003675 neutron mass | They are measured, not calculated, so there is no algorithm. New measurements change their last digits. They are in the group "Physical constants" now, off the checklist |
  | A004748 and A004751, "Binary expansion contains 101" and "001" | They aren't constants. They are numbers with a property (NS), found by the word "expansion" in the name |

- **A row in the table is an expression and a base,** such as `22/7-pi` and 10. `src/native/constants.cpp` calculates it.
  The offset needs no special cases: it is always the number of digits before the point.
- **Roots don't use `big_root`,** which divides. Newton's method for 1 / a^(1/k) only multiplies, so sqrt(2) to 1,000,000
  digits takes 0.7 seconds instead of 2.8. It works for every k, which the k-th roots in CD-2 to CD-8 need.
- **Largest n** comes from the slowest part of an expression (`INGREDIENTS` in `constant_digits.cpp`), so a new row needs no
  measuring. P11.10 raised it for most.
- **Speed in 100 ms:** 47 of the 94 get to n = 10^5, 38 to 10^4, 7 to 10^3, A002210 to 10^2, and A003137 to 10^18.
- **Direct calculations** are in `tests/test_constant_digits.cpp`, in 11 parts, and go further than the b-files. For roots,
  r^k <= n < (r + 1)^k proves the digits. The others use another series.
- **`calculator.wasm`** grew from 762 KB to 822 KB.

## The table of constants

- **7,428 more constants come from their OEIS entries,** half of the family. `oeis_constants.py` reads expressions such as
  "Decimal expansion of 2*Pi/sqrt(3)." from the name, or "Equals ..." from the formulas. Lines that the entry calls a
  conjecture are left alone. `fit_constants` keeps an expression only if it gives every known digit, 25.6 million in all.
- **They don't go batch by batch,** because an expression can use the constant of another sequence, in any batch.
- **At least 15 known digits** are needed, so that a wrong expression can't fit by accident.
- **Offsets that don't say where the point is:** 41 entries give the digits of 10 x or x / 10, for example. Their
  expressions get a factor, such as `Gamma(1/4)^4/pi^3/10`, so that a(n) is what the OEIS has.
- **125 physical constants are off the checklist:** measured ones, and those that are exact by definition, such as the
  magnetic flux quantum. Unit conversions such as A224235, yards in a meter, stay, and so do the few that an expression
  already gives, such as A356476.
- **New in expressions:** any power, k-th roots, angles, hyperbolic functions, Gamma of a fraction, and zeta(s). Every
  one has a bound for its error. Over 5,000 random expressions were compared with mpmath, and none was off by more than
  its bound.
- **Whole numbers can't be told apart from numbers just below them,** so A104112 = 42^42 and A248622 = 2^-50 are left out.
  They belong to another family.
- **A k-th root with few places never ended** for some large k, such as 64, because Newton's method waited for an error that
  rounding alone kept too large. It uses at least 2 k places now.
- **`check_native` compares every digit with one calculation,** and computes some alone, halfway, a quarter of the way, and
  so on. With 40 of them, as for other sequences, checking this table would have taken hours. Now it takes 12 minutes on 4
  cores, so the full check takes longer than before.
- **These entries seem to be wrong,** so the sequences aren't native. Two programs, ours and mpmath, agree on other digits:

  | Sequence | What is wrong |
  |---|---|
  | A193087 | The end is rounded up: digits 99 and 100 are 3, 0 instead of 2, 9 |
  | A298813, A343308 | The last digit of the b-file is rounded up |
  | A352484, A352485 | The b-file is wrong from digit 5,086 or 5,087 on, of 10,001 |

- **`calculator.wasm`** grew by 26 KB, and the tables by 340 KB. The equations added 35 KB and 100 KB.

## Constants that solve an equation

- **1,827 more constants are solutions of equations,** such as "least x > 0 satisfying x^2 = 2*cos(x)", which becomes
  `solve(x^2-2*cos(x),1.0)`. The number at the end says which solution it is. `fit_constants` takes it from the known
  digits, with as few as possible: 2 are enough for nearly all.
- **How it works:** Newton's method, with about twice as many right digits in each step. The slope comes from the same
  code as the value: every operation works on a value and its slope together (`Sloped` in `constants.cpp`).
- **The error bound is proven, not estimated.** The last step uses the slope everywhere in a small range around the solution.
  If that can't be 0, there is exactly one solution in the range, and the step says how far off it can be (the interval
  Newton method). So double solutions, such as that of x^2 = 0, are refused.
- **Speed:** about 2.5 times as long as calculating the equation once, because all steps but the last need few digits.
- **Compared with mpmath:** 1,597 times, with random solutions to 400 places. None was off by more than its bound.
- **23 b-files with 10,000 digits are wrong near the end,** after digit 8,400 at the earliest, so these sequences aren't
  native. mpmath gives other digits from exactly the same place on as we do, each time. The files probably ran out of
  precision:
  A198866, A199082, A199962, A199963, A200004, A200010, A200013, A200109, A200119, A200127, A200133, A200225,
  A200233, A200288, A200289, A200292, A200294, A200303, A200304, A200307, A200611, A201586, A201738.
- **A105172** isn't native: the last digit in the OEIS, number 100, is rounded up.
- **What is left,** by words in the names: about 960 infinite sums and 180 products, 540 sums and products over primes and
  other sets, 310 values of zeta and similar functions, 230 integrals, 180 continued fractions, and 3,100 others.

## Constants that are infinite sums or products

- **543 more constants are sums or products,** such as `sum(1/(2^k+1),1)` and `product(1+1/factorial(k),0)`, where the
  last number is the first k.
- **When it ends is proven.** `growth.cpp` follows bounds through the term: how large and how small each part of it is for every
  k from some K on. These show that all terms from K on, added up, are less than 1 / 10^places. If they can't, the sum is
  refused. 1/k^2 is too slow for this, and so are most sums over primes.
- **Three ways to calculate a term,** the fastest that works, see `terms.hpp`:
  1. From the one before, by multiplying and dividing by short numbers, if it only has factorials, powers and polynomials
     in it. 1/k!: 43,000 places in 0.4 seconds.
  2. As an exact fraction, if it only has whole numbers in it, divided once. 1/(2^k+1): 3,700 places in 3 seconds. The
     division leaves out digits that can't matter, which made it 4 times faster.
  3. With rounded numbers. These go up to 250 places, because a number above 10^308 would make the error infinite.
- **The largest n** depends on how many terms it takes, so that a list takes about 5 seconds.
- **Two identities make 20,000 terms into 150:** `constants.py` writes sum 1/(c^k-1) as Clausen did, and product 1-1/c^k with
  the pentagonal number theorem. All digits in the b-files match, up to 20,000.
- **A closed form comes first.** `constants.py` only tries sums once it finds no more expressions without them.
- **Mistakes in the OEIS,** where exact fractions give other digits: A261114 from digit 43 on, and the b-files of A248678 from
  digit 439 on and of A073009 from digit 9,997 on, the last 5. The latter two are native, with the definition (D25).
- **What is left:** those that converge too slowly, see below, and 43 that have more digits in their b-file than these limits, such as
  1/Fibonacci(k), sigma(k)/2^k and zeta(k)/k!.

## Sums and products that converge slowly

- **81 more constants,** such as the sum of 1/(k^2+1) or the product of cos(pi/k). Adding up the terms would take forever.
- **Power series in 1/k:** `expansion.cpp` reads the term as a power series in m/k for a whole m, and keeps a bound for the
  sizes of all coefficients that it leaves out. So the rest of the sum, from some k on, is a sum of c / k^s. The
  Euler-Maclaurin formula gives each of those, and its error is smaller than the next part.
- **With (-1)^k in it,** the even k and the odd k each have their own series. Each half can have a multiple of 1/k, which only
  cancel together, as in 1 - 1/2 + 1/3 - ...
- **The coefficients of 1 and 1/k have to be 0,** or the sum wouldn't converge. The calculator only knows them up to a tiny
  error, so it refuses the sum if they can't be 0. That they are exactly 0 follows from the OEIS giving a value.
- **The largest n** is 3,000 if the terms are fractions and 500 otherwise.
- **Mistakes in the OEIS:** the entries of A372837, the sum of sin(pi/k^2), and A372838, that of 1 - cos(pi/k^2), from digit
  27 on. Series with zeta values give the same digits as the calculator.
- **What is left:** those with log(k) or roots of k in them, about 70. For primes, see below.

## Sums and products over primes

- **220 more constants,** such as Artin's constant, the product of 1-1/(p(p-1)), and the prime zeta function at 2 to 9.
  Another 16 can be computed from those, such as A065493, which is (1 + A065474)/2.
- **The method:** `prime_sums.cpp` writes the term as a power series in 1/p, as above. So the rest only needs the sums of
  1/p^s over the primes above some n. Those come from log(zeta(s)), without the part of the primes up to n, by Moebius
  inversion. All zeta(s) are computed together, with the same weights.
- **The largest n** is 2,100 for powers of 1/p, 1,300 for other fractions and 1,100 for functions such as cos(pi/p).
- **Reading them:** entries write a set of primes in many ways, such as {primes p}, {p prime > 2} or "over the primes p".
  `oeis_constants.py` turns all of them into one.
- **Mistakes in the OEIS:** the entry of A175639 is wrong from digit 100 on. Another program, with the prime zeta function,
  gives the same digits as the calculator. The last digit in the b-files of A005597 and A085964 is rounded up, and in that
  of A179119 it is 6 instead of 8. These three count with the right digit (D28).
- **What is left:** those with log(p), about 40, with roots of p, about 8, and over the primes of a class, such as 1 mod 4,
  about 75. Four have b-files with 5,000 digits or more.

## Constants that the first passes left over

- **556 more constants,** by reading the 4,446 entries that were left over better. 347 are solutions of equations, 189 sums or
  products, and 20 neither.
- **Special functions** become sums, products or equations that the calculator already knows, in `special_functions.py`: erf,
  the exponential, sine and cosine integrals, Bessel functions I and J, Lambert's W, elliptic integrals, the
  arithmetic-geometric mean, polylogarithms, zeta(s, a), polygamma functions at fractions, and hypergeometric functions
  with simple fractions. The tests compare 37 values with mpmath.
- **Elliptic integrals are ambiguous:** K(x) can mean the modulus x or the parameter x. The script tries both, and the
  digits decide.
- **Maxima, minima and shortest segments,** in `calculus.py`: it writes the derivative, and the place is where that is 0.
- **Definitions in words:** "where t is the constant A058265", "where c is the largest root of 4*x^3-3*x-1/2", or "the solution s of
  s/c = 3/2, where s = arclength and c = chord length on the unit circle".
- **Equations inside of an expression,** such as `2*arccos(solve(f,?))`: the digits don't show the solution, so
  `fit_constants` looks for all of them between -1000 and 1000, and keeps the one that gives every digit.
- **A195471** isn't native: its entry starts at n = 0 and its b-file at n = 1, so both can't be right. The digits agree.
- **Probably wrong in the OEIS,** so these aren't native:

  | Sequence | What is wrong |
  |---|---|
  | A197013, A197030 | The last digit, number 100 |
  | A195289 | The digits are those of the triangle 5, 12, 13 |
  | A195368, A195380, A195389, A195398, A195406, A195410, A195498 | The sums don't fit their definition |

- **What was left,** 3,890, by their names or the reason: 260 sums and products that converge too slowly, 150 of them with
  logarithms or roots, about 380 limits and asymptotic constants, 200 integrals, 140 Engel and Pierce expansions, 120 with
  primes in classes or L-functions, and 50 derivatives of zeta. 335 entries state no formula that looks like one. The next
  two sections say what happened to them.

## Engel, Pierce and Egyptian expansions

- **104 of 135 sequences,** such as A028254, the Engel expansion of sqrt(2), with every right term. They write a
  constant as a sum of unit fractions: 1/a + 1/(a b) + 1/(a b c) + ... (Engel), the same with alternating signs
  (Pierce), or 1/a + 1/b + 1/c + ... (Egyptian), each time with the largest fraction that fits.
- **They use the expressions of the constants,** with the same script and the same kind of rows as continued fractions.
- **The product of n terms has about 0.217 n^2 digits,** so 2,050 terms need nearly a million, the limit. The terms of
  Egyptian fractions, and of the Pierce expansions of square roots, double their length each time, so there are at most 24.
- **Several steps at once:** the first few limbs decide some steps, and then the whole number takes these together. 2,000
  terms take 2 seconds.
- **Four b-files are wrong in their last two terms,** probably because they were made from too few digits: A006784 (pi),
  A014012 (1/pi), A059176 (the square root of 5) and A118326 (tanh(1)). mpmath gives the same terms as the calculator, so
  they are native, with the definition (D31).
- **Too long to check:** those with 1,000 terms for Euler's constant, tan(1) or cot(1), A028259 with 2,406 terms, A096167
  and A195601.

## What went where at the end of P9.3

| Where | From CD and CF | What they are |
|---|---|---|
| P9.13 | 238 | Slow sums and products with logarithms or roots, also over primes, and zeta at fractions |
| P9.14 | 160 | L-functions, and primes in classes such as 1 mod 4 |
| P9.15 | 162 | Derivatives of zeta: also the Stieltjes and Glaisher-Kinkelin constants, Barnes G and Li's criterion |
| Stay as they are | 117 | The calculator has the method, but 99 have more published terms than are practical, and for 18 a term in the OEIS is probably wrong |
| Native after all | 13 | Four have a wrong b-file (D31). The others need constants that became native later, such as A074961, the continued fraction of a mean of 2 and 3 |
| UN | 3,583 | Everything else, see P9.12. At first 4,169, but the readings of P9.13 to P9.15 fit 586 of them |

So what is still open in CD and CF is for P9.13 to P9.15, or is in one of the lists in this file.

## Zeta functions, L-functions and slow sums: P9.13 to P9.15

- **357 of the 560 sequences,** 342 constants and 15 continued fractions, with the seven wrong b-files below, such as
  A257898, the sum of (-1)^k/log(log(k)), A402020, which is L'(1, chi_13)/L(1, chi_13), and A387052, where zeta'(x) is 0
  for the second time below 0.
- **And 599 others** that the new readings fit: 586 that P9.3 had left for UN, 570 constants and 16 continued fractions,
  such as A020777, -Gamma'(1/4)/Gamma(1/4), and A074957, the arithmetic-geometric mean of pi and e, and 13 more in CD, such
  as A007525, log_2(e). Their steps no longer move them, so 956 are new in all.
- **Zeta functions,** in `zeta_functions.cpp`: zeta(s), zeta(s, a) and their derivatives, written `zeta(s,a,m)`, the
  Stieltjes constants `stieltjes(m)` and `stieltjes(m,a)`, and `L(d,s)` and `L(d,s,m)` for the character kronecker(d, .).
  All come from the Euler-Maclaurin formula, with a proven bound for its error, and all derivatives at once.
- **Large s:** zeta(s, p/q) and L(d, s) need about s log10(q) more places, because q^s is large. Above 150 more, the
  calculator refuses.
- **Primes of a class,** such as p = 1 (mod 4): `prime_sums.cpp` takes the sums of p^-s over each class from log L(s, chi)
  for the characters chi mod q, by Moebius inversion. With log(p)^r in the term, derivatives in s give them.
- **Slow sums with log(k)^r,** such as the sum of log(k)/k^2: the term is a series in 1/k for each power of log(k), up to
  log(k)^5, and the rest of each is a derivative of the zeta function. The largest n is 450.
- **Alternating sums,** such as that of (-1)^k/log(k): with the weights of Cohen, Rodriguez Villegas and Zagier, n terms are
  off by less than 2/5.8^n times the first one, if (-1)^k times the term is a completely monotone function. The type
  `Shape` proves that from the expression, with the rules for such functions in Schilling, Song and Vondracek, "Bernstein
  functions". The largest n is 1,000. 1/(k - log(k)) is completely monotone too, but the rules can't show it.
- **Reading the programs,** in `oeis_code.py`: RealDigits and N in Mathematica, and the PARI lines, with names that
  stand for an expression, `With`, `FindRoot` and PARI's `solve(x = a, b, f)`. And in the names: L(1, chi_{-4}) and
  L'(1, chi_{-4}), chi3 and chi4, the Landau-Ramanujan constant, Bernoulli and harmonic numbers, and LogGamma.
- **Zeta at numbers that aren't fractions,** such as zeta(pi), are half as fast as at fractions: 7 seconds for 5,000 places.
- **These entries seem to be wrong,** so they aren't native. mpmath gives the same digits as the calculator:

  | Sequence | What is wrong |
  |---|---|
  | A337606 | Its digits from number 97 on |
  | A337608 | The last digit, number 106, is rounded up |
  | A368645 | Its digits from number 101 on |

- **And these b-files,** which the developer decided are wrong, as in D28 and D31, so they are in `tools/wrong_bfiles.csv`
  and the seven count with our digits. mpmath gives the same digits as the calculator for all of them:

  | Sequence | What is wrong |
  |---|---|
  | A086035, A086036, A086038 | From digit 432, 518 and 689 on. The Mathematica program in the entries stops after 60 terms of its series, because its test is the wrong way around |
  | A266554, A266555, A266563, A271174 | The last digit is rounded up |

- **Too many terms to check:** 23 constants and 3 continued fractions publish more terms than are practical, such as
  20,000 digits of A211113, -zeta(-1/2). The first 200 digits of the constants fit, so they stay in CD and CF, with the 3
  entries in the first table above.
- **What moved to UN,** 174: 62 with no expression that can be read, 41 slow sums with log(p) or a root of p over the primes,
  or with log(k) in a denominator or a power, such as 1/(k log(k)^2), which would need the integral of the term, 36 other slow
  sums such as cos(k)/sqrt(k), 20 limits, 8 whose expressions give other digits, and 7 others, such as Gamma(-1/rho) in
  A247605, which needs Gamma at a number that isn't a fraction.
