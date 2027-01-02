# Digit functions (DF)

## Commands

The table of digit functions (`circular`, `map`, `iter`, `pal`, `pow_first`, `concat`, `filter`, `comp`, `frac_base`,
`digitwise`) comes from the clone of `oeisdata`, for the whole family at once. It takes about 4 minutes:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata DF
python scripts/digits.py path\to\oeisdata build\native\seqcalc build\native\check_native    # writes web/data/tables/. A folder at the end makes it a trial
```

The table of expressions with lists (`list`) comes after that. It takes about 40 minutes for the whole family, and reads the
names, and the Mathematica and PARI programs:

```powershell
python scripts/digit_lists.py path\to\oeisdata build\native\seqcalc build\native\check_native DF    # also a list, such as A102677,A037371. A folder at the end makes it a trial
```

## Notes

- **DF-1: 93 of the 98 to do are native,** so 95 of the 100 in the batch. All 423,336 published terms match, 418,939 of
  them in b-files. `check_native` takes 15 seconds for them.
- **All in `src/native/digit_sequences.cpp`,** so that `digits.cpp` stays as it is:
  - **34 digit sums and reversals** of 2^n, n^k, F(n), Catalan, Bell and up/down numbers, n!, phi(n) and figurate
    numbers, and n! without its zeros at the end, from one table. The Bell numbers come from the Bell triangle as a
    list, because a single one takes as long.
  - **Places in a stream of digits,** such as the digits of the squares (A001191) or the labels of a ruler (A001073),
    count the numbers with 1, 2, 3, ... digits first, so they reach n = 10^17 without writing the stream. For the digits
    of the powers of 2 (A000455), it goes through the powers one by one, up to n = 10^10.
  - **Numbers with some digits** are a number in another base: n in bijective base 6 for the digits without loops, and
    a mixed base for half of a strobogrammatic number. Their complements, A001746, and A000966, the numbers of zeros that
    no factorial ends in, use bisection with a count.
  - **Periods of 1/m** are the order of 10 mod m. For 1/n! (A000976), it is the least common multiple over the prime
    powers p^e in n!, where the order mod p^e is t p^(e - s), with t the order mod p and p^s exactly dividing 10^t - 1.
  - **Iterations** are lists: seven look-and-say sequences in base 10, four in bases 2 and 3, RATS, Iccanobif numbers
    and others. Look and say stops where a term passes 10^6 digits, RATS and the Iccanobif numbers at n = 20,000.
  - **Words:** the names of numbers in US English, without spaces or hyphens, sorted in groups by length, and the
    chisel strokes of Roman numerals up to 3999.
- **Two names are easy to misread:** A001369 cuts 1234567891012345678910... into blocks, so the 11 digits
  of 1 to 10 repeat, not the digits of all numbers. A004042 rotates each period so that it starts with its first digit
  that isn't 0: 1/17 gives 5882352941176470, not 588235294117647.
- **Direct calculations** are in `tests/test_digit_sequences.cpp`, in 17 parts. Second methods: Seidel's boustrophedon
  for the up/down numbers, the sum of binomials for the Bell numbers, the greedy definition of Szekeres's sequence,
  long division for periods, square roots digit by digit as by hand, Sale's spigot for the digits of e, and the closed
  forms in the entry of A004000 for terms up to n = 10,000.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A002069 palindromic pentagonal numbers | the b-file goes to 10^40 |
  | A002779 palindromic squares | the b-file goes to 10^45 |
  | A002781 palindromic cubes | the b-file goes to 10^52 |
  | A003098 palindromic triangular numbers | the b-file goes to 10^46 |
  | A004099 digit sums of the up/down numbers | the b-file needs A000111 up to n = 10,000, where the numbers have 33,000 digits, and the tangent and secant numbers take 4 seconds at n = 3000 |

- **DF-2: all 100 are native.** All 560,063 published terms match. `check_native` takes 4 seconds for them.
- **91 are in `digit_sequences.cpp`,** most of them in groups:
  - **Without a digit:** "Omit 1's from n" (A004176 to A004184) gives 0 if no digit is left, and "Delete all 2's from
    the sequence" (A004720 to A004728) skips such a number. So for a(n), those are counted first.
  - **Sums without carries** in bases 3 to 12, and powers of 2 and 3 in other bases. Those in bases above 10 are finite
    lists of 7 to 14 terms, because the entries end before the first digit that isn't decimal.
  - **Sorted reversals** of the Fibonacci numbers and of n! (A004170, A004192) need to know when all later ones are
    longer. n! ends in fewer than n/4 zeros, and F(n) in at most log5(n), which gives a bound that grows.
  - **From half of n:** A005536 has such a recurrence as its definition. A006583, the sum of k OR (n - k), has one for
    the sum of k AND (n - k). Both only need the binary digits of n.
- **9 are in `src/native/digit_searches.cpp`:**
  - **Lengths and digit sums of the look-and-say terms** (A005341, A004977) go up to n = 20,000, where a term has about
    10^2302 digits. By Conway's splitting theorem, the terms from the 8th on consist of 91 pieces that develop
    independently, so it only counts these.
  - **Flimsy numbers** (A005360): the least number of ones in a multiple of n comes from a walk through the remainders
    mod n, where doubling is free. No bound for the multiple is needed, which for n = 67 is 128207979 n.
  - **Kaprekar triples** (A006887) are solutions of q^3 = q mod 10^k - 1: 0, 1 or -1 modulo each prime power in it. The
    list ends after 3,060 terms with all those up to 18 digits, because 10^19 doesn't fit in 64 bits.
  - The rest are Harshad and Smith numbers, repfigits, octal palindromic primes and palindromic tetrahedral numbers. The
    entry of the last one (A006030) has only 5 terms, so it ends there.
- **Names in DF-2 that are easy to misread:** A006920 counts numbers, not digits, so a count of 11 is one 11 and not two
  1s. This only matters from the 14th term on. A006556 starts at n = 3 with p = 3, and from n = 4 on, p is the n-th
  prime. A006576 doesn't say what a "primitive" repfigit is. Not being a multiple of a smaller one with as many digits,
  and having digits without a common factor, give the same terms up to n = 32, where it ends.
- **Direct calculations for DF-2** are in `tests/test_digit_searches.cpp`, in 22 parts. Second methods: the linear
  recurrence of the look-and-say lengths, found with Berlekamp-Massey from 250 terms and checked mod a prime up to n =
  5,000, sums of powers of 2 mod n for the flimsy numbers, long division for the cycles, and Stephan's recurrence for
  A006583.
- **DF-3: 94 of the 97 to do are native,** so 97 of the 100 in the batch. All 631,003 published terms match, 625,684 of
  them in b-files. `check_native` takes about 10 seconds for them.
- **They are in `src/native/digit_patterns.cpp`.** What it shares with `digit_sequences.cpp`, such as orders mod m and
  look and say, moved to `digit_tools.cpp`.
  - **Sets of digits:** numbers with a 9 or with an even digit come from bisection with a count of the numbers without
    one, so they reach n = 10^18.
  - **First digits** of 2^n and n! (A008952, A008905) and the length of n! come from a lower and an upper bound with 60
    digits. If the two disagree, it stops with an error instead of a guess. 2^n reaches any n of 64 bits.
  - **The last digit of n! that isn't 0** (A008904) comes from the digits of n in base 5.
  - **Periods of 1/n** in bases 3 to 10 are the order of the base mod n, without the factors of n that divide the base.
  - **Primitive modest numbers** (A007627) a 10^k + b need a b that divides 10^k - 1, so it only goes through these.
  - **A008920** needs all i that give a small j = |i - (i backward)|, and these can be long. The entry says that j is at
    least 9 10^(L/2 - 1) for an i with L digits, which is where the search ends.
  - **Squarefree palindromes** (A012212) grow at both ends, and those that only differ in the names of the letters are
    counted together.
- **Direct calculations for DF-3** are in `tests/test_digit_patterns.cpp`, in 25 parts. Second methods: Gibbons's spigot
  for the digits of pi, logarithms for first digits, Legendre's formula for digit sums, long division for periods, and
  the substitutions 1 -> 2, 2 -> 21 for the Fibonacci words.
- **Left out of DF-3:**

  | Sequence | Why |
  |---|---|
  | A007498 periods that belong to a single prime | the b-file goes to periods of 6 digits, which needs prime tests of numbers that long |
  | A007573 asymmetric palindromic squares | the entry doesn't define the families, and the b-file counts numbers with 231 digits |
  | A007629 Keith numbers | the b-file has all 157 up to 45 digits |
  | A009944 left-right numbers | the b-file goes to 13 digits, and the search over p and q takes too long without a better idea |
  | A014367 Aronson's sequence in French | the terms after 73, 94, 280 and 548 don't fit the spelling of these ordinals, so the published terms can't be reproduced |
  | A014843 a sum mod n of sums mod n | by its name, it equals A014836, but the published terms are 1 less at n = 4, 8, 16, 32 and 64 |
- **DF-4: 97 of the 100 are native.** All 577,202 published terms match, 572,537 of them in b-files. `check_native`
  takes about 40 seconds for them.
- **They are in `src/native/digit_powers.cpp`,** except A022475, which is in `digit_searches.cpp` with the other
  look-and-say sums.
  - **The least k where b^k begins with n** (A018856 and others, also Fibonacci numbers, A020344) is the first multiple
    of log10(b) whose fraction is in a range. A method like Euclid's algorithm finds it without trying each k, so
    7^18839109 is no problem for n = 12345678. It searches a slightly smaller and a slightly larger range, and uses more
    places until both give the same k. n goes up to 10^17, because expressions only take whole numbers of 64 bits.
  - **A018232 and A018233:** m - k and m + k are divisors of a power of 10, and only a few of them can give a primitive
    solution.
  - **A016087** splits the digits into four quarters and looks for sums that cancel. Base 90 needs 16 digits and takes 2
    seconds.
  - **A018849 and A018885** try the digits of the root from the last one on. A018885 tries all roots with up to 21
    digits, which proves the terms up to 9 10^40.
  - **A022475:** with the digit first, the terms are those of A006751 backward, so Conway's pieces give their digit
    sums.
  - **A020665** is marked Unproven: nobody has proven that no larger power has no 0. It tries all powers with up to
    3,000 digits.
- **Direct calculations for DF-4** are in `tests/test_digit_powers.cpp`, in 18 parts.
- **Left out of DF-4:**

  | Sequence | Why |
  |---|---|
  | A016106 roots of palindromic squares that are "non-core" | the entry doesn't say what "non-core" means |
  | A018785 happy numbers without the nines at the end | the published terms are wrong from n = 11 on: it has 888888, but 178 is right, as the formulas in A001273 also say |
  | A023052 sums of equal powers of their digits | the b-file goes to 258 digits |
- **DF-5: 99 of the 100 are native.** All 651,269 published terms match. `check_native` takes 5 seconds for them.
- **They are in `src/native/digit_bases.cpp`,** except the endings of powers of 2 (A023406 to A023415), which are in
  `digit_powers.cpp` with the others.
  - **Numbers whose digits in some base are in order or all different** (A023745 to A023810) are counted by their length
    and then by each next digit, so the term for n = 10^11 takes no search. A023796, A023797 and A023803 to A023810 are
    finite, and end where the digits run out.
  - **Fractional bases** (A024629 to A024664) all follow from two numbers, p and q.
  - **A025016** sums the factorials with Horner's method, from the first one that ends in enough zeros.
- **Direct calculations for DF-5** are in `tests/test_digit_bases.cpp`, in 7 parts.
- **Left out of DF-5:**

  | Sequence | Why |
  |---|---|
  | A025491 sums of the digits of Lucas numbers in base 11 | the b-file needs all Lucas numbers up to k = 2,528,952, about 80 billion steps, so it takes minutes |
- **DF-6: 92 of the 100 are native.** All 370,436 published terms match. `check_native` takes about a minute for them.
- **They are in `src/native/digit_maps.cpp`.**
  - **Palindromes of the form a k^2 + b k + c** (A027574 to A028985, and A029806 in base 8) are searched from both ends:
    the last j digits depend on k mod 10^j, and they fix the first j digits, so k is in a small range. For L digits, that
    takes about 10^(L/4) steps. They go up to 26 digits, in about 2 seconds, and each digit more takes 3 times as long.
  - **Digits of roots** (A029683 to A029693) are the last digit of an exact root of a whole number. For A029684 to
    A029688, `check_native` takes 5 to 10 seconds each, as their b-files have 10,000 terms, and the root for n has n
    digits after the point.
  - **A029943** uses the formula of its entry, which says as a fact that the terms are the automorphic numbers times
    powers of 10. A direct search up to 10^6 finds the same ones.
  - **A028890:** by Carmichael's theorem, the product of the digits can only be 1, 2, 3, 5, 8, 21 or 144.
- **Direct calculations for DF-6** are in `tests/test_digit_maps.cpp`, in 9 parts.
- **Left out of DF-6:**

  | Sequence | Why |
  |---|---|
  | A027572 palindromes n^2 + (n + 1)^2 | the b-file goes to 35 digits, so the search takes about 10^9 steps |
  | A027676 to A027679 squares and roots of squares with only the digits 1, 4, 6 or 2, 4, 8 | the b-files and entries go to squares with 59 digits, and no fast enough method is known here |
  | A028335 digits of the Mersenne primes | the b-file needs their exponents up to 82,589,933, which takes far too long to check with Lucas-Lehmer |
  | A028987 and A028988 repdigits next to primes | they need primality proofs for numbers with up to 875 digits, and `is_prime` only goes to 64 bits |
- **Table-driven digit functions (P9.5.4, first whole-family pass): 754 sequences in `web/data/tables` (`kind = "digit"`,
  27.9 KB).** `scripts/digits.py` parses OEIS entries across all of `DF` and checks every candidate row with `check_native`
  against all published terms and b-files (~4 minutes total):
  - **`map` (303):** digit sums/power-sums, products, counts, lengths, runs, distinct digits/runs, first/last/max/min
    digits, digital roots, reversals, sorted digits, base representations, digit swaps, and digit omissions applied to
    `n`, linear functions, `n^e`, `b^n`, `n!`, `prime(n)`, `F(n)`, triangular numbers, and compiled-in native sequences.
  - **`circular` (147):** exact `BigInt` matrix-power trace `Tr(M^n)` for base-`b` circular `n`-digit numbers with
    adjacent digits differing by at most `d`.
  - **`iter` (108):** Reverse-and-Add, RATS, Sort-then-Add, reverse+k, add+reverse, and digit-increment iterations.
  - **`pal` (77):** direct $O(\log n)$ base-`b` palindromes (all, starting with a given digit, and linear transforms
    `(s(n) + c) / k`).
  - **`filter` (39):** direct $O(\log n)$ bijective/base-`k` construction for allowed-digit sets on `n`/`pos`, plus
    filtered multiples, squares, triangular numbers, and run-count congruences.
  - **`concat` (29):** `1..n`, `0..n`, `n..1`, `1..n..1`, and `n` concatenated with `n+k` across bases.
  - **`pow_first` (22):** powers of `b` with a given leading decimal digit.
  - **`frac_base` (17):** fractional base `p/q` representations and digit sums.
  - **`comp` (12):** compositions `A1(A2(n))` of compiled-in native sequences.
- **Direct calculations** for the table evaluator are in `tests/test_digit_table.cpp` (698 checks), and parser tests are
  in `tests/test_digits.py`.
- **Expressions with lists (P9.5.9): 4,094 sequences (`kind = "list"`, 483 KB).** Of the 14,330 to do in the family, 7,005
  have a name or a program that the scripts can read.
  - **The language** is in `src/native/digit_lists.cpp`, which lists its functions at the top. `count(x->x>6,digits(n,10))`
    is a function of n, and `filter(...,from(1))` a list without an end.
  - **`digit_names.py`** has rules for names, such as "Number of i such that d(i) < d(i-1)". **`list_programs.py`**
    translates programs without running them, also those with loops. `fit_search` keeps the first expression that gives
    all known terms.
  - **Also some of P9.5.10 to P9.5.12:** the scripts read all of `DF`, so there are also digit functions of other
    sequences, concatenations and the like among the rows. Count what is left before starting those.
  - **The largest n** is 10^15 if a few numbers of that size take little work, and otherwise what is practical. If a
    program only looks up to a fixed number, such as `range(1,1000)`, the row ends at the last published term.
  - **Left out on purpose:** names that say "conjectured" or "apparently", and loops that give up after a fixed number of
    steps, such as in A061563 (Reverse and Add), because that doesn't prove that there is no palindrome.
  - **Memory:** lists can be too large long before the work is, so all lists together can have 5,000,000 values, and
    lists in lists can be 1,000 deep.
- **Why the others have no row:** about 7,300 have no readable name or program. Of those with an expression, about 900
  take too much work, 800 give wrong terms (often a helper function instead of the sequence), and 250 need a sequence that
  isn't native yet. The next pass over the family picks up the last group by itself.
- **Direct calculations** for the language are in `tests/test_digit_lists.cpp`, and tests of the scripts in
  `tests/test_digit_lists.py`. About 27,000 random expressions, made of parts of real ones, ran without a crash, 4,200 of them with
  the sanitizers.
- **Digit functions of other sequences (P9.5.10): 4,310 sequences total in `kind = "list"` (485.8 KB, +216 over P9.5.9).**
  Of the 14,330 to do in `DF`, 8,066 now have a readable name, factual formula, or program (up from 7,005):
  - **`digit_names.py`** adds name rules for base conversions of `Axxxxxx` (`written in base b`, `octal`, `binary equivalents`,
    `decimal equivalent`), digit sums/lengths/products/reversals/first/last/max/min/counts/binary encodings/run lengths of
    `Axxxxxx`, `k`-adic valuations, fixed points, value-index filters, inverse permutations, square roots, sums of distinct powers,
    `k`-automorphic numbers, and digit/prime/lucky-number concatenations.
  - **`digit_names.formula_suggestions()`** reads factual `%N`/`%F` formulas (`a(n) = Axxxxxx(Ayyyyyy(n±c))` and simple arithmetic
    on `Axxxxxx(n±c)`), skipping conjectured lines (D20). Outer digit-function A-numbers (`A007953`, `A000120`, `A010888`, `A007954`,
    `A051801`, `A055642`, `A070939`, `A004086`, `A030101`, `A000030`, `A010879`, `A054055`, `A054054`, `A007088`–`A007095`, etc.)
    are expanded directly into `BigInt`-safe `digit_lists` expressions so compositions work beyond 64-bit `n`.
  - **`list_programs.py`** adds `RealDigits` support for well-known mathematical constants (`Pi`, `E`, `EulerGamma`, `GoldenRatio`,
    `Sqrt[2]`, `Log[2]` in base 10 and `Pi`, `E`, `Sqrt[2]` in base 2).
  - Additional `DF` sequences referencing `Axxxxxx` from other pending branches will be picked up automatically on the next full
    check.
- **Concatenations and numbers made of given digits (P9.5.11): 4,373 sequences total in `kind = "list"` (493.7 KB, +66 new rows
  on top of P9.5.10).** Of the 14,330 to do in `DF`, 8,138 now have a readable name, factual formula, or program:
  - **`digit_names.py`** adds rules for 10-adic lifting of `k`-automorphic numbers ending in digit `d`, base-`b` lunar arithmetic
    sums `0+1+...+n`, lucky-number digit concatenations (filtering `A000959`), concatenations of `k` consecutive primes, first `n`
    digits of base-`b` juxtapositions converted to decimal, `k`-step Reverse-and-Add and prime-factor-concatenation sequences,
    power-of-10-jumping searches for the next prime or square beginning with `a(n)`, and base-`b` palindrome digit sums for
    `b >= 11`.
- **p-adic digits and lexicographically earliest sequences/permutations (P9.5.12): 4,505 sequences total in `kind = "list"`
  (499.6 KB, +139 new sequences on top of P9.5.11).** Of the 14,330 to do in `DF`, 8,207 now have a readable name, factual formula,
  or program:
  - **`src/native/digit_lists.cpp`** adds quadratic Hensel lifting primitives `padicroot(b,k,p,q,d0)` (solving $q x^k = p$ in
    $\mathbb{Z}_b$, including 2-adic square roots) and `padicpower(b,k,d0)` (solving $x^k = x$ in $\mathbb{Z}_b$, including CRT
    lifting for even $b$ and odd $k$) with divide-and-conquer base-$b$ digit extraction, plus an $O(1)$-lookup `lex(c,x,L)` stream
    for lexicographically earliest sequences of distinct integers.
  - **`digit_names.py`** adds `padic_suggestions()` (covering `Digits of ... b-adic integer ...`, `idempotent b-adic number`,
    `b-adic integer x = ... satisfying x^k = x`, and `b-adic integer x such that x^k = p/q` — 104 `padicroot` and 12 `padicpower`
    rows) and `lex()` / `Axxxxxx`-conjugate permutation rules.
