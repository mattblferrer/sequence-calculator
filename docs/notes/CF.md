# Continued fractions (CF)

## Commands

Continued fractions, such as that of pi, and their convergents use the same expressions as CD. One batch at a time, a
list, or `CF` for the whole family:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata CF-1
python scripts/continued_fractions.py path\to\oeisdata build\native\fit_constants CF-1    # writes web/data/tables/
```

## Notes

- **CF-1: 79 of 100 sequences,** such as A001203, the terms for pi, and A002485, the numerators of its convergents. All
  743,425 published terms match, up to 20,000 for each.
- **The constant is an expression,** as for digits. `continued_fractions.py` reads it from the name. If the entry only names
  the constant, such as Khinchin's, but says which sequence has its decimal expansion, it uses the expression of that one.
- **Which terms are certain:** the calculator has a lower and an upper bound for the constant. It runs Euclid's algorithm
  on both, and keeps the terms that they have in common. No number between them can start with other terms. The tests prove
  5,000 terms of roots and of pi in another way, with whole numbers only.
- **The largest n** is 150,000 for the terms, in about 3 seconds, or less if the constant is slow: 5,820 for Khinchin's. A
  term needs 1.03 decimal places on average. For e, tan(1/k) and tanh(1/k), the terms get larger and larger, so there it is
  40,000 or less. Convergents go up to 20,000, where they have about 10,000 digits.
- **Entries begin with different terms.** Some leave out a first 0, and some convergents begin with 0/1 and 1/0. The table
  says where, such as `numerators -2`.
- **What is left in CF-1:** 21 sequences.
  - Periods of continued fractions, such as A003285, and others that aren't about one constant: 14
  - Cahen's constant, which has a recurrence for its terms: A006279, A006280 and A006281
  - Lehmer's constant, a sum over a recurrence: A002665, A002794 and A002795
  - The Gauss-Kuzmin-Wirsing constant: A007515

## CF-2 to CF-27

- **1,284 more sequences,** all with the same method, so 1,363 of the 2,656. All 6,345,740 published terms match,
  except for 47 in the four wrong b-files below.
- **They need the newest table of constants,** so the step for it comes before the one for continued fractions.
- **"Cf. A014571" is enough** to find the constant, if that sequence has digits and there are at least 30 known digits to
  compare. Many entries don't say that it is the decimal expansion.
- **Equations need a start,** and it comes from the first 30 terms.
- **Mistakes in the OEIS.** Other programs, mpmath and PARI, give the same terms as the calculator:

  | Sequence | What is wrong |
  |---|---|
  | A225572 | b-file: term 378 is 1105, not 110, so a digit is missing |
  | A048296, A065645, A224579 | b-file: the last 14, 13 and 29 terms, because it was made from about 1,000 digits |
  | A078076, A078077, A078086, A078088, A386927 | entry: the last 1, 8, 6, 1 and 1 terms |

  The first four are native, with the definition (D29). The other five aren't.
- **What was left:** 1,293 sequences.
  - Over 1,000 aren't about one constant: periods for sqrt(n), power series of continued fractions, generalized ones, and
    positions or records of terms. The next section has 229 of them.
  - Digits written one after the other, such as Champernowne's constant in several bases: about 40
  - Constants that aren't native yet, such as Feigenbaum's
  - Seven with b-files that are longer than practical: A051007, A062072, A062093, A069285, A076391, A159672 and A230767

## Continued fractions of many numbers

- **108 sequences about sqrt(n)** in `square_roots.cpp`, such as A003285, the length of the period. The next term only needs
  whole numbers. For most statistics, n goes up to 10^14, where a period has millions of terms.
  - **Half of a period is enough** for its length, because it is a palindrome.
  - **Numbers with a given period** come from a congruence: A071296 is the least n where the period of sqrt(n) has n ones
    and then another number, and A351139 the same for 1, 2, ..., n, ..., 2, 1.
- **121 sequences about rational numbers** in `rational_fractions.cpp`: harmonic numbers, (1 + 1/n)^n, (3/2)^n, Bernoulli
  numbers, prime(n+1)/prime(n), all k/n for a given n, and others.
  - **Euclid's algorithm in halves** makes long ones practical: 150,000 digits take 0.2 seconds. The continued fractions of
    constants use it too.
  - **n [n; k, ..., k, n] = [x; ..., x]** (A213648 and similar ones) holds for the first m where n divides a term of a
    generalized Fibonacci sequence.
- **Probably wrong in the OEIS,** so these aren't native:

  | Sequence | What is wrong |
  |---|---|
  | A213893 | 2503 is missing. The least number of 4's for it is 2503, by definition |
  | A213899 | 983 is missing, in the same way with 10's |
  | A091655 | The terms are those for 2, 3, 4, ..., but it starts at n = 1 |

- **Too slow for all published terms,** although the method is there: A069655, A069880, A069887, A070267, A071529, A081837,
  A288184 and A288185 have 10,000 terms with numbers of up to 40,000 digits, or longer periods. A057213 and A138324 need
  e^n and pi^n up to n = 10,000. The last terms of A070903, A071971, A071972, A073098, A091656, A109670 and A336089 are far
  out in a search.
- **More for the same code:** about 520 sequences in NS are numbers k where the period of sqrt(k) has a given length, a given
  number of ones, or a given least or central term.
