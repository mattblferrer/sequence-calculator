# Formulas (FM)

## Commands

The table of formulas for a(n), such as `binomial(2*n,n)/(n+1)`, for one batch or with `FM` for all of them. All of them
take 2.5 hours:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata FM-2
python scripts/formulas.py path\to\oeisdata build\native\fit_formula FM-2    # writes web/data/tables/. A folder at the end makes it a trial
```

After calculations got faster, this looks for a larger n for the formulas in the table, without a new fit. It takes
about 45 minutes:

```powershell
python scripts/formulas.py --largest build\native\fit_formula
```

## Notes

- **FM-1:** 93 of the 100 are native, 86 of them new. All of their terms match the OEIS, b-files included.
- **One method and a table:** 73 of the 86 are a formula as text in `src/native/formula_table.cpp`, such as
  `2*(3*n)!/((2*n+1)!*(n+1)!)`. Two more are rows of generating functions. The other 11 have a few lines each in
  `src/native/formula_functions.cpp`: Bessel functions, counts up to symmetry, records, and lists that a formula would
  repeat for each n.
- **The language** of formulas in n now also has n!, sums and products over k and j, round and ceiling, Stirling numbers
  of both kinds, 2-associated ones, digit sums, and terms of other native sequences, such as `A000040(n)`. The header of
  `src/native/formulas.cpp` lists it all.
- **Real numbers:** inside floor, round and ceiling, a formula can have sqrt, exp, log, sin, cos, tan, sinh, cosh and pi.
  `src/native/reals.cpp` computes them as a center and a bound on the error, and tries again with more digits until the
  result is certain. So `floor(exp(n))` is never wrong where e^n is close to a whole number. It only gets slower.
- **exp(n) for large n** is e^n by repeated squaring times e^r for the rest, with 0 <= r < 1. The series for all of e^n
  took 18 seconds at n = 100,000. This takes 0.4.
- **Time:** at the largest n of each row, under 6 seconds on a cloud machine. Rows with large factorials, such as
  A000139, stop at n = 50,000 to 100,000, because a number on the way passes the limit of 1,000,000 digits.
- **A000805** uses the recurrence of order 15 that the entry states as a fact (Irvine), checked against its b-file.
- **Direct calculations** are in `tests/test_formulas.cpp`, in 10 parts: other series for the real numbers, and trying
  every case for small n, such as all set partitions, all permutations and all 2-colorings of a cube.
- **Left out:**

  | Sequence | Why | Suggested family |
  |---|---|---|
  | A000020 primitive polynomials over GF(2) | needs the factors of 2^n - 1 | FF |
  | A000092, A000223 records of 3-dimensional lattice points | counts up to about 2 x 10^7, too slow this way | VS |
  | A000134 zeros of the Bessel function J_0 | needs a search for zeros, with certain bounds | CD |
  | A000230 first prime gaps of 2n | primes up to 10^18 | PS |
  | A000319, A000329 iterated tan | a recurrence of real numbers | RC |

- **`calculator.wasm`** wasn't built here, because the cloud session has no Emscripten.

## FM-2 to FM-187, from the entries

- **`scripts/formulas.py`** makes the rows for a batch, as `power_series.py` does for SR. `oeis_closed_forms.py`
  translates the formulas for a(n) that an entry states as a fact, from its name and formulas. `tools/fit_formula.cpp`
  keeps those that give every known term, b-files included, and of those the one with the least work. A formula may hold
  only from the second to the fifth term on, as entries often say "for n >= 2": the row then gives those terms. It also
  finds the largest n.
- **What it reads:** sums and products over k and over divisors, `x mod m`, `|x|`, binomials, Stirling numbers, n!!,
  Gamma(n+c)/Gamma(c) as a product, Gamma of whole numbers and halves, `[x]` for floor, sums written as
  `f(1) + f(2) + ... + f(n)`, definitions after "where", such as "where r = sqrt(2), s = sqrt(3)", and names such as
  "Powers of cube root of 2 rounded to nearest integer". Functions such as phi, sigma, mu, prime and Catalan become terms
  of native sequences: A000040(n) for prime(n) is in 819 rows.
- **The language** has more functions for it: `sumdiv(k,n,y)` and `proddiv(k,n,y)` over the divisors k of n, `abs(x)`,
  `sign(x)`, and `root(x,m)` among the real numbers. A row can now have its largest n in the column
  `coefficients`.
- **Work counts follow the time** more closely now. A unit of work is 1 to 10 ns for the formulas tried, where it was 1 to
  120 ns: a product by NTT, a long division, an addition of long numbers and each node of a formula were counted too
  low. A sum of a million numbers of 600,000 digits took 70 seconds, and counted as less than one. `fit_series` uses the
  same counts, so its largest n would come out lower if it ran again.
- **The table has 9,039 rows** for the 18,554 sequences of FM-2 to FM-187, 49 percent, in 521 KB. 198 of them have fewer
  than 8 terms to compare, and the least is 5.

  | Left out | Sequences |
  |---|---|
  | no formula for a(n) that can be read | 5,107 |
  | a formula, but it doesn't give the terms | 3,920 |
  | too much work for all known terms | 416 |
  | too few terms to compare with | 43 |
  | built in already | 16 |
  | gives only the first terms | 13 |

  Most formulas that don't give the terms aren't formulas for a(n), such as a recurrence read in part. Many others use a
  sequence that isn't native yet, such as A053186, so a later run will find more.
- **Of the rows:** about 3,310 have a sum or product over k, 1,561 use other sequences, 1,323 have real numbers, 349 a
  mod and 321 a sum over divisors. 1,579 are quick for every n up to 10^18, and 813 give their first terms.
- **Time:** at the largest n of each row, under 5 seconds on a cloud machine in a random sample of 500 rows of a trial.
  All batches took about 2.5 hours on 4 cores.
- **They go on from the last value** (P11.8, `formula_memory.cpp`). Two thirds of the time was in sums with n in them, such as
  `sum(k=0,n,binomial(n,k)*binomial(2*n+k,k))`, where every binomial was calculated from nothing.
  - A binomial, factorial or power that is close to the last one is reached with a few small factors.
  - A sum or product goes on where it stopped, if only its end changed. That also helps a product inside a sum.
  - The Stirling numbers of one n are kept, and so are terms of other sequences, as a list once there are many.
  - In a range, the next term uses all of that too (`remembering` in `native.hpp`). A list of all terms from the first on,
    as in other families, would be far slower for `2^n-1` from n = 99,000 on.
  - **All 9,149 formulas** still match every published term, 14,439,429 of them. Checking them took 14 minutes, where a
    sample had pointed to 70, and 26 minutes of processor time instead of 117. 60 random ranges took 16 seconds
    instead of 45, and printed the same.
  - **What is still slow:** `binomial(n*k,k)`, because it changes too much from one k to the next.
  - P11.19 made sums and products faster again, see [NOTES.md](../../NOTES.md), "Sums and products in formulas".
  - `fit_formula` still calculates each term alone, because the largest n is for a single term.
- **What could be added:** constants by their A-number, such as `floor(n*A065421)` in Beatty sequences, conditions such as
  "a(n) = n! if n is odd otherwise 0", real powers with real exponents, such as `sqrt(n)^sqrt(n)`, and Gamma of other
  fractions.
