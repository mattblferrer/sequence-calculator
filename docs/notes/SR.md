# Power series (SR)

## Commands

Get the b-files of the batch with `fetch_bfiles.py` first:

```powershell
python scripts/power_series.py path\to\oeisdata build\native\fit_series SR-2      # one batch, A002288,A007332, or SR for all; writes web/data/tables/
python scripts/power_series.py path\to\oeisdata build\native\fit_series SR-2 build\trial\tables    # a trial, in another folder
build\native\check_native --tables build\trial --only A001908,A001934                       # the script prints the whole list
```

The whole family takes about 3 hours. If that is interrupted, the same command goes on where it stopped: long runs keep
their results in `reference/fitted/`. A `fit_series` that was built from other code starts over.

## Notes

- **SR-1:** 95 of the 100 are native, 91 of them new. All of their terms match the OEIS, b-files included.
- **One method and a table:** a row has the generating function as text, such as `exp(x*exp(x))`, and 64 of the 91 are
  such rows. Three more need a few lines for their series, and one is a fraction. The other 23 have a formula for a(n).
- **How it calculates:** modulo primes just below 2^30, one after the other, so no coefficient is ever long. Then it puts
  the whole number back together (`whole_numbers` in `src/native/modular_series.cpp`). It stops when three more primes
  change nothing. By chance, that would happen too early about once in 2^90 numbers, so it isn't a proof.
- **Time:** at the largest n of each row, 0.1 to 8 seconds on a cloud machine. That is n = 1,500 to
  6,000 for most exponential ones, and 1,000,000 for powers of eta.
- **Left out, because they aren't power series:**

  | Sequence | Suggested family |
  |---|---|
  | A000425, A000426 coefficients of ménage hit polynomials | FM: sums of factorials and binomials |
  | A001171 swap moves for traveling salesman tours | FM: a double sum of factorials |
  | A001466 greedy Egyptian fraction of Pi - 3 | TF, where A001467 and A006487 are, or GR |
  | A001664 coefficients of converging polynomials | RC: a recurrence in two variables |

## Equations, and reading the entries

- **The language** of a row can now have equations, such as `solve(A=1+x*A^3,1)`: the series A for which this holds, and
  what it starts with. It also has more functions, products, sums over k, theta functions and terms of other native
  sequences. `src/native/generating_functions.hpp` lists all of it.
- **How `solve` works:** Newton's method, which doubles the number of coefficients each round. That needs the slope: how
  the equation changes with A. A(A(x)), derivatives and integrals have none here, so those equations are solved one
  coefficient after the other, and so are short ones, where that is faster. An equation that doesn't determine A is an
  error. See "Equations, one coefficient after the other" in `NOTES.md`.
- **`scripts/power_series.py`** makes the rows for a batch. `oeis_series.py` translates the generating functions that an
  entry states as a fact, from its name and formulas. `tools/fit_series.cpp` keeps those that give every known term, and
  of those the one with the least work. It also finds out which coefficient a(n) is, and the largest n. That limit counts
  the work, not the time, so it is the same on every computer.
- **When it leaves a sequence out:** fewer than 8 terms, a polynomial that only lists the terms, or several choices of
  coefficients that differ after the known terms.
- **Formulas that depend on n:** a row with an `N` in it, such as `product(k=1,N,1/(1-k*x))`, has another series for each
  term. `[x^n] f(x)^n g(x)` doesn't need that, because Lagrange's formula gives one series for all terms.
- **Conditions such as** `[x^n] A(x)^(n+1) = (n+1)^n` are written `zero(...)`, which finds A one coefficient after the other.
- **Sequences in formulas** that aren't native are replaced by their own generating function, from the tables or from
  their entry. That one only has to give the terms in its entry, because the terms of the final row are all compared.
- **Where a sum ends:** after 16 terms that are 0 because the powers of x are too high. It used to count all terms that are
  0, so `sum(n=1,A010051(n)*x^n)` ended at the gap between the primes 523 and 541, and gave 0 for 541. No row in
  `web/data/` had such a sum.
- **Too much work:** all known terms together may take about 25 seconds.
- **As a test of the fit,** one term was changed in each of 698 sequences, and then none of them got a row.

## All batches

- **18,565 sequences of SR got a row,** and with those from SR-1 that is 78 percent of the family. All batches ran
  together, because a formula can use the sequence of any other. The rows take 1.3 MB in `web/data/tables/`.
- **1,390 sequences moved to other families,** with `docs/to_finish/sr-rest.txt`. They aren't power series, but their
  names have words such as "expansion of n": 641 to TF, 588 to DF, 80 to FF, 48 to CD and 33 to GR.
- **About 5,400 are left,** so most batches aren't complete:

  | Why | Sequences |
  |---|---|
  | No generating function that the script can read | 2,915 |
  | Too much work | 1,042 |
  | The formula has a sequence that isn't native and has no row | 432 |
  | The formula doesn't give the terms, often because the script misunderstood it | 319 |
  | An equation that can't be solved one coefficient after the other | 230 |
  | Powers such as 1/x are left over | 120 |
  | A sum such as `sum(n=0,(1+x)^(n^2)/2^(n+1))`, where each coefficient is an infinite sum | 89 |
  | Other reasons, each for fewer than 100 | about 230 |

- **What can't be read** mostly needs new algorithms: theta series of lattices such as A_n, or of a quadratic form that is
  given as a matrix (about 100, they need a count of vectors), constant terms of products (about 50), McKay-Thompson
  series and mock theta functions. Many others only describe their series in words.
- **No single sequence holds up many others** of those whose formula has a sequence without a row.
- **Dirichlet series** of the form Product over all n >= 2 of a power series in 1/n^s are `dirichlet(n=2,f)`, where f has
  the series of one factor. **Remainders** such as "a(n) mod 3" are `mod(f,3)`, only around a whole formula, because the
  coefficients have to be exact until then.
- **Modular forms** are read by name: Eisenstein series E_2 to E_24 and their derivatives, Delta and j. A series that
  starts below x^0, such as j, is multiplied by a power of x, and the row has the shift.
- **Lattices** with a known theta series are in `scripts/lattices.py`, by name, such as D_n, E_8 or Leech. Their roots too.
- **Other ways to write a series** that the script reads now: sums and products that go on with "...", inverse Euler
  transforms of formulas and named sequences, differential equations with `A'(x)`, `sigma(n,k)` and `mod(k,3)`.
- **Long sums and products are calculated in x^n.** The term of `product(n=1,1/(1-x^n)^n)` for n = 100 only has powers of
  x^100, so it has 100 times fewer coefficients. All terms together take about n log(n) steps instead of n^2. That
  added 353 sequences that were too much work.
- **Sums and products of numbers go on from the last one.** `product(k=0,n-1,3/2+k)` started again for each n, and those
  steps weren't counted as work. So A006633 was allowed to n = 1,000, which took over a minute. Now it takes 1 second.
- **Binomials and factorials are calculated modulo p,** also above the number of coefficients. As exact numbers, they took
  up to 19 times longer, and weren't counted either. Of 1,000 random rows, all but one now take 1 to 5 nanoseconds for
  each unit of work here.
- **Theta functions** have many ways to be written, such as `theta_3(q)` without a variable, or `theta_2` with q for q^4.
  Reading those added 124 sequences.
- **`check_native` computes few terms alone,** as for the constants, because one term of a series takes as long as the list
  of all of them. It still compares every term. That takes 1 to 3 minutes for 1,500 sequences instead of 8 to 30.
- **The calculator has to get to the end of the b-file.** `fit_series` only sees its first 20,000 terms, and
  `check_native` compared all terms from one calculation without looking at the largest n of the row. So A291748 would
  have passed or failed by chance: its row stops at n = 50,000, and its b-file at 100,000. Now `power_series.py` leaves
  such a sequence out, and `check_native` fails it.
- **Four sequences are left out by hand,** because one term takes about a minute, and `fit_series` counts only a fifth of
  that work: A206851 and A228905 have binomials such as binomial(n^2, k^2), and A321429 and A321432 are products over
  three numbers. All terms of any other row take at most about 35 seconds, and `check_native` stops at 60.
- **What could be added:** theta series of any quadratic form, by counting vectors, McKay-Thompson series (they need the
  formulas for each class), and systems of equations with several unknown series.
