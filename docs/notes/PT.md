# Partitions (PT)

## Commands

Partitions (PT) with a generating function or a formula come from three scripts, and those with a rule for their parts
from a fourth, for the whole family at once and in this order. The first two keep the row with the larger n, and the last
two only do the sequences without a row:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata PT
python scripts/power_series.py path\to\oeisdata build\native\fit_series PT
python scripts/formulas.py path\to\oeisdata build\native\fit_formula PT
python scripts/transforms.py path\to\oeisdata build\native\fit_formula PT
python scripts/partition_rules.py path\to\oeisdata build\native\seqcalc build\native\check_native
```

## Notes

- **PT-1: 87 of the 99 are native,** 75 of them new. All 458,642 published terms of the 75 match, in 64 b-files, and
  `check_native` takes 13 seconds for them (on four cores). Where they are:
  - **The engine, `partitions.cpp`, 33:** a rule such as `parts=1,5,10,25,50` or `parts=k^2;count<=3` says which parts
    there are, how many kinds of each, how often each can be used, how many parts, whether order matters, and whether
    the parts have no common factor. A finite list of parts without a count is a fraction of two polynomials, so a term
    of the coins is a linear recurrence, which goes to n = 10^21 in under 2 seconds (A001300 to 10^100). Everything else is a power series modulo
    many primes, as in `generating_functions.cpp`: exp of a sum without a count, a table by the number of parts with one,
    1/(1 - Y) for compositions, and Moebius inversion for `gcd=1`. The same rules can be rows of `web/data/tables` with
    the kind `partition` (P9.9.7).
  - **Generating functions, 15:** theta(x)^k for 5 to 24 squares, half the partitions that aren't self-conjugate
    (A000701), the stacks of Auluck (A001522, A001523), two
    exponential ones (A000296, A000629), a reversion (A001005), and the bipartite partitions A000291, A000412, A000465
    and A000491, from a sum over the partitions of the black objects.
  - **Partitions into non-integral powers, 12:** sums of x^(1/2) or x^(2/3) up to n. With two parts and square roots,
    A000339 and A000263 are exact formulas with Euclid's algorithm and go to n = 10^6. With three or four parts, the
    last x is counted at once and the others are gone through. With any number of parts (A000135, A000234, A000298),
    each x is k^q s with s free of q-th powers, the whole parts are partitions, and the choices for the smallest s are a
    sorted list that is searched for each choice of the larger ones. Doubles decide unless a sum is within 10^-9 of n;
    then `Real` does, which always can, because roots of different s are linearly independent (Besicovitch).
  - **Sums of 4, 6 and 8 squares** (A000118, A000141, A000143) from the formulas of Jacobi with divisors, and A000925 from
    the primes of n, for any 64-bit n, in `modular_forms.cpp`.
  - **The rest, 11:** A000065, A000070, A001255, A001560 and two Boustrophedon transforms from the partition numbers in
    `partition_counts.cpp`, and A000680, the Bessel polynomials at 1 and 2, A001144 and A000630 in
    `partition_sequences.cpp`.
- **The largest n** is where a term takes 1 to 7 seconds here: for example 40 for A000298, 1,000 for A000158, 150,000 for
  p(n) and those from it, and none for the coins.
- **Direct calculations** are in `tests/test_partitions.cpp`, in 16 parts: tables of ways one part after the other,
  exactly to 600 and modulo 10^9 + 7 to 12,000, beyond the b-files of 10,001 terms. Partitions, compositions, towers and
  sums of roots one by one for small n, Lagrange inversion, Jacobi's formulas against convolutions at n = 100,000, the
  pairs of square roots with integer square roots at n = 8,000, and rules that aren't rows, against an enumeration.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000293, A000334, A000390 | solid partitions and those in more dimensions: there is no formula, only counting |
  | A000333 | sums of square roots with any number of parts, which may repeat: the search goes through each choice of the larger s, and the b-file goes to a(50) = 1.6 x 10^13 |
  | A000341, A000348 | pairs with a prime sum: permanents of 0-1 matrices of size n |
  | A000569, A001130 | graphical partitions: degree sequences of graphs, counted one by one |
  | A000784, A000785, A000786 | symmetric plane partitions, which need counts of other plane partitions by their size. A000784 may be A005987 - A048141 |
  | A000980 | the b-file goes to n = 1,668, which needs the coefficients of the product of (1 + x^k) for k up to n, of degree 1.4 million, with numbers of up to 1,000 digits |

- **The other batches, first pass (P9.9.2): 3,188 of 11,343 are in the table,** from what entries state: 2,030 from a
  generating function (`power_series.py`), 913 from a formula (`formulas.py`), and 245 from a formula with other sequences
  in the table (`transforms.py`). All of the about 10.58 million published terms match, and 2,090 of the sequences have a b-file. The
  slowest list, of A342337, takes 33 s on its own, of the 60 s that `check_native` allows. Checking all of them takes about
  25 minutes on 4 cores.
  - **`at(n^2, f)`** is new in the language of generating functions: the coefficient of x^(n^2) in f, such as the
    partitions of n^2 into squares. Positions go up to 10^7.
  - **Products move along.** In `sum(n=1,x^n/product(k=1,n,1-x^k))`, every term used to start its product again. Now it is
    multiplied by the next factor, and divided by the ones that the bounds leave behind, one pass each. For x^n P(n), only
    the coefficients of P(n) that count are calculated. That made 150 more sequences fast enough for b-files of 10,000 terms.
  - **Read now:** Iverson brackets, `Product_{n in A007916}`, sums over powers of primes, `where p(j) is the j-th prime`,
    `f_k(x)` for a product, and gcd of several numbers. Lines that only conjecture a formula aren't used.
- **Left out of that pass,** by what is in the way:

  | How many | What |
  |---|---|
  | about 5,100 | no generating function or formula that can be read. Most are rules for the parts (P9.9.7) or conditions on the whole partition (P9.9.8) |
  | about 190 of these | `[x^n y^k]`, the partitions into exactly k parts, which the engine can count (P9.9.7) |
  | about 870 | only a formula with a sequence that isn't native, such as A000041(n) - A240218(n). They get easier with each pass: run the steps again |
  | about 200 | too much work to reach the end of the b-file: several nested sums, or coefficients of x^(n^2) in products that depend on n |
  | 39 | positions such as 5^n, where the engine would have to jump with a linear recurrence |
- **Rules for the parts (P9.9.7): 1,748 are in the table,** from `partition_rules.py`, if it runs on the tables without the
  rows of P9.9.2. At most 1,085 of them have no row from that pass, and the next full check keeps its rows for the others.
  All of their about 7.4 million published terms match.
  - **`oeis_partitions.py` reads names,** such as "Number of partitions of n into at most 5 distinct squarefree parts". All
    words have to be read, because one that is left over could be a condition. About 1,870 of the 11,343 names can be.
  - **A name can mean several rules:** whether a square can be 0, or the partition of 0 counts. The script tries these in
    turn, first on the terms in the entry, which takes seconds, and then on the b-file. It allows 20 s instead of the 60 of
    `check_native`, because rows close to the limit pass or fail by how busy the computer is, such as A333048.
  - **New in the engine:** sets joined by `or`, `not`, `where` and `and`; formulas for the parts, their kinds, how often each
    is used and how many there are; parts that are the terms of another sequence; the least or greatest part; positions such
    as `of=n^2`; and compositions where a part can be used only some number of times.
  - **If n only says how large the parts can be,** such as the partitions of n^2 into parts up to n, one pass over the parts
    gives all terms of a list, because each term is ready when its last part is there.
  - **Far numbers such as 10^n:** the partitions into powers of b take about log n steps, which also works for
    2^(2^n). Parts up to n use the method of Bostan and Mori modulo many primes, which halves the number each time.
- **Left out of that pass:**

  | How many | What |
  |---|---|
  | 24 | the end of the b-file takes too long, see `TOO_SLOW` in the script. Most are partitions of n^2, 2^n or similar numbers. The formula of Hardy, Ramanujan and Rademacher would give p(n) for those |
  | 110 | have a rule, but not all published terms. The script lists them with the reason: about 40 give other terms, so the name means something else or the entry may be wrong, 23 need a sequence that isn't native yet, such as the brilliant numbers (A114325), 20 a number that is too large, 15 more than 20 s, and 10 a rule that the engine can't combine yet, such as compositions by their least part (A103419) |
  | 13 of these | A161268 to A161280, Lucas numbers where each part is there at least m times: the published terms are 0 for n from m to 2m - 1, although n ones are such a partition, such as 1 + 1 for n = 2 in A161268. Probably mistakes in the OEIS |
  | the other names | conditions on the whole partition (P9.9.8), set partitions (P9.9.9), sums of different kinds of numbers and totals (P9.9.10) |
