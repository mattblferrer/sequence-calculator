# Multiplicative functions (MU)

## Commands

The table of multiplicative functions comes from the clone of `oeisdata`, for the whole family at once. It takes 3
minutes, leaves the lines of other tables alone, and prints which sequences are in it, for `check_native` and
`families.py`:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata MU
python scripts/multiplicative.py path\to\oeisdata build\native\fit_multiplicative    # writes web/data/tables/
```

To try it without changing `web/data`, copy `web/data/tables` to a folder `trial\tables`, add that at the end of the
last command, and check it with `check_native --tables trial --only ...`.

## Notes

- **P9.2 covers all 3,009 sequences that are left in MU:** 135 are in the code, 2,856 are lines of a table with a formula
  for a(p^e), and 18 are power series. All of their terms match the OEIS, b-files included, except in the b-file of
  A357975, which is wrong. See below.
- **Size:** the table takes 195 KB for the whole family.
- **Where the formulas come from:** `oeis_multiplicative.py` reads 2,403 of them from the entries. It only uses a
  sentence that it understood completely, and none that the entry calls a conjecture. If two of them give every known
  term but differ after those, neither is used. That didn't happen.
- **By hand:** `multiplicative_by_hand.py` has the other 442, each with its source. Most are stated in the entry in words
  that the reader doesn't know, or are the definition itself. 50 are derived by counting, such as the solutions of an
  equation mod n. They have the status `derived` in the table, so that the page doesn't say that the OEIS lists the
  formula. `tests/test_multiplicative_by_hand.py` compares those with a direct count.
- **A language of its own:** `multiplicative_formulas.cpp` has its own reader and fractions, instead of those in
  `formulas.cpp`, because P9.1 changes that file. They could be merged later.
- **The last 202,** after the first table:
  - **12 counted here:** the solutions of x^k + y^k = z^k mod n for k = 3 to 10, and of 3 to 5 other sums of powers,
    such as x^3 + y^3 + z^3 = 1 (A254073). `count_diagonal` in `multiplicative.cpp` counts them mod p by the classes
    of k-th powers, in about p steps, and lifts them to p^e (Hensel). `tests/test_multiplicative.cpp` lists all
    solutions instead, beyond the b-files too. Each gets to n = 10^7 in 0.1 seconds.
  - **18 cusp forms,** such as A002288 and A030210, are rows of the table of power series from P9.1. `power_series.py`
    read 17 of them, and A226010 is written by hand. A279371 has a formula instead: its name, in terms of A006571.
  - **10 more formulas by hand,** for A031366 and A300382 from the Euler products in their programs, A349867, A354202
    to A354206 and A366643.
  - **147 moved to other families,** with `docs/to_finish/mu-leftovers.txt`. 111 of them aren't multiplicative
    functions: their name starts with "Multiplicative" or "Additive", such as orders mod n, persistences, digital roots
    and encodings. The other 36 are, but would be computed in another way: with a sequence that isn't native yet (TF),
    by counting groups, matrices or residues (CT), greedily (GR), as a maximum (VS), or with nim arithmetic (DF).
  - **14 too hard** (`x-hard` in the ledger, so not on the checklist):

    | Sequences | Why |
    |---|---|
    | A065501, A364847 and A086768, conjugacy classes in SL(2, Z/n) and GL(3, Z/n) | No formula for prime powers is known, and listing the classes only works for small n |
    | A066060 nilpotent groups | a(p^m) is the number of groups of order p^m, which is only known for small m |
    | A248107 affine Mendelsohn triple systems | Only a conjectured formula, and the terms come from listing the systems |
    | A331140 to A331143, coincidence site lattices and modules | Their Dirichlet series are in papers, not in the entries |
    | A325709, A353397 and A357979 | They need prime(k) for numbers k far beyond what A000040 can do, such as prime(21!) |
    | A389084 and A389085 | They need A130789, whose order of the primes is only known to be right for primes below 10^18 |
- **Probably wrong in the OEIS:**
  - A357975: the b-file has 1 at n = 233, 239, 241, 251 and so on. By the definition, a(233) = 97, because 233 is
    prime(51) and 97 is prime(25). The entry says that a(prime(n)) = A109763(n-1), and A109763(50) is 97 too. All 4,655
    wrong terms are what comes out if the primes above 229, the 50th, are left out. So the definition is used (D24).
  - A398964: "for primes p >= 5 and k >= 2, a(p^k) = p^(2k-2) (p^2+p-1)" is wrong for p = 1 mod 3 and k >= 4. A direct
    count for 7^4 gives 7,882,483, not 6,470,695. The table has a formula that agrees with the count. No published term
    is that far.
  - A098513: the "multiplicative rule" is wrong for powers of 31. The b-file is right: a(961) = 961, not 992.
  - Misprints in formulas, where the terms show what is meant: A045771 (a(2^p) for a(2^e)), A053381, A113261, A258260 and
    A386470 (A048760 for A000196).
- **Slow ones:** counting the points of an elliptic curve takes p steps, so those stop at 10^7, and so do the formulas
  that list the primes 4k + 1.
- **Many terms at once:** each a(p^e) is only calculated once, in a list of all terms or by remembering it (P11.21). See
  [NOTES.md](../../NOTES.md), "Factoring and multiplicative functions".
- **`calculator.wasm`** grew from 762 KB to 837 KB.
