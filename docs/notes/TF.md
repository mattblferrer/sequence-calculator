# Transforms of other sequences (TF)

## Commands

The table of sequences made from others (TF), such as `sums(A000203)` for the partial sums of A000203, one batch at a
time or with `TF` for all of them. The others have to be native already, so do this after the tables of the other
families. TF-1 takes a minute, and the whole family 2 hours. If that is interrupted, the same command goes on where it
stopped, unless the tables have changed since:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata TF-1
python scripts/transforms.py path\to\oeisdata build\native\fit_formula TF-1    # writes web/data/tables/. A folder build\trial\tables at the end makes it a trial
```

## Notes

- **TF-1: 96 of the 100 are native.** All 103,237 published terms match, almost all in 79 b-files. 77 are rows of the
  table (`kind = "transform"`, 6 KB), which `scripts/transforms.py` makes in a minute, and 19 are in C++. The batch is a mix,
  because it has the oldest entries: few names say "partial sums of", and most formulas are from
  `scripts/transforms_by_hand.py`.
- **Two kinds of rows,** explained in `src/native/transforms.cpp`:
  - **A formula with terms of others,** such as `A000111(n+1)-2*A000111(n)`. This is the language of FM, which can now have
    sequences from the tables too, and not only those in C++. Also new are `numerator(x)` and `denominator(x)`.
  - **A transform of whole sequences,** such as `sums(prepend(skip(A001037,2),1))`. There are 18: sums, products,
    differences, sections, convolutions and their inverse, the binomial and boustrophedon transforms, the sequences that one
    of these shifts, positions, records, complements and inverse permutations. A new one needs a function and a line in the
    list `TRANSFORMS`.
- **Rows can need other rows,** also in other files. The engine first asks for all tables that a sequence needs, directly or
  not, and refuses a circle. A sequence is only as proven as those that it is calculated from. `transforms.py` works in
  rounds: a row that needs another one of TF gets its turn after that one.
- **Speed:** `skip`, `every`, `prepend` and `differences` calculate a single term from a few terms of the other sequence, so
  their n can be as large as there. The others need the list from the start: sums go up to 5 million terms, triangles to
  n = 2000, and convolutions to 3000 or 7000. A search such as `positions` doesn't know how many terms it needs, so it
  doubles their number, and at the end of the other sequence it finds the last one that it can still use.
- **The seating problems (A000033, A000159, A000181, A000185, A000222, A000270, A000386, A000450)** count the permutations
  with 2 to 5 of the i at i or i + 1. The entries only point to columns of A058087 and A058057, so their polynomials are
  written out.
- **In C++:** `transform_functions.cpp` has 12, and the others are where their algorithm was already: A000250 with A000666
  (CT) in `structure_counts.cpp`, which are graphs with loops, A000705 and A001092 in `factor_searches.cpp`, A002177 to
  A002179 in `factor_sequences.cpp`, and A002286 in `power_series.cpp`.
  - **A001177, the first Fibonacci number that n divides,** goes to n = 4 * 10^18 at once: the place for p^e divides
    (p - (p/5)) p^(e-1), so it takes primes away from that for as long as p^e still divides F(k).
  - **A002179(n) is for n - 1 points,** although its name and its two relatives say n: it starts with C(1,2) = 0, C(2,2) = 1
    and C(3,2) = 3. So the offset of the entry is one too large. All terms are right otherwise.
- **Direct calculations** are in `tests/test_transforms.cpp` for the transforms and for C++, and in
  `tests/test_transforms_by_hand.py` for every formula by hand, by counting or with another recurrence or series. Most go to
  60 terms or further than the b-file. These don't: A000618 (to 4 variables), A001461 (to n = 16), A000116 and A000117 (to
  n = 31), and A000036 and A000323 (to a radius of 500), which need many cases to be counted.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000232 where the rows of Gilbreath's triangle stop being small | the b-file needs primes up to about 5 * 10^13 |
  | A002091, A002092 records for odd numbers as 2p + q | the last terms need a search up to 10^13 |
  | A002046 larger numbers of amicable pairs | the b-file has 415,523 of them, up to 18 digits |

  A000092 (FM), the radii for A000413, is also left out: its b-file goes to 79,858,350, and this algorithm to about
  1.5 million in the time.

## The whole family (P9.7.2)

- **3,979 of the 29,794 sequences have a row,** 3,902 of them new, with 235 KB in total. 3,424 are
  formulas, and 555 are transforms: 132 positions, 128 sums, 91 differences, 59 sections, 27 binomial transforms, and the
  rest. 1,257 rows don't need another sequence, because the entry also has a formula without one.
  `transforms.py` takes 2 hours for them on 4 cores, and the b-files are another 14,970 downloads.
- **Three mistakes in `transforms.py` are fixed.** A sequence that had to wait for more than one round, because what it needs
  was itself waiting, was forgotten: 9 were lost that way. And the answers that are kept for an interrupted run didn't
  depend on the tables, so the full check would have used answers from before other sequences became native. And a largest n
  could be before the end of a very long b-file, as for A165582 and A165587.
- **Left out:**

  | How many | Why |
  |---|---|
  | 17,008 | nothing that the script can read. 13,708 of them have another sequence in their name, see P9.7.3 to P9.7.6 |
  | 7,538 | need a sequence that isn't native yet, and 6,623 of them only one. See P9.7.7 |
  | 1,125 | what was read doesn't give the terms: often a part of a longer definition, or a fraction of which the entry only has the numerator |
  | 84 | too much work |
  | 60 | other reasons, such as 35 that give the first 60 terms but not all |

- **The sequences they wait for** are mostly in TF itself (1,916 of the 7,538), then in VS (768), FM (594), UN (573), NS
  (560) and FF (539). No single one holds up many: A000668, the Mersenne primes, is first with 23.
- **The 35 that only give the first terms** are no mistakes in the OEIS as far as checked. In 21 of the 26 looked at, a
  sequence is asked for its term at a very large n, such as A007814(A000041(n)), the exponent of 2 in a partition number.
  The sequence could give it, but the language of formulas only allows an n below 2^63 there. Allowing larger ones is a
  small change for P9.7.6. In 2, the other sequence ends too early, and 3 were too slow to tell.
