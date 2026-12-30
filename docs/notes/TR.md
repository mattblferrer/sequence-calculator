# Triangles and arrays (TR)

- **TR-1: 92 of the 97 are native.** 9 were before, and 83 are new. All 601,889 published terms of the new ones match, and
  74 of them have b-files. `check_native` takes 6 seconds for them.
- **Most are two texts,** a layout and a formula, explained in `src/native/triangle_formulas.hpp`:
  - **The layout** says which n and k the terms have: `rows 1 0 n-1`, with ends that can depend on n in any way, or the
    antidiagonals of an array, `down 0 0` from the first row and `up 0 0` from the first column. If the sizes of the rows
    grow in steady steps, as n, floor(n/2) or n + 4 - n%4 do, a term is found without the rows before it, so antidiagonal
    10^9 is no problem. Otherwise the rows are added up.
  - **The formula** is one in n and k from the same language as the family FM, a recurrence with other entries such as
    `k*T(n-1,k)+T(n-1,k-1)`, or a coefficient of a power series such as `n![x^n](exp(x)-1)^N/N!`, where N is the other
    index. T is 0 outside of the layout. A recurrence keeps only the rows that it can still reach, and fills a row from
    the right if an entry needs its right neighbor.
- **`triangle_table.cpp`, 74:** 69 with a layout, and 5 that are only printed as a triangle and have a formula in n alone,
  such as A000267.
- **`triangle_functions.cpp`, 9:** the Wythoff array, Farey and Stern-Brocot fractions, digits (A007376), numbers from
  repeated phi (A005239), Wythoff's queens (A004481), M-sequences (A007723) and permutations with p(i) - i in 0 to k - 1
  modulo n (A008305).
- **In tables too:** `web/data/tables` can have the same texts, with `kind = "triangle"`:
  `A008277,1,triangle,,rows 1 1 n 2001000,1,k*T(n-1,k)+T(n-1,k-1)`. `scripts/triangles.py` makes them, see below. A recurrence or
  a power series needs a largest n there.
- **The largest n** takes up to 4.4 seconds (A001100), and most take under 2. Recurrences are the slowest, because they need all the
  rows before. A005239 ends at n = 10,000 and A008305 at row 24, because these are searches.
- **The reading order is easy to get wrong.** Many entries only say "by antidiagonals". The first 7 terms of A008307
  fit both ways, and the 8th decides it.
- **Direct calculations** are in `tests/test_triangles.cpp`, in 17 parts. Permutations, set partitions, trees and orders are
  counted one by one, exponential series by the block that has n, orthogonal polynomials by their expansion of (2x)^n, and
  fractions by a sort. Layouts are compared with a plain list, also far out.
- **Left out:**

  | Sequences | Why |
  |---|---|
  | A001265, A001269, A001270, A001271 | Prime factors of 2^n - 1, 2^n + 1, 10^n - 1 and 10^n + 1. The b-files need full factorizations of numbers whose factors have up to 135 digits |
  | A001009 | Normalized Latin rectangles. The b-file goes to row 12, which is a research calculation |

- **The pass for formulas (P9.8.2): 7,634 of the other 26,666.** `scripts/oeis_triangles.py` reads closed forms, sums and
  recurrences for T(n,k) from the names, formulas, and the Mathematica, PARI and Maple lines. `fit_triangle` tries each with
  the layouts that the entry suggests, and keeps the one that gives every known term, also of the b-file. About 1,500 of them
  are recurrences.
  - **Borders** such as `T(n,0) = 1` are only kept if the formula is wrong without them.
  - **Other triangles** in a formula, such as `A028246(n,k)`, are replaced by the formula found for them, so the script goes
    through the entries that are left over again. The same goes for helper functions in programs.
  - **Fractions:** entries with the keyword `frac` often give a formula for the fraction only, so `numerator(...)` and
    `denominator(...)` of it are tried too.
  - **The largest n** may take a quarter of the work that SR allows, and a tenth of FM, because the search for it takes most of the half hour that
    the whole family needs.
  - **Exactly whole real numbers,** such as `floor(sqrt(2)*sqrt(2))`, can't be rounded with any number of digits. The
    calculator now gives up once 9,000 digits after the point are all 0 or all 9. Before, it went on until its limit.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 14,600 | No formula that can be read: only words, generating functions, polynomials, or helper recurrences. See P9.8.3 to P9.8.8 |
  | About 4,300 | The formulas that can be read don't give the terms. Most are for something else, such as the polynomials or the row sums, or for another triangle |
  | About 140 | Too much work, numbers that are too large, recurrences that need a later entry, or only right for the first terms |
  | A194595, A197653, A197654, A197655 | Their formulas fit all terms, but the entries say that they aren't proved in general |
