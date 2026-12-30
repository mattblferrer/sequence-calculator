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
  `A008277,1,triangle,,rows 1 1 n 2001000,1,k*T(n-1,k)+T(n-1,k-1)`. None are there yet. That is for P9.8.2. A recurrence or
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

- **For the rest of TR** (26,666 more): about 11,500 of the 26,763 entries have a line `T(n,k) = ...` or a generating
  function of rows or columns. That is the most a script that reads formulas into rows could try, and many of the lines
  are sums or in words. About 670 names are products or inverses of other triangles. Those need references to
  other triangles, which the format doesn't have yet.
