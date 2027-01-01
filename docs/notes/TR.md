# Triangles and arrays (TR)

## Commands

The table of triangles and arrays, with formulas and recurrences for T(n,k) such as `k*T(n-1,k)+T(n-1,k-1)`, and
generating functions, in one variable for their rows and columns or in two for all of T(n,k), and entries of other
triangles such as `sum(m=k,n,A007318(n,m)*A008277(m,k))`, and programs with helper functions, for one batch, a list, or `TR`
for the whole family. That takes about two hours. An interrupted run goes on where it stopped, as for power series:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata TR
python scripts/triangles.py path\to\oeisdata build\native\fit_triangle TR    # writes web/data/tables/. A folder at the end makes it a trial
```

## Notes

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
- **Direct calculations** are in `tests/test_triangles.cpp`, in 20 parts. Permutations, set partitions, trees and orders are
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

- **The pass for generating functions in one variable (P9.8.3): 917 of the other 19,032.** `scripts/triangles.py` tries them
  after the formulas, for the entries that no formula fits. `scripts/oeis_triangle_series.py` reads them from names,
  formulas, comments and programs: of rows, columns and polynomials, `[x^k]` of something, and Riordan arrays (also
  exponential, inverse, double, and almost-Riordan ones).
  - **What a line is about** is often only said in words, so the script writes it for rows, columns and other exponents, and
    `fit_triangle` finds out which it is. It calculates the coefficients modulo a prime for that, once for all layouts. The
    formula it keeps is then compared with every known term.
  - **The length of the rows** of polynomials often isn't in the entry. `fit_triangle` finds a formula for it from the
    degrees, such as `floor((n^2+n-5)/2)`, which has to hold for four more rows than are known.
  - **New in the language:** another exponent and line, `[x^(n*k),N=n]`, and another value under a condition, which can be a
    series too: `if(k=0,[x^n,N=0]1/(1-3*x),...)`. Most arrays that need one have another first column. The usual ones, such
    as 1, 0, 0, ..., are tried even if the entry doesn't state them, because they are compared with the terms anyway.
  - **Special polynomials,** such as those of Chebyshev, Hermite and Laguerre, are written as sums.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 13,600 | No formula for T(n,k) and no generating function in one variable that can be read. See P9.8.4 to P9.8.8 |
  | About 4,400 | What can be read doesn't give the terms, neither the formulas nor the generating functions. Many are for something else, such as the row sums, or satisfy a functional equation |
  | About 180 | Too much work, often because of a long b-file, numbers that are too large, a function that the calculator doesn't have, recurrences that need a later entry, or only right for the first terms |

- **The pass for generating functions in two variables, and polynomials given by a recurrence (P9.8.4): 1,249 of the other
  18,115.** `scripts/triangles.py` tries them last. `scripts/oeis_triangle_pairs.py` reads them from formulas, comments and
  programs. 1,179 are series such as `[x^n*y^k]1/(1-x-x*y)`, 169 of these with an equation, and 70 are recurrences for
  T(n,k).
  - **How it calculates them:** `src/native/two_variables.cpp` puts numbers in place of y, modulo a prime, so that a series in x
    alone is left, and everything that works for one variable works here too, also roots, equations and `(1+x)^y`. The
    polynomial in y for each power of x follows from its values at roots of unity. One more place shows whether there were
    enough of them.
  - **Arrays** have infinitely many y for each power of x. With x y in place of y, there are only finitely many, so T(n,k) is
    `[x^(n+k)*y^k]` then.
  - **Polynomials defined together,** such as `u(n,x) = u(n-1,x) + x*v(n-1,x)` with another line for v, have a fraction as their
    generating function if the coefficients are constant. It follows from the linear equations. Other linear recurrences,
    also with derivatives, become one for T(n,k).
  - **What the variables mean** is often only said in words, so the script writes all usual ways, and `fit_triangle` finds out
    which it is. It calculates the rows of a series only once for all of them.
  - **The length of the rows** can now also grow like a square root, such as `floor((sqrt(8*n+1)-1)/2)` for partitions into
    different parts, start with several equal ones, or have a period. These need 32 rows, so that they aren't just luck. This
    helps P9.8.3 too. With the formulas that other families' scripts learned to read since, the full check adds 938 for it.
  - **One term takes as long as all up to it,** because the values for many y give every row. A201922, connected graphs, is the
    slowest: 9 seconds for its last known term.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 12,400 | Nothing that can be read: no formula, generating function or recurrence. See P9.8.5 to P9.8.8 |
  | About 4,200 | What can be read doesn't give the terms. Many are for something else, or need a sequence that isn't native yet, such as A003319 for A059438 |
  | About 210 | Too much work, numbers that are too large, a function that the calculator doesn't have, recurrences that need a later entry, or only right for the first terms |
  | A few more | Equations with the series at another place, such as A(x^2,y^2), Euler transforms in two variables, and numerators or denominators of fractions |

- **The pass for triangles made from others (P9.8.5): 817 of the other 16,864.** `scripts/triangles.py` tries them last,
  because the triangles that they are made from can be ones that the same run finds. So it goes over them again until there
  are no new ones. `scripts/oeis_triangle_relations.py` reads products, powers, inverses, mirror images, differences, partial
  sums, signs and shifts from names, comments, formulas and programs. About 230 are products, 170 are moved, mirrored or
  transposed, 110 are inverses, and most of the others are formulas with entries of other triangles.
  - **New in the language:** `A137276(n,k)` is an entry of another triangle or array, and 0 outside of it. n and k count as in
    the layout of that one, not as in its entry. The layouts of compiled-in ones are in `src/native/triangles.cpp`.
    `fit_triangle --layouts` lists all of them.
  - **No matrices are stored.** A product is `sum(m=k,n,X(n,m)*Y(m,k))`, and an inverse is a recurrence with T(m,k) for the
    earlier rows, divided by the entry on the diagonal. A sequence without a layout is a matrix with its terms on the diagonal.
  - **Which matrix is meant** often isn't clear, such as whether A000012 is the triangle of ones, or whether the product is the
    other way around. The script writes all usual ways, and `fit_triangle` compares them with every known term.
  - **"Unproven" is passed on:** a triangle made from an unproven one is unproven too.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 13,600 | Nothing new that can be read |
  | About 2,400 | What can be read doesn't give the terms |
  | About 70 | Numbers that are too large, too much work, too few terms, or recurrences that need a later entry |
  | Of these, about 50 | Kimberling's fusions and fissions of polynomial sequences, which need the rows of both as polynomials |
  | Of these, a few | Matrix logarithms, triangles with their zeros removed, and transforms of a triangle read as one sequence |

- **The pass for programs (P9.8.6): 1,649 of the other 15,977.** `scripts/triangles.py` tries them last. 1,570 are programs,
  and 79 are made from those. In about 930 of them a helper function calls itself, such as `b(n,i)` for the partitions of n into
  parts up to i, 420 use polynomials, and 350 make a whole row as a list, such as divisors or sorted products.
  - **The language** is explained in `src/native/programs.hpp`. A program has a `;` between its definitions, and T(n,k) comes
    last: `b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^j*b(n-i*j,i-1))));coef(b(n,n),k)`. Values are exact numbers, polynomials and
    lists. Every function remembers its values. The ends of the rows can be programs too, such as the degree of a polynomial.
  - **How they are read:** `scripts/program_trees.py` makes trees of the Maple and Mathematica lines, and
    `scripts/oeis_programs.py` writes those in our language. Nothing from the OEIS is run. The last line of a program says
    which layout is meant. `fit_triangle` compares every suggestion with all known terms, as for the other passes.
  - **Programs with a limit are left out,** such as `nmax = 20` or a sum up to 40. They can give every published term and still
    be wrong later. A number is only allowed if it is below 5 or the name of the entry has it too.
  - **Checked further out:** for 240 of them, another program in the entry gives the terms too. 82,261 terms after the
    published ones are the same in both.
  - **They are slower than formulas.** So `fit_triangle` allows them less work, both for the known terms and at the largest n.
    `check_native` still takes about 10 minutes for the 1,649, and 50 of them take most of that. It calculates the
    terms in 41 pieces, and each one starts from nothing. A213280 and A210725 are the slowest, with almost 2 minutes of work.
- **Left out by this pass:**

  | How many | Why |
  |---|---|
  | About 9,000 | Nothing that can be read: no program, or one with something from the rows below |
  | About 4,500 | What can be read doesn't give the terms. Many programs are for something else, such as the row sums |
  | About 600 | Too much work, often because of a long b-file |
  | About 130 | Numbers that are too large, too few terms, a function that the calculator doesn't have, or only right for the first terms |
  | Of these, many | Loops with a running total, functions that return functions, such as `etr` for Euler transforms, power series, polynomials in two variables, and matrices |
  | Of these, about 140 | Dispersions and interspersions of sequences by Kimberling. One algorithm could do most of them, see P9.8.8 |
