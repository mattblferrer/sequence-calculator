<!-- Made by scripts/families.py from docs/ledger/ledger.csv. Don't edit it by hand. -->

# Families

Every OEIS sequence is in one family, by **how a term is computed**. One family is one code file in `src/native/`, one table of parameters and one set of tests.

**100,840 of 365,000 sequences are native.** Each family is split into batches of 100, in A-number order: LR-12 is batch 12 of the family LR. A batch is the unit of work. It is marked [x] when all of its sequences have passed the checks of `check_native`. To see the sequences of a batch, with their names, run `python scripts/families.py list LR-12`. They are also in `docs/ledger/ledger.csv`.

| ID | Family | Native | Sequences | Batches |
|---|---|---|---|---|
| [LR](01-linear-recurrences.md) | Linear recurrences | 37,170 | 37,170 | 372 |
| [RC](02-recurrences.md) | Other recurrences | 4,129 | 6,151 | 63 |
| [FM](03-formulas.md) | Formulas | 9,149 | 18,654 | 188 |
| [SR](04-series.md) | Power series | 18,676 | 24,042 | 255 |
| [MU](05-multiplicative.md) | Multiplicative functions | 3,009 | 3,009 | 32 |
| [FF](06-factor-functions.md) | Divisors and factors | 2,134 | 12,401 | 126 |
| [DF](07-digit-functions.md) | Digit functions | 1,351 | 15,681 | 158 |
| [PS](08-prime-search.md) | Primes with a property | 98 | 16,370 | 164 |
| [NS](09-number-search.md) | Numbers with a property | 17 | 35,182 | 353 |
| [VS](10-value-search.md) | Least and largest | 3 | 17,212 | 173 |
| [GR](11-greedy.md) | Greedy and self-describing | 5 | 2,328 | 25 |
| [IT](12-iterations.md) | Iterations | 2 | 2,735 | 28 |
| [TF](13-transforms.md) | Transforms of other sequences | 101 | 29,794 | 298 |
| [TR](14-triangles.md) | Triangles and arrays | 7,746 | 26,763 | 269 |
| [PT](15-partitions.md) | Partitions and compositions | 90 | 11,433 | 115 |
| [PW](16-permutations-words.md) | Permutations and words | 3 | 5,385 | 54 |
| [GT](17-grid-counting.md) | Grids and tilings | 1 | 36,893 | 369 |
| [WL](18-lattice-walks.md) | Walks and lattices | 2 | 12,850 | 129 |
| [CT](19-counting.md) | Graphs, trees and other counts | 24 | 19,122 | 193 |
| [CA](20-cellular-automata.md) | Cellular automata | 3,656 | 4,033 | 41 |
| [CD](21-constant-digits.md) | Digits of constants | 11,835 | 11,959 | 150 |
| [CF](22-continued-fractions.md) | Continued fractions | 1,632 | 1,664 | 27 |
| [UN](23-unsorted.md) | Unsorted | 7 | 14,169 | 142 |

Not on the checklist:

| Group | Sequences | Why |
|---|---|---|
| Dead entries | 1,976 | The OEIS marks them as mistakes or duplicates. |
| Complete | 6,436 | Finite, and the OEIS already lists every term. |
| Hard | 29,581 | The OEIS marks them `hard` or `more`: even the listed terms were difficult to compute. Or no practical way to compute them is known: NOTES.md lists those. |
| Physical constants | 125 | They come from experiments, such as the electron mass, or from the definitions of units, such as the magnetic flux quantum, and not from mathematics. |

## How a sequence gets its family

The rules are in `scripts/families.py`. They look at the keywords, index links, recurrence and name of the OEIS entry, and the first rule that applies decides. Many sequences would fit several families, so the order matters: a method that works from a table alone comes first.

The rules mostly read names, so some sequences are in the wrong family. Correct one when you come across it:

```powershell
python scripts/families.py move A000123 PT
python scripts/families.py pages
```

Topics, such as primes or digits, are labels in the ledger, to search by.

## Definitions

### LR: Linear recurrences

The OEIS gives a recurrence with constant coefficients that fits the published terms, with at least 5 to spare. Polynomials and periodic sequences are recurrences too.

- **Method:** Jump to the n-th term in about log n steps, without the terms before it.
- **A table row holds:** coefficients, first terms, the n it holds from
- **Name in the ledger:** `linear-recurrences`

### RC: Other recurrences

a(n) is given by earlier terms, but not as a fixed linear combination: sums over all earlier terms, coefficients that depend on n, products.

- **Method:** Compute all terms up to n and keep them. Where the coefficients are polynomials in n, split the product.
- **A table row holds:** the rule, first terms
- **Name in the ledger:** `recurrences`

### FM: Formulas

a(n) is a formula in n: powers, binomials, factorials, floors, sums and products.

- **Method:** Evaluate the formula with big integers. Compute sums term by term from the last one.
- **A table row holds:** the formula
- **Name in the ledger:** `formulas`

### SR: Power series

Coefficients of a generating function: rational, algebraic, exponential, eta quotients, Euler transforms, theta series, reversions.

- **Method:** Compute the series up to x^n with fast multiplication.
- **A table row holds:** the function, ordinary or exponential
- **Name in the ledger:** `series`

### MU: Multiplicative functions

a(mn) = a(m) a(n) for coprime m and n.

- **Method:** Factor n and multiply the values at its prime powers.
- **A table row holds:** the value at p^e
- **Name in the ledger:** `multiplicative`

### FF: Divisors and factors

Other functions of the divisors or prime factors of n, and of gcds and residues.

- **Method:** Factor n, then combine its primes, exponents or divisors.
- **A table row holds:** what to combine, and how
- **Name in the ledger:** `factor-functions`

### DF: Digit functions

Functions of the digits of n in some base.

- **Method:** Convert n to the base and go through its digits.
- **A table row holds:** the base, and the rule for the digits
- **Name in the ledger:** `digit-functions`

### PS: Primes with a property

The n-th prime that passes a test.

- **Method:** Sieve in blocks and test each prime. Count without listing where possible.
- **A table row holds:** the test
- **Name in the ledger:** `prime-search`

### NS: Numbers with a property

The n-th number that passes a test.

- **Method:** Test the numbers in order, or build only those that can pass.
- **A table row holds:** the test, or how to build them
- **Name in the ledger:** `number-search`

### VS: Least and largest

a(n) is the least, largest or nearest number that fits a condition on n.

- **Method:** Search from the end where the answer is.
- **A table row holds:** the condition, and where to start
- **Name in the ledger:** `value-search`

### GR: Greedy and self-describing

Each term depends on which numbers were used before, or the sequence describes itself.

- **Method:** Simulate from the start, with a fast record of the numbers used.
- **A table row holds:** the rule, first terms
- **Name in the ledger:** `greedy`

### IT: Iterations

Repeat a step on n, such as 3x + 1: trajectories, steps until it stops, where it ends.

- **Method:** Do the steps in 64 bits while the values fit, and remember results that come back.
- **A table row holds:** the step, when to stop, what to read
- **Name in the ledger:** `iterations`

### TF: Transforms of other sequences

Partial sums, differences, records, positions, and other operations on a sequence that has its own number.

- **Method:** Compute the other sequence, then apply the operation.
- **A table row holds:** the operation, the A-numbers
- **Name in the ledger:** `transforms`

### TR: Triangles and arrays

Tables T(n,k) read by rows or antidiagonals.

- **Method:** Find the row and column of the n-th entry, then compute that entry alone.
- **A table row holds:** T(n,k), how it is read
- **Name in the ledger:** `triangles`

### PT: Partitions and compositions

Ways to write n as a sum.

- **Method:** Count with a table over the allowed parts, or use the product formula.
- **A table row holds:** the allowed parts, order, limits
- **Name in the ledger:** `partitions`

### PW: Permutations and words

Counts of permutations, words, strings and subsets with a property.

- **Method:** A formula if there is one, otherwise a table over the states of a word.
- **A table row holds:** the property
- **Name in the ledger:** `permutations-words`

### GT: Grids and tilings

Counts of arrays, matrices, colorings and tilings of an n by k grid.

- **Method:** Go through the grid row by row and count the states (transfer matrix).
- **A table row holds:** the size, and the local rule
- **Name in the ledger:** `grid-counting`

### WL: Walks and lattices

Walks and paths on a lattice, and coordination sequences.

- **Method:** Count the walks by position, step by step.
- **A table row holds:** the steps, the region, start and end
- **Name in the ledger:** `lattice-walks`

### CT: Graphs, trees and other counts

Counts of graphs, trees, necklaces, polyominoes, groups and other structures.

- **Method:** Count up to symmetry (Polya, Burnside). Listing them all is the last resort.
- **A table row holds:** the structure, and its symmetries
- **Name in the ledger:** `counting`

### CA: Cellular automata

Cells, rows and totals of cellular automata.

- **Method:** Simulate the automaton.
- **A table row holds:** the rule, the neighborhood, the start, what to read
- **Name in the ledger:** `cellular-automata`

### CD: Digits of constants

Decimal and other expansions of a real number.

- **Method:** Compute the number with an error bound, and more precisely until the digit is certain.
- **A table row holds:** an expression for the constant, the base
- **Name in the ledger:** `constant-digits`

### CF: Continued fractions

Continued fractions of constants, and their convergents.

- **Method:** Exact arithmetic for square roots. Otherwise use bounds on both sides, and keep the terms that agree.
- **A table row holds:** an expression for the constant, what to read
- **Name in the ledger:** `continued-fractions`

### UN: Unsorted

No rule recognized these from their name.

- **Method:** Move each one to its family before working on it.
- **A table row holds:** none
- **Name in the ledger:** `unsorted`
