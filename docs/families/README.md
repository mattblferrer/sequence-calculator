<!-- Made by scripts/families.py from docs/ledger/ledger.csv. Don't edit it by hand. -->

# Families

Every OEIS sequence is in one family, by **how a term is computed**. One family is one code file in `src/native/`, one table of parameters and one set of tests.

**2,042 of 365,139 sequences are native.** Each family is split into batches of 100, in A-number order: **LR-12** is batch 12 of the family LR. A batch is the unit of work. Its box is ticked when all of its sequences have passed the checks of `check_native`; native sequences are in bold.

| ID | Family | Native | Sequences | Batches | Checklist |
|---|---|---|---|---|---|
| **LR** | Linear recurrences | 2,000 | 37,174 | 372 | [1](01-linear-recurrences-1.md) [2](01-linear-recurrences-2.md) [3](01-linear-recurrences-3.md) [4](01-linear-recurrences-4.md) |
| **RC** | Other recurrences | 1 | 6,148 | 62 | [page](02-recurrences.md) |
| **FM** | Formulas | 3 | 18,650 | 187 | [1](03-formulas-1.md) [2](03-formulas-2.md) |
| **SR** | Power series | 0 | 25,435 | 255 | [1](04-series-1.md) [2](04-series-2.md) [3](04-series-3.md) |
| **MU** | Multiplicative functions | 29 | 3,169 | 32 | [page](05-multiplicative.md) |
| **FF** | Divisors and factors | 3 | 12,253 | 123 | [1](06-factor-functions-1.md) [2](06-factor-functions-2.md) |
| **DF** | Digit functions | 1 | 15,084 | 151 | [1](07-digit-functions-1.md) [2](07-digit-functions-2.md) |
| **PS** | Primes with a property | 3 | 16,369 | 164 | [1](08-prime-search-1.md) [2](08-prime-search-2.md) |
| **NS** | Numbers with a property | 0 | 35,167 | 352 | [1](09-number-search-1.md) [2](09-number-search-2.md) [3](09-number-search-3.md) [4](09-number-search-4.md) |
| **VS** | Least and largest | 0 | 17,216 | 173 | [1](10-value-search-1.md) [2](10-value-search-2.md) |
| **GR** | Greedy and self-describing | 0 | 2,286 | 23 | [page](11-greedy.md) |
| **IT** | Iterations | 1 | 2,712 | 28 | [page](12-iterations.md) |
| **TF** | Transforms of other sequences | 0 | 29,134 | 292 | [1](13-transforms-1.md) [2](13-transforms-2.md) [3](13-transforms-3.md) |
| **TR** | Triangles and arrays | 0 | 26,754 | 268 | [1](14-triangles-1.md) [2](14-triangles-2.md) [3](14-triangles-3.md) |
| **PT** | Partitions and compositions | 1 | 11,435 | 115 | [1](15-partitions-1.md) [2](15-partitions-2.md) |
| **PW** | Permutations and words | 0 | 5,384 | 54 | [page](16-permutations-words.md) |
| **GT** | Grids and tilings | 0 | 36,893 | 369 | [1](17-grid-counting-1.md) [2](17-grid-counting-2.md) [3](17-grid-counting-3.md) [4](17-grid-counting-4.md) |
| **WL** | Walks and lattices | 0 | 12,850 | 129 | [1](18-lattice-walks-1.md) [2](18-lattice-walks-2.md) |
| **CT** | Graphs, trees and other counts | 0 | 19,109 | 192 | [1](19-counting-1.md) [2](19-counting-2.md) |
| **CA** | Cellular automata | 0 | 4,034 | 41 | [page](20-cellular-automata.md) |
| **CD** | Digits of constants | 0 | 14,803 | 149 | [1](21-constant-digits-1.md) [2](21-constant-digits-2.md) |
| **CF** | Continued fractions | 0 | 2,656 | 27 | [page](22-continued-fractions.md) |
| **UN** | Unsorted | 0 | 10,424 | 105 | [1](23-unsorted-1.md) [2](23-unsorted-2.md) |

Not on the checklist:

| Group | Sequences | Why |
|---|---|---|
| Dead entries | 1,976 | The OEIS marks them as mistakes or duplicates. |
| Complete | 6,436 | Finite, and the OEIS already lists every term. |
| Hard | 29,567 | The OEIS marks them `hard` or `more`: even the listed terms were difficult to compute. |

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
