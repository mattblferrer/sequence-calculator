# Cellular automata (CA)

## Commands

The table of cellular automata (1D elementary, 2D 5-neighbor outer totalistic, and 2D OddRule) comes from the clone of
`oeisdata`, for the whole family at once. It takes under a minute:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata CA
python scripts/automata.py path\to\oeisdata build\native\seqcalc build\native\check_native    # writes web/data/tables/. A folder at the end makes it a trial
```

## Notes

- **CA-1: 92 of the 99 are native.** All 582,524 published terms match except one, and almost all are in 51 b-files.
  `check_native` takes 5 seconds for them. The batch is a mix, because it has the oldest entries:
  - **`elementary_automata.cpp`, 72:** rows of cells from a single ON cell. One class runs any of the 256 rules, 64 cells at
    a time, and an entry is a rule and what to read: the cells, their count, the middle, or a half as a number. Row
    300,000 takes 2 to 5 seconds. Rules 60, 90, 102 and 150 are powers of polynomials modulo 2, so a row is a product
    with one factor for each one of n in binary, and single cells and counts go to n = 10^18 or further. Also here:
    seven transforms of the primes by a rule, the blocks that a cell never goes through (A095950, A095951), and eight
    sequences that only have to do with automata.
  - **`automaton_cycles.cpp`, 10:** cycles on a ring of n cells. See below.
  - **`plane_automata.cpp`, 10:** automata on the square grid, five of them from n in binary, three patterns of Seeds, an
    ant, and the Schrandt-Ulam rule in a strip.
- **The definitions of A083843 and A085589 to A085596 aren't in their entries,** which only say "a certain class of
  automata" and name the paper of Martin, Odlyzko and Wolfram. So all rules that add multiples of a cell and its two
  neighbors, modulo 2 to 6, were compared with the terms. These fit all 28 to 50 terms of each entry:

  | Sequence | Rule |
  |---|---|
  | A085587, A085588 | the two neighbors modulo 2 (Rule 90), and with the cell (Rule 150) |
  | A085589, A085590, A085591 | modulo 3: the neighbors, plus the cell, plus twice the cell |
  | A085592, A085593, A085595 | modulo 4: the neighbors, plus the cell, plus three times the cell |
  | A085596 | Rule 150 plus the state two steps before, modulo 2 |
  | A083843 | the number of all cycles of Rule 90 |

- **Periods are found from a multiple of them:** a state is a polynomial modulo x^n - 1, and T(x)^p = T(x^p) modulo p. So
  the period divides p^i (p^s - 1), where p^s is 1 or -1 modulo n without its factors p. The primes of that number are taken
  away for as long as the state still comes back. It has to fit in 64 bits, so n goes up to 130, or 82 modulo 3.
- **A period of a diagonal of Rule 30 (A094605)** stays or doubles from one diagonal to the next, because each cell is the
  one above it, flipped if one of the two diagonals to the right is ON. The first 70 take 0.4 seconds.
- **Direct calculations** are in `tests/test_automata.cpp`, in 25 parts, cell by cell. Most go further than the b-files.
  These don't: A051023 (to row 10,100 of 100,000), A072272, A079314 and Seeds (to stage 150 or 130), A095950 and A095951
  (to blocks of 10 states), the periods on rings
  that are longer than 30,000, and those in a strip that are longer than 1750. For long periods on rings, powers of
  matrices show that a state comes back after the period, and not after the period without one of its primes.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A018189 population of "Triangle" | the entry has no definition, and says so |
  | A019539 to A019543 steps from one unit vector to the next | the entries have no definition. In a trial, no rule that adds up to three cells on each side modulo 2 fit |
  | A085588 periods of Rule 150 | the b-file goes to n = 1000, which needs the prime factors of numbers such as 2^499 - 1 |

- **A006447(25) should be 124, not 62,** so the definition is used (D33). The other 51 terms match, up to a(52) = 26405,
  which only a right reading of the rule can give. With 25 columns, the rows repeat after 124, and after 62 only in the 15
  columns on the left. Two programs agree. The first one compares all cells that can still matter. It is the first wrong
  term in an entry, so `check_native` now also reads `tools/wrong_terms.csv`. The direct test finds all periods up to 1750
  for up to 53 columns.
- **Table-driven automata (CA-2 to CA-41): 3,563 more sequences in the table (`kind = "automaton"`, 134 KB) and A253908
  in `plane_automata.cpp`,** so 3,656 of the 4,033 sequences in CA are native. `scripts/automata.py` reads the rules and
  readings from the OEIS entries and checks every row with `check_native` against all published terms and b-files:
  - **2D 5-neighbor outer totalistic (3,023):** Rules 0 to 1023 on the square grid, simulated in one quadrant using
    4-fold symmetry, 64 cells at a time (`src/native/automaton_table.cpp`). An `outside` bit tracks the background for
    odd rules, and unused tail bits in each word hold `outside`. Covers ON counts, partial sums, first differences,
    stage `2n`, alternating ON/OFF counts, and the x-axis and diagonal in both directions and bases, up to stage 2,500
    (1 to 2 seconds native).
  - **1D elementary (517):** Rules 0 to 255, 64 cells at a time, up to row 300,000. Covers triangles of cells (including
    inverted starts for A226463 and A226464), rows in base 2 and base 10, ON/OFF counts, partial sums, first differences,
    and middle columns.
  - **2D 3x3 parity rules (`OddRule`, 23):** counts `P(x, y)^n mod 2` in O(log n) up to `2^63 - 1` by splitting
    `Q(x, y) * P(x, y)^b` into four parity cosets on the 15 nonzero 2x2 masks.
  - **A253908** (partial sums of Rule 614, A072272) uses an O(log n) binary-digit sum in `plane_automata.cpp`, because
    its b-file goes to n = 8,192.
- **Direct calculations** for the table simulator are in `tests/test_automaton_table.cpp` (naive cell-by-cell 1D rows,
  full-grid 2D simulation without symmetry or bit packing across the 64-bit word boundary at stage 72, and sparse
  cell-by-cell `OddRule` simulation), and parser tests are in `tests/test_automata.py`.
- **By hand, 315 of the 377 that were left (P9.11.9),** so CA has 3,971 of its 4,033. All 2.4 million published terms match,
  except three that are wrong in the OEIS.
  Six files, by what they share:
  - **`polynomial_automata.cpp`:** odd rules, where a stage is a power of a polynomial modulo 2. The count at stage n follows
    from the binary digits of n and a few helper polynomials, for any neighborhood in up to 4 dimensions and on hexagons
    and triangles. So n goes to 10^18.
  - **`automaton_sums.cpp`:** sums of c^(ones of k in binary), and toothpicks from recurrences by the highest digit. Many
    entries of one author are a multiple or a quarter of another.
  - **`plane_growth.cpp`:** stage by stage. One class runs any rule for up to eight neighbors, 64 cells at a time, and
    another keeps only the latest cells, for patterns where cells stay ON.
  - **`toothpick_automata.cpp`:** pieces on other grids that go on at free ends: E-, Y- and right-angled toothpicks.
  - **`automaton_steps.cpp`:** one step of a rule on the digits of n, and which numbers have a predecessor.
  - **`automaton_rows.cpp`:** the columns, runs, diagonals and differences of Rule 30, reversible rules, and diffusion.
  - Also cycles from a single cell on a ring, in `automaton_cycles.cpp`.
- **Definitions that weren't clear, and which reading fits all terms:** in A151895, "considered" means any earlier attempt.
  In A151895, A170896 and A267190, a cell counts all ON cells next to it, not only the new ones. A182632 starts from a
  node, so it is 2 A161644(n) + 1 from n = 1 on.
- **A shorter way for two cycles:** with an even n, Rule 26 is the same as Rule 90 on a ring, because the ON cells of a step
  are all in even or all in odd places. Rule 122 isn't, so its period of 2^30 - 2 at n = 117 takes more than 10 seconds.
- **Direct calculations** are in `tests/test_growing_automata.cpp` (33 parts) and `tests/test_automaton_rows.cpp` (20 parts),
  with sets of cells and rows without any packing. They go further than the entries. Some b-files are longer than a slow
  simulation can go, such as the columns of Rule 30 with 100,000 rows. The direct tests of these stop at row 3,000.
- **Three entries have a wrong term, so the definitions are used (D35):**

  | Sequence | In the OEIS | Should be | Checked with |
  |---|---|---|---|
  | A138276 | a(12) = 7110 | 7710 | a tree with every node by itself. Probably a typing mistake |
  | A178699 | a(5) = 8 | 16 | another program. The 10 X 10 square repeats after 16 steps, not after 8 |
  | A254731 | a(99) = 9144 | 9148 | the program in the entry cuts off its grid at the last stage. With that cut, it is 9144 |

- **19 others stay in CA,** because the method is there, but the terms are too many:

  | Sequence | Why |
  |---|---|
  | A085588 | the b-file goes to n = 1000, which needs the prime factors of numbers such as 2^499 - 1 |
  | A334496, A334505, A334508, A334515 | periods on a ring up to 2.8 * 10^11 |
  | A204714, A334499, A334500, A357950, A402575 | the longest period for all states, all rules, or a grid of n^2 cells |
  | A160657, A268754, A298819, A323382 | oscillators with periods up to 1.8 * 10^16 |
  | A317530, A319606 | need 0.5 to 1.8 million rows of Rule 30 |
  | A147552, A401828, A401829 | b-files to stage 1,023 in three dimensions, and to stage 10,000 in the plane |

- **The last 43 move to UN,** with `docs/to_finish/ca-by-hand.txt`. Either the entry has no definition or one that can be read
  in several ways (A018189, A019539 to A019543, A332087, A346223), or it is a single pattern with rules of its own,
  such as the toothpicks shaped like letters and pentagons, the Q- and L-toothpicks, and Paterson's worms.
