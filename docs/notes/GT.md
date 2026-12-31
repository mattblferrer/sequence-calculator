# Grids and tilings (GT)

- **GT-1: 87 of the 100 are native,** 86 of them new. All 47,715 published terms of the 86 match, in their entries and
  b-files, and `check_native` takes 35 seconds for them (on four cores). Where they are:
  - **Formulas and recurrences, `grid_sequences.cpp`, 40:** matrices modulo n and modulo 2 (A000252, A002884, A011785),
    matrices of 0 and 1 with a condition (A000409, A014235), matrices with all sums 2 and the symmetric ones (A000681,
    A000985 to A001495, A006847), rooks and bishops up to symmetry (A000899 to A000903, A005635), alternating sign matrices
    with symmetries (A005156 to A005161) and others.
  - **Walks of a king or knight on a chessboard, 6:** A025596 to A025602, as rules for the engine of WL-1.
  - **An algorithm of their own, `matrix_counts.cpp`, 23:** lines through points of a grid (A000938, A018808 to A018817) with
    sums over phi and mu, bishops (A002465), Latin rectangles with 3 and 4 rows (A000186, A001623, A003170, A000573),
    matrices with all sums 3 (A001500, A001501), 5 x 5 to 7 x 7 matrices with equal sums (A003438, A003439, A008552), spanning
    trees (A007341), and symmetric alternating sign matrices (A005163).
  - **Up to permutations of the rows and columns, `matrix_symmetry.cpp`, 6:** A002724, A002725, A002728, A006148, A006382 and
    A006383, with Burnside's lemma. a(50) has 204,226 types of permutations and takes 6 seconds, with 8 primes at once.
  - **Paths and cycles, `grid_paths.cpp`, 11:** Hamiltonian cycles (A005390, A005391) and paths (A014584, A014585),
    self-avoiding paths (A007787), and paths that use each edge at most once (A013992 to A013997), in grids of a fixed width.
    It goes one cell at a time, so it is much quicker than `strip_paths.cpp`, which goes one layer at a time but can do any
    graph. With 9 points it has up to 26,000 states, and a(150) of A013997 takes 5 seconds.
- **The engine for the other batches, `grids.cpp`** (the rules are read in `grid_rules.cpp`): no sequence of GT-1 needs it,
  but most of the family do. A rule such as `rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2` says how large the array is, and
  what has to hold around each element, or for each block such as 2 x 2 or 1 x 3. The comment at the top of the file
  explains all parts. The same rules can be rows of `web/data/tables` with the kind `grid`, but none are yet.
  - Each condition becomes an automaton that reads the cells one by one, and cases from which the same can follow are one.
    A state of the transfer matrix is the node of each condition that isn't settled yet. So counts that don't matter anymore
    are forgotten by themselves, and new kinds of conditions need no new code for the matrix.
  - Rows and columns can both grow with n, or T(n,k) is read by antidiagonals. Values can be introduced in order, and a fixed
    number of the conditions may fail ("with the exception of exactly two elements").
- **What some definitions mean.** The published terms confirm these:
  - A013992 to A013997: "3 X n" has 3 x (n - 1) squares, so 4 points in each of n layers. a(0) = 1 is a convention. A path can
    cross itself, and the two directions around a loop are different paths.
  - A002493: n numbers in a line, where neighbors don't differ by 1 modulo n.
  - A011788: the entry has a(1) = 0, although the only matrix modulo 1 has a determinant that is 1 modulo 1.
  - A001495: the matrices have n + 1 rows, and the first row starts with 1, 1.
  - A006847: extreme points can have the entry 1/2, on odd cycles.
- **Our own derivation:** the formula for 4 rows in `latin_rectangles` isn't in the entries of A003170 and A000573. It comes from
  the Moebius function of the partitions of the 4 rows, as Gessel's for 3 rows. All rectangles with up to 7 columns, one by
  one, confirm it, as do the b-files to n = 80 and 182.
- **The largest n** is where a term takes at most about 10 seconds here.
- **Direct calculations** are in `tests/test_grids.cpp`, in 26 parts: matrices, boards and paths one by one, and for most of
  them a second method modulo 10^9 + 7 beyond the b-files. Exceptions are A005160 (all matrices up to 7 x 7), A005635 (all
  boards up to 7 x 7) and A003170 (up to 7 columns). `tests/test_grid_rules.cpp` compares the engine with all arrays of up to 16
  cells for 18 rules, for each width, in both directions and as T(n,k).
- **For P9.9.6:** a prototype that reads 40 kinds of names finds rules for 6,564 sequences. Of 562 random ones, about 95% finish
  within 5 to 12 seconds, and all terms in their entries match, except those of A197434: there, an element without
  neighbors isn't equal to their average, so its rule needs `count(h+v)=0 |`. What to know:
  - `count(h+v:y=x)` with `in 0,1,3` does "every element equal to 0, 1 or 3 horizontally or vertically adjacent elements".
    "x equal to the number of its neighbors equal to 2,0,1,3,4" is `count(h+v:y=pick(x,2,0,1,3,4))=x`.
  - The slow ones are n X n and T(n,k) with king moves. With two values, a width of 9 takes 4 seconds, and 10 needs more than
    the 800 MB that a calculation may use. Some of the entries go to 14, so those stay open, unless the states can be stored
    in a smaller way.
  - Not possible yet: bounds such as floor(n*k/2) for the elements that may fail, sorted rows and columns, and conditions that
    compare two blocks. The last one fits into a larger block, but not each number of values.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A000513, A000516 | 0-1 matrices with all sums 4 or 5 up to permutations, to n = 22 and 20. Burnside's lemma has too many cases there, so they need the methods for graphs (P9.10.3) |
  | A000532, A003763 | Hamiltonian paths and cycles in grids up to 21 x 21 and 26 x 26, which have too many states |
  | A002562 | queens, up to n = 29, which are far too many to go through |
  | A018807 | kings up to a 68 x 68 board, which have too many states |
  | A003155, A006067 | halves and quarters of a chessboard, the quarters up to n = 28. A transfer matrix around the center may do it |
  | A005162 | alternating sign matrices that are symmetric about both diagonals. There is a formula for an odd n only, and the b-file goes to 62 |
  | A006848 | the terms don't fit the definition, see below |
  | A008286 | no definition that is good enough to calculate it: it depends on which orthogonal arrays exist |
  | A008300 | all sums k in an n x n matrix, for each k to n = 30 |
  | A008608 | Tesler matrices up to n = 50, which are too many |

- **A006848 may be wrong in the OEIS.** Extreme points of the symmetric n x n matrices with entries from 0 on and row sums of at
  most 1: all candidates with the entries 0, 1/2 and 1 give 1, 2, 5, 15, 51, but the entry has 1, 2, 5, 18, 75. The 3
  others for n = 3 seem to be paths such as [0 h 0; h 0 h; 0 h 0] with h = 1/2. That is the average of two other matrices, those
  that exchange 1 with 2 and 2 with 3, so it isn't extreme. The rest of the terms come from a generating function that was
  only conjectured. The developer decides whether to report it.
