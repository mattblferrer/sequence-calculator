# Walks and lattices (WL)

## Commands

Walks within N^2 and N^3 with a given set of steps, for the whole family at once. The first command is for the 74 of them
that have a b-file: the list is in the file `docs/to_finish/wl-steps.txt` of the commits of P9.9.4. All of `WL` works too,
but most of that is for coordination sequences:

```powershell
python scripts/fetch_bfiles.py path\to\oeisdata WL
python scripts/walks.py path\to\oeisdata build\native\seqcalc build\native\check_native
```

## Notes

- **WL-1: 64 of the 100 are native,** 62 of them new. All 34,735 published terms of the 62 match, in their entries and
  b-files, and `check_native` takes 20 seconds for them (on four cores). Where they are:
  - **The engine, `walks.cpp`, 10:** a rule such as `steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0` says which steps there are,
    in 1 to 3 dimensions, where the walk has to stay, and where it starts and ends. Steps can come in several kinds and have
    a length (`2 1@2 -2 -1@2` are the knight moves of A005220). It makes a table of the ways to each point, for one length
    after the other. Conditions that no step can break are dropped, and only what the conditions are about is a coordinate:
    walks on the cubic lattice above a plane need the height only. Below 2^63, the numbers are exact, and larger ones are
    calculated modulo many primes. The same rules can be rows of `web/data/tables` with the kind `walk`, but none are yet.
  - **Formulas, 22:** closed walks on five lattices (A002893, A002895, A002896, A002898, A002899) with their recurrences,
    walks in a quadrant or octant by the reflection principle (A005558 to A005562, A005566, A005567, A005569, A005700),
    tuples of Dyck paths (A006149 to A006151), and others such as A003584 and A006670.
  - **Generating functions, 7:** three of the four sequences of knight moves, A001558, A005554, A006319 and A007555.
  - **Linear recurrences, 7:** A007380 to A007386, the maximal independent sets of order k in a path, from their generating
    functions. Some entries have these only as "apparently" or "empirical", but the definition of Yanco and Bagchi gives them:
    see `independent_sets` in `walk_sequences.cpp` and the test. So they aren't **Unproven**.
  - **Paths in strips, `strip_paths.cpp`, 7:** a transfer matrix for G x P_n with any small graph G. It counts Hamiltonian
    paths (A003685, A003732, A003744, A003760, A003766, A003778), or self-avoiding walks in a strip without ends (A007825).
  - **One by one, `self_avoiding_walks.cpp`, 7:** walks and trails with up to 10^13 of them, where symmetry and formulas for
    the last steps save a factor of up to 10,000: A000511, A006745, A006814, A006816, A006819, A007274 and A007275.
  - **The rest, 2:** A006184 with inclusion and exclusion, and the series-parallel networks A007803 with the Euler transform.
- **What some definitions mean.** The entries of these say too little, so they come from the papers, or from a scan or a
  letter in the entry, and the published terms confirm them:
  - A005567: walks in the quadrant with n + 4 steps that end on x + y = n. A005569: with 2n steps, on x + y = 2.
  - A005221, A005222 and A005223: paths of knight moves from the height 0 to 1, from 1 to 1, and from 0 to 0 without
    touching 0 in between.
  - A006859: numbers a_i <= b_i and a_i <= c_i from 0 to n for i = 1, 2, 3, where a, b and c never go down.
  - A003744, A003760 and A003766: O_5 is the complete graph with 5 points without one edge, D_4 a triangle with a fourth
    point joined to a corner, and W_4 the complete graph with 4 points without one edge.
  - A007380 to A007386: an independent set has order k if no larger one differs from it in at most k points, and it is strict
    if a larger one exists at all.
- **The largest n** is where a term takes 1 to 10 seconds here: for example 5,000 for the rules in one dimension, 500,000
  for A005566, 2,000 for A003744, and none for the maximal independent sets. The searches stop at the last published term or
  one or two later.
- **Direct calculations** are in `tests/test_walks.cpp`, in 33 parts: walks with a map of all points, tables modulo 10^9 + 7
  beyond the b-files, second formulas, all planar maps with 4 edges, and rules that aren't rows. Cycles in graphs one edge
  after the other (Knuth's Simpath) check the paths in strips. For the searches, the direct calculation is much slower,
  so it only goes to 7 to 40 steps, and beyond that only the published terms check them.
- **Walks with a given set of steps (P9.9.4): all 3,498 are in the table,** 3,254 of them in space and 244 in the plane, from
  names such as "Number of walks within N^3 (the first octant of Z^3) starting at (0,0,0) and consisting of n steps taken
  from {...}". `walks.py` reads the steps, the end and the length from the name, and every published term matches, also those
  of the 74 b-files, with up to 2,000 terms. Checking all of them takes 100 seconds on four cores.
- **What made the engine 3 to 30 times faster for that,** from WL-1 to P9.9.4: a(n) for n = 0 to 200 takes 0.5 seconds
  instead of 14 for A151332, and to 150 it takes 1 instead of 10 for A151029.
  - It leaves out points that are too far from the end or from the start, and those that can't be reached after a length
    (`Lattice`), such as three of four for the steps of A151332.
  - A condition that follows from the others is dropped. For A148554, that leaves a table in the plane.
  - It plans the rows of the table once, and not for each prime, and a border of zeros means that no row has to be cut. In
    space, finding out which rows there are had taken 80% of the time.
  - The additions use SIMD: `sum_of_rows` in `ntt_simd.hpp`.
  - The largest n is 200 in space, 700 in the plane and 5,000 if one coordinate is enough, or the last term of the b-file if
    that is more. The slowest is A148556, where all terms to n = 300 take about 35 seconds.
- **Random rules** in `test_walks.cpp`, 400 of them, compare all of this with a map of all points.
- **Left out:**

  | Sequence | Why |
  |---|---|
  | A001334, A001336, A001394, A001411, A001412, A001665, A001666, A001668, A002900, A002902, A002903, A006744 | self-avoiding walks on lattices without a boundary, up to 10^11 to 10^57 of them. Those in the plane may be possible with a transfer matrix (P9.9.15) |
  | A002931, A003104, A006781, A006817, A006851, A007180, A007181, A007200, A007201 | the same for polygons, polyominoes that are a path, trails, and walks with a condition |
  | A006779 | spirals on the cubic lattice: the definition is clear and the first 10 terms match, but the others are too many to go through |
  | A002976, A006142, A006143, A006144 | irreducible walks with up to 40 steps, which are too many |
  | A007082 | Eulerian circuits of the complete graph with 2n + 1 points, which is a hard problem of its own |
  | A007720 | no definition that is good enough to calculate it |
  | A007846 | ways to build polyominoes, up to 20 cells |
  | A008001 to A008007 | coordination sequences of zeolites, which need the nets (P9.9.13) |
