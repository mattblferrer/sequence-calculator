# Sequence Calculator

Computes terms of integer sequences from [The On-Line Encyclopedia of Integer Sequences](https://oeis.org/) (OEIS), also
far beyond the ones that are published. It covers more than 59,000 sequences.

**[Open the calculator](https://mattblferrer.github.io/sequence-calculator/)**

![The page after computing A000045(100), the 100th Fibonacci number: 354224848179261915075](docs/screenshot.png)

- **Type an A-number or a name**, and an n or a range such as `0..50`.
- **See how far to trust each term:** the OEIS lists it, an algorithm of this project computed it, or it relies on a
  recurrence that is only conjectured.
- **It runs in your browser.** What you enter isn't sent anywhere, and sequences that you opened before also work without a
  connection.

The algorithms are written in C++20 and compiled to WebAssembly. Before a sequence is added, its algorithm has to match
every term in its OEIS entry, and in its longer list of terms, the b-file. The few b-files that are wrong themselves are
listed in [`tools/wrong_bfiles.csv`](tools/wrong_bfiles.csv), and wrong terms in entries in
[`tools/wrong_terms.csv`](tools/wrong_terms.csv).

## On the command line

The same calculator is also a program, `seqcalc`. Building it needs GCC 13 or newer, CMake and Ninja:

```
cmake --preset native
cmake --build --preset native --target seqcalc
build/native/seqcalc A000045 100
build/native/seqcalc A000142 0..20
```

[`AGENTS.md`](AGENTS.md) has the full setup, the tests and how the project is organized. [`docs/PLAN.md`](docs/PLAN.md) has
the design.

## Licenses

- **The code** is Copyright (C) 2026 Matt Ferrer, and is free software under the
  [GNU General Public License, version 3](LICENSE) (only that version). You can use, change and share it. If you share it
  or something based on it, that has to be under the same license, with its source code. It comes without any warranty.
- **The OEIS data** in [`web/data/`](web/data/LICENSES.md) is copyright The OEIS Foundation Inc., under
  [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), and was repackaged for this project.
- **The fonts** in `web/fonts/` are under the [SIL Open Font License](web/fonts/OFL.txt).

This project is not affiliated with the OEIS.
