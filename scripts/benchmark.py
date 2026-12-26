"""Times BigInt, and compares it with an older commit.

usage: python scripts/benchmark.py [--web] [commit]

It builds tools/bench_bigint.cpp with the current src/num/big_integer.hpp and with the one of the commit, and runs both
in turns, so that a computer that is busy for a while slows down both. Without a commit, it only times the current one.
With --web, it does that in WebAssembly, which needs EMSDK, see AGENTS.md. It takes about half a minute.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).parent.parent
HEADER = "src/num/big_integer.hpp"
FLAGS = "-std=c++20", "-O3", "-DNDEBUG"  # as in a release build with CMake
WEB_FLAGS = "-fwasm-exceptions", "-sALLOW_MEMORY_GROWTH", "-sSTACK_SIZE=8MB", "-sENVIRONMENT=node", "-sEXIT_RUNTIME"
RUNS = 3


def emscripten():
    """(the command for its compiler, the command for its Node.js)"""
    if "EMSDK" not in os.environ:
        sys.exit("Set EMSDK to the folder of Emscripten first, see AGENTS.md")
    emsdk = Path(os.environ["EMSDK"])
    nodes = [*emsdk.glob("node/*/bin/node"), *emsdk.glob("node/*/bin/node.exe"), *emsdk.glob("node/*/node.exe")]
    if not nodes:
        sys.exit(f"there is no Node.js in {emsdk / 'node'}")
    return [sys.executable, emsdk / "upstream" / "emscripten" / "em++.py"], [nodes[0]]


def build(source, folder, web):
    """Compiles the benchmark with the header in source, and returns the command that runs it"""
    folder.mkdir()
    program = folder / ("bench.js" if web else "bench.exe")
    compiler, node = emscripten() if web else (["g++"], [])
    flags = WEB_FLAGS if web else ["-static"] if os.name == "nt" else []
    subprocess.run([*compiler, *FLAGS, *flags, "-I", source, ROOT / "tools" / "bench_bigint.cpp", "-o", program],
                   check=True)
    return [*node, program]


def time(command):
    """{(what, digits): milliseconds}"""
    result = subprocess.run(command, stdout=subprocess.PIPE, text=True)
    if result.returncode:
        sys.exit("The benchmark failed, so these times don't mean anything.")
    rows = [line.split() for line in result.stdout.splitlines()]
    return {(what, int(size)): float(ms) for what, size, ms in rows}


def fastest(runs):
    return {key: min(run[key] for run in runs) for key in runs[0]}


def table(now, before=None):
    lines = [f"{'':10}{'digits':>10}{'ms':>12}" + (f"{'before':>12}{'':>9}" if before else "")]
    for (what, size), ms in sorted(now.items(), key=lambda row: (row[0][0] == "fibonacci", row[0])):
        name = "n = " if what == "fibonacci" else ""
        line = f"{what:10}{name + format(size, ','):>10}{ms:12.4f}"
        if before:
            line += f"{before[what, size]:12.4f}{before[what, size] / ms:8.1f}x"
        lines.append(line)
    return "\n".join(lines)


def main():
    arguments = sys.argv[1:]
    web = "--web" in arguments
    commits = [argument for argument in arguments if argument != "--web"]
    if len(commits) > 1 or any(commit.startswith("-") for commit in commits):
        sys.exit(__doc__)
    with tempfile.TemporaryDirectory() as temporary:
        folder = Path(temporary)
        programs = [build(ROOT / "src", folder / "now", web)]
        if commits:
            header = subprocess.run(["git", "show", f"{commits[0]}:{HEADER}"], cwd=ROOT, check=True,
                                    stdout=subprocess.PIPE)
            copy = folder / HEADER
            copy.parent.mkdir(parents=True)
            copy.write_bytes(header.stdout)
            programs.append(build(folder / "src", folder / "before", web))
        runs = [[time(program) for program in programs] for _ in range(RUNS)]
    print(table(*(fastest(versions) for versions in zip(*runs, strict=True))))


if __name__ == "__main__":
    main()
