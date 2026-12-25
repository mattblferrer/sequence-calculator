"""Packs the names and terms of all OEIS sequences into the folder reference.

Native algorithms are checked against this data. See pack_site.py for the part of it that goes to the page.

usage: python scripts/import_oeis.py path/to/oeisdata [output folder]

The path is a local Git clone of github.com/oeis/oeisdata, and the files are read from its current commit (local edits
are ignored). Nothing is downloaded, and nothing in the clone is run. The same commit always gives the same output.

Output, split by thousands of A-numbers (045 holds A045000 to A045999):
  terms/045.txt  "A045000 offset term,term,... name" per line
  names.txt      "A045000 name" per line
  bfiles.txt     the sequences that have a b-file, a longer list of terms. fetch_bfiles.py gets those
  snapshot.json  the commit, its date, and counts
"""

import json
import re
import subprocess
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

NUMBER = r"-?\d+"


def git(folder, *arguments):
    # autocrlf would change line endings on the way out, so the result would depend on the machine
    command = ["git", "-c", "core.autocrlf=false", "-C", str(folder), *arguments]
    return subprocess.run(command, check=True, capture_output=True, text=True, encoding="utf-8").stdout.strip()


def entries_at_head(folder, parts=("seq",)):
    """Yields (id, text) for every sequence in the current commit, in the OEIS internal format. For only some of them, parts
    has their folders, such as seq/A000."""
    command = ["git", "-c", "core.autocrlf=false", "-C", str(folder), "archive", "--format=tar", "HEAD", *parts]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as process:
        with tarfile.open(fileobj=process.stdout, mode="r|") as archive:
            for file in archive:
                match = re.fullmatch(r"A(\d{6})\.seq", Path(file.name).name)
                if file.isfile() and match:
                    yield int(match[1]), archive.extractfile(file).read().decode("utf-8")
        process.stdout.read()  # the empty blocks at the end, or Git may fail because nobody reads them
    if process.returncode:
        sys.exit(f"git archive failed in {folder}")


def read_entry(text):
    """{'name', 'offset', 'terms'}, without what the entry lacks."""
    fields = defaultdict(str)
    for line in text.splitlines():
        if line[:2] in ("%S", "%T", "%U", "%N", "%O"):
            fields[line[1]] += line[11:].strip()
    entry = {"name": " ".join(fields["N"].split())}
    terms = (fields["S"] + fields["T"] + fields["U"]).replace(" ", "").strip(",")
    if terms and fields["O"]:
        if not re.fullmatch(rf"{NUMBER}(?:,{NUMBER})*", terms):
            sys.exit(f"unexpected terms: {terms[:100]}")
        entry["terms"] = terms
        entry["offset"] = int(fields["O"].split(",")[0])
    return entry


def write_blocks(folder, lines, size=1000, suffix=".txt", header=""):
    """Writes (id, line) pairs to one file for each 1,000 ids (000.txt, ...) or 10,000 ids (00.txt, ...), and
    removes files left over from an earlier run."""
    blocks = defaultdict(list)
    for id, line in lines:
        blocks[id // size].append(line)
    folder.mkdir(parents=True, exist_ok=True)
    width = 3 if size == 1000 else 2
    names = {f"{block:0{width}}{suffix}" for block in blocks}
    for old in folder.glob(f"[0-9]*{suffix}"):
        if old.name not in names:
            old.unlink()
    for block, texts in blocks.items():
        (folder / f"{block:0{width}}{suffix}").write_text(header + "".join(texts), encoding="utf-8", newline="\n")


def write_names(path, names):
    with open(path, "w", encoding="utf-8", newline="\n") as file:
        file.writelines(f"A{id:06} {name}\n" for id, name in names)


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    oeis = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).parent.parent / "reference"

    entries = sorted((id, read_entry(text)) for id, text in entries_at_head(oeis))
    with_terms = [(id, entry) for id, entry in entries if "terms" in entry]
    write_blocks(out / "terms", ((id, f"A{id:06} {e['offset']} {e['terms']} {e['name']}\n") for id, e in with_terms))
    write_names(out / "names.txt", ((id, entry["name"]) for id, entry in entries))
    files = git(oeis, "ls-tree", "-r", "--name-only", "HEAD", "files/")
    with_bfile = re.findall(r"^files/A\d{3}/b(\d{6})\.txt$", files, flags=re.MULTILINE)
    (out / "bfiles.txt").write_text("".join(f"A{id}\n" for id in sorted(with_bfile)), encoding="utf-8", newline="\n")
    snapshot = {
        "oeis_commit": git(oeis, "rev-parse", "HEAD"),
        "oeis_date": git(oeis, "log", "-1", "--format=%cs"),
        "sequences": len(entries),
        "sequences_with_terms": len(with_terms),
        "sequences_with_bfile": len(with_bfile),
    }
    (out / "snapshot.json").write_text(json.dumps(snapshot, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(snapshot, indent=2))


if __name__ == "__main__":
    main()
