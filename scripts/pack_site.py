"""Packs what the page needs to know about the native sequences into web/data: their names and published terms.

usage: python scripts/pack_site.py path/to/seqcalc

Run it after adding native sequences. seqcalc says which ones there are, and the names and terms come from the folder
reference/ (made by import_oeis.py). The page can compute a sequence without this, but it couldn't be found by name, and
its terms would never be labeled as Published.

Output, with only native sequences in it:
  terms/045.txt  "A045000 offset term,term,... name" per line, split by thousands of A-numbers
  names/04.txt   "A045000 name" per line, split by ten thousands. A search reads them in order, until it has enough
  snapshot.json  the commit of the OEIS export, the number of sequences, and which files names/ has
"""

import json
import subprocess
import sys
from pathlib import Path

from import_oeis import write_blocks

ROOT = Path(__file__).parent.parent
REFERENCE = ROOT / "reference"
SITE = ROOT / "web" / "data"


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    if not (REFERENCE / "snapshot.json").exists():
        sys.exit("there is no reference data: run scripts/import_oeis.py first")
    command = [str(Path(sys.argv[1]).resolve()), "--list"]
    output = subprocess.run(command, check=True, capture_output=True, text=True).stdout
    native = output.split()

    entries = {}
    for block in sorted({id[1:4] for id in native}):
        for line in (REFERENCE / "terms" / f"{block}.txt").read_text(encoding="utf-8").splitlines():
            entries[line[:7]] = line
    missing = [id for id in native if id not in entries]
    if missing:
        sys.exit(f"no published terms for {' '.join(missing)}")

    write_blocks(SITE / "terms", ((int(id[1:]), entries[id] + "\n") for id in native))
    names = ((int(id[1:]), f"{id} {entries[id].split(' ', 3)[3]}\n") for id in native)
    write_blocks(SITE / "names", names, size=10000)
    source = json.loads((REFERENCE / "snapshot.json").read_text())
    snapshot = {"oeis_commit": source["oeis_commit"], "oeis_date": source["oeis_date"], "sequences": len(native),
                "name_files": sorted(file.stem for file in (SITE / "names").glob("*.txt"))}
    (SITE / "snapshot.json").write_text(json.dumps(snapshot) + "\n", encoding="utf-8", newline="\n")
    print(f"packed {len(native)} sequences")


if __name__ == "__main__":
    main()
