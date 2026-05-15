"""One-off: fix atom-name column alignment in ESM-Atlas MGnify PDB files.

ESM-Atlas writes some single-element atom names starting at column 13 instead of
column 14 (PDB v3 spec: single-character element abbreviations must be right-aligned
in cols 13-14, leaving col 13 as a leading space). TM-align reads column-strict
and silently drops these atoms, returning zero TM-score lines.

This script normalizes every .pdb file under data/structures/mgnify/ in place.
Idempotent: already-normalized lines are skipped.

After running this, re-running TM-align recovers the ~50% MGnify entries that
were previously dropped.
"""
from __future__ import annotations
from pathlib import Path


def normalize_line(line: str) -> str:
    if not (line.startswith("ATOM") or line.startswith("HETATM")):
        return line
    if len(line) < 78:
        return line
    elem = line[76:78].strip()
    if len(elem) != 1:
        return line
    if line[12] == " ":
        return line  # already normalized
    atom_name = line[12:16].rstrip()
    new_atom = (" " + atom_name).ljust(4)
    return line[:12] + new_atom + line[16:]


def normalize_file(path: Path) -> int:
    """Normalize one PDB in place. Returns number of lines changed."""
    raw = path.read_text()
    out_lines = []
    changed = 0
    for line in raw.split("\n"):
        new_line = normalize_line(line)
        if new_line != line:
            changed += 1
        out_lines.append(new_line)
    if changed:
        path.write_text("\n".join(out_lines))
    return changed


def main() -> None:
    mgnify_dir = Path("data/structures/mgnify")
    files = sorted(mgnify_dir.glob("*.pdb"))
    print(f"Normalizing {len(files)} MGnify PDB files...")
    files_changed = 0
    total_lines = 0
    for f in files:
        n = normalize_file(f)
        if n:
            files_changed += 1
            total_lines += n
    print(f"Done. {files_changed}/{len(files)} files modified, {total_lines} atom lines fixed.")


if __name__ == "__main__":
    main()
