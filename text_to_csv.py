"""
Convert the tab-separated cBioPortal files in a folder (e.g. brca_tcga_pan_can_atlas_2018)
into comma-separated .csv files.

- Lines starting with '#' (cBioPortal metadata rows, MAF "#version" lines)
  are skipped, so the first non-# line becomes the CSV header.
- Values containing commas or quotes are quoted correctly by the csv module.
- Each output is written next to its source as <name>.csv.

Usage:
    python text_to_csv.py                          # converts the default folder below
    python text_to_csv.py "path/to/brca_tcga_pan_can_atlas_2018"
    python text_to_csv.py data_clinical_patient.txt data_cna_hg19.seg
    python text_to_csv.py --keep-comments ...      # keep the '#' metadata rows
"""

import csv
import sys
from pathlib import Path

DEFAULT_FOLDER = Path(__file__).resolve().parent / "brca_tcga_pan_can_atlas_2018"
EXTENSIONS = {".txt", ".seg", ".tsv", ".maf"}

# Some files (e.g. data_mutations.txt) have very long fields
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def convert(src: Path, keep_comments: bool = False) -> Path:
    dst = src.with_suffix(".csv")
    rows = 0
    with open(src, newline="", encoding="utf-8", errors="replace") as fin, \
         open(dst, "w", newline="", encoding="utf-8") as fout:
        lines = (ln for ln in fin if keep_comments or not ln.startswith("#"))
        reader = csv.reader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        writer = csv.writer(fout)
        for row in reader:
            writer.writerow(row)
            rows += 1
    print(f"{src.name} -> {dst.name}  ({rows - 1} data rows)")
    return dst


def main(args):
    keep = "--keep-comments" in args
    args = [a for a in args if a != "--keep-comments"]
    targets = [Path(a) for a in args] or [DEFAULT_FOLDER]

    files = []
    for t in targets:
        if t.is_dir():
            files += sorted(p for p in t.iterdir()
                            if p.suffix.lower() in EXTENSIONS and p.is_file())
        elif t.is_file():
            files.append(t)
        else:
            print(f"Not found: {t}")

    if not files:
        print("No files to convert.")
        return
    for f in files:
        convert(f, keep)


if __name__ == "__main__":
    main(sys.argv[1:])