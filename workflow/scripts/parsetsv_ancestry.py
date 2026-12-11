#!/usr/bin/env python3
"""
Hybrid index and heterozygosity per fish, from the two ancestry-HMM posterior
files. A faster drop-in for Schumerlab's parsetsv_ancestry_v2.pl, with the
same rules and the same output.

usage: python3 parsetsv_ancestry.py par1.tsv[.gz] par2.tsv[.gz] [--threads N] > out.tsv
  --threads N   handle N fish at once on N CPU cores (default 1)

Input: two tab-separated files, one row per fish, one column per site, first
column = fish name, first line = header.
  par1 file: P(homozygous par1 = birchmanni) at each site
  par2 file: P(homozygous par2 = malinche) at each site

Calls at each site (as the Perl script):
  par1 >= 0.95 and par2 <= 0.05  -> homozygous par1:  bir + 1
  par2 >= 0.95 and par1 <= 0.05  -> homozygous par2:  mal + 1
  par1 + par2 <= 0.1             -> heterozygous:     bir + 0.5, mal + 0.5, het + 1
  anything else, or NA           -> skipped

Output: name, malcount, bircount, hybrid_index = mal / (mal + bir),
heterozygosity = het / sites called.

Differences from the Perl script:
  - each row is handled as one numpy array, and with --threads several fish
    are handled at once, so it is faster;
  - only one row of each file is in memory at a time;
  - fish names are printed unchanged (the Perl script also turns "NA" inside
    a name into "0.33");
  - it stops with an error if the two files' headers, fish names or number
    of columns differ (the Perl script doesn't check);
  - .gz input is read directly.
"""
import argparse
import gzip
import sys
from itertools import islice
from multiprocessing import Pool

import numpy as np


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def to_array(fields):
    # "NA" (or any non-number) -> nan; nan fails every test below, so it's skipped
    try:
        return np.array(fields, dtype=float)
    except ValueError:
        return np.array([f if f != "NA" else "nan" for f in fields], dtype=float)


def fmt(x):
    # print numbers as Perl does: 15 significant digits, no trailing ".0"
    return "NA" if x is None else "%.15g" % x


def one_fish(args):
    """Two matching rows -> the output line for that fish (or an error string)."""
    row, line1, line2, n_sites = args
    name1, rest1 = line1.rstrip("\n").split("\t", 1)
    name2, rest2 = line2.rstrip("\n").split("\t", 1)
    if name1 != name2:
        return f"ERROR row {row}: fish names differ: {name1} vs {name2}"
    p1, p2 = to_array(rest1.split("\t")), to_array(rest2.split("\t"))
    if len(p1) != n_sites or len(p2) != n_sites:
        return f"ERROR row {row} ({name1}): wrong number of columns"

    hom1 = (p1 >= 0.95) & (p2 <= 0.05)
    hom2 = (p2 >= 0.95) & (p1 <= 0.05)
    het = (p1 + p2 <= 0.1) & ~hom1 & ~hom2
    n_hom1, n_hom2, n_het = int(hom1.sum()), int(hom2.sum()), int(het.sum())

    bir = n_hom1 + 0.5 * n_het
    mal = n_hom2 + 0.5 * n_het
    called = n_hom1 + n_hom2 + n_het
    hybrid_index = mal / (mal + bir) if mal + bir > 0 else None
    heterozygosity = n_het / called if called > 0 else None
    return f"{name1}\t{fmt(mal)}\t{fmt(bir)}\t{fmt(hybrid_index)}\t{fmt(heterozygosity)}\n"


def main():
    ap = argparse.ArgumentParser(description="hybrid index and heterozygosity per fish")
    ap.add_argument("par1"); ap.add_argument("par2")
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()

    f1, f2 = open_text(args.par1), open_text(args.par2)
    h1, h2 = f1.readline().rstrip("\n"), f2.readline().rstrip("\n")
    if h1 != h2:
        sys.exit("the two files have different headers (sites)")
    n_sites = h1.count("\t")

    jobs = ((row, l1, l2, n_sites) for row, (l1, l2) in enumerate(zip(f1, f2), start=1))
    out = sys.stdout
    out.write("\tmalcount\tbircount\thybrid_index\theterzygosity\n")
    if args.threads > 1:
        # read 2 fish per core at a time, so memory stays small however big the file
        with Pool(args.threads) as pool:
            while True:
                batch = list(islice(jobs, 2 * args.threads))
                if not batch:
                    break
                for res in pool.map(one_fish, batch):   # keeps file order
                    if res.startswith("ERROR"):
                        pool.terminate(); sys.exit(res)
                    out.write(res)
    else:
        for res in map(one_fish, jobs):
            if res.startswith("ERROR"):
                sys.exit(res)
            out.write(res)

    # both files should end together
    if f1.readline() or f2.readline():
        sys.exit("the two files have different numbers of fish")


if __name__ == "__main__":
    main()
