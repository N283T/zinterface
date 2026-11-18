"""Verify that every benchmark ligand / chain exists in its structure.

Prints one line per entry with the atom count and element composition of
side 1, and exits non-zero if any entry cannot be resolved.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter

from common import BENCHMARK_TSV, load_benchmark, load_structure, polymer_chains


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--benchmark", default=BENCHMARK_TSV)
    ap.add_argument("ids", nargs="*", help="subset of PDB ids")
    args = ap.parse_args()

    failures = 0
    for e in load_benchmark(args.benchmark, args.ids or None):
        try:
            st = load_structure(e.pdb_id)
        except Exception as exc:  # noqa: BLE001 - report and continue
            print(f"{e.pdb_id}\tFAIL\tcannot read structure: {exc}")
            failures += 1
            continue
        chains = polymer_chains(st)
        elems: Counter[str] = Counter()
        nres = 0
        for ch in st[0]:
            for r in ch:
                if e.is_ppi and r.het_flag != "A":
                    continue  # PPI side 1 = ATOM records of the chain
                if e.is_side1(ch.name, r.seqid.num, r.name):
                    nres += 1
                    elems.update(a.element.name for a in r)
        if nres == 0:
            print(f"{e.pdb_id}\tFAIL\tside 1 not found ({e.zinterface_select1()})")
            failures += 1
            continue
        if e.is_ppi and e.chain not in chains:
            print(f"{e.pdb_id}\tFAIL\tchain {e.chain} is not a polymer chain")
            failures += 1
            continue
        partners = [c for c in chains if c != e.chain] if e.is_ppi else chains
        comp = " ".join(f"{k}{v}" for k, v in sorted(elems.items()))
        print(
            f"{e.pdb_id}\tOK\t{e.zinterface_select1()}\tresidues={nres}"
            f"\tatoms={sum(elems.values())}\t{comp}\tpolymer_chains={','.join(partners)}"
        )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
