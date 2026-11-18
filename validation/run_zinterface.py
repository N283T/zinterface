"""Run a zinterface binary over the benchmark set.

For every entry this runs

    zinterface --select1 <side 1> --select2 polymer [extra args] <structure>

and stores stdout (the common TSV schema) as out/zinterface/<pdb>.tsv.

By default the structure is the same "common view" the oracles see (model 1,
first altloc, no hydrogens) written as mmCIF to out/work/common/<pdb>.cif, so
that differences come from interaction criteria, not from structure handling.
Use --raw to feed the original mirror file instead.

Examples:
    python run_zinterface.py --bin ../zig-out/bin/zinterface
    python run_zinterface.py --bin ../zig-out/bin/zinterface 1eve 3ptb -- --some-flag
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from common import (
    BENCHMARK_TSV,
    MISSING,
    OUT_DIR,
    VALIDATION_DIR,
    load_benchmark,
    load_structure,
    mmcif_path,
    write_status,
)


def main() -> int:
    argv = sys.argv[1:]
    extra: list[str] = []
    if "--" in argv:
        i = argv.index("--")
        argv, extra = argv[:i], argv[i + 1 :]

    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--bin",
        type=Path,
        default=VALIDATION_DIR.parent / "zig-out" / "bin" / "zinterface",
    )
    ap.add_argument("--benchmark", type=Path, default=BENCHMARK_TSV)
    ap.add_argument("--out", type=Path, default=OUT_DIR / "zinterface")
    ap.add_argument("--work", type=Path, default=OUT_DIR / "work" / "common")
    ap.add_argument("--select2", default="polymer")
    ap.add_argument("--raw", action="store_true", help="use the original mmCIF file")
    ap.add_argument("ids", nargs="*", help="subset of PDB ids")
    args = ap.parse_args(argv)

    if not args.bin.exists():
        print(f"zinterface binary not found: {args.bin}", file=sys.stderr)
        return 2

    status = []
    for entry in load_benchmark(args.benchmark, args.ids or None):
        if args.raw:
            structure = mmcif_path(entry.pdb_id)
        else:
            structure = args.work / f"{entry.key}.cif"
            structure.parent.mkdir(parents=True, exist_ok=True)
            load_structure(entry.pdb_id).make_mmcif_document().write_file(
                str(structure)
            )
        cmd = [
            str(args.bin),
            "--select1",
            entry.zinterface_select1(),
            "--select2",
            args.select2,
            *extra,
            str(structure),
        ]
        proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
        out = args.out / f"{entry.key}.tsv"
        out.parent.mkdir(parents=True, exist_ok=True)
        if proc.returncode != 0:
            msg = (proc.stderr.strip().splitlines() or ["(no stderr)"])[-1]
            status.append((entry.key, "failed", 0, f"rc={proc.returncode}: {msg}"))
            print(f"{entry.key}: FAILED rc={proc.returncode} {msg}", file=sys.stderr)
            out.unlink(missing_ok=True)
            continue
        out.write_text(proc.stdout)
        n = max(0, len([line for line in proc.stdout.splitlines() if line.strip()]) - 1)
        status.append((entry.key, "ok", n, MISSING))
        print(f"{entry.key}: {n} rows", file=sys.stderr)
    write_status(args.out / "status.tsv", status)
    return 0 if all(s[1] == "ok" for s in status) else 1


if __name__ == "__main__":
    sys.exit(main())
