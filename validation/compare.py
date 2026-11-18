"""Compare interaction TSVs (common schema) at the residue-pair level.

Two directories of `<pdb>.tsv` files are compared: a *test* set (normally
zinterface output) and an *oracle* set (PLIP or ProLIF). An interaction is
reduced to the key

    (pdb, interaction, chain1, resseq1, icode1, resname1, chain2, resseq2, icode2, resname2)

i.e. interaction type + side-1 residue + partner residue, ignoring atom detail
(`--detail` adds the `detail` column to the key, e.g. donor direction or
parallel/T-shaped). Per interaction type the script reports how many keys
both sets share, how many only the oracle or only the test set has, and the
precision/recall of the test set against the oracle.

Examples:
    python compare.py out/zinterface out/plip
    python compare.py out/plip out/prolif --test-label plip --oracle-label prolif
    python compare.py out/zinterface out/plip --details --types hbond,ionic
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from common import BENCHMARK_TSV, INTERACTION_TYPES, MISSING, load_benchmark, read_tsv

Key = tuple[str, ...]


@dataclass
class Hit:
    """All rows that collapse onto one residue-pair key."""

    distances: list[float] = field(default_factory=list)
    atoms: list[str] = field(default_factory=list)
    details: set[str] = field(default_factory=set)

    def add(self, row: dict[str, str]) -> None:
        try:
            self.distances.append(float(row["distance_A"]))
        except ValueError:
            pass
        self.atoms.append(f"{row['atoms1']}-{row['atoms2']}")
        self.details.add(row["detail"])

    @property
    def min_distance(self) -> str:
        return f"{min(self.distances):.2f}" if self.distances else MISSING


def _norm_icode(v: str) -> str:
    v = (v or "").strip()
    return MISSING if v in ("", "?", "_") else v


def collapse(
    pdb: str, rows: list[dict[str, str]], use_detail: bool, ppi_chain: str | None
) -> dict[Key, Hit]:
    out: dict[Key, Hit] = defaultdict(Hit)
    for r in rows:
        if ppi_chain is not None and r["chain2"] == ppi_chain:
            continue  # intra-chain contact in a protein-protein entry
        if (r["chain1"], r["resseq1"], _norm_icode(r["icode1"])) == (
            r["chain2"],
            r["resseq2"],
            _norm_icode(r["icode2"]),
        ):
            continue  # self pair
        key = (
            pdb,
            r["interaction"],
            r["detail"] if use_detail else "",
            r["chain1"],
            r["resseq1"],
            _norm_icode(r["icode1"]),
            r["resname1"],
            r["chain2"],
            r["resseq2"],
            _norm_icode(r["icode2"]),
            r["resname2"],
        )
        out[key].add(r)
    return out


def tsv_files(directory: Path) -> dict[str, Path]:
    files = {}
    for p in sorted(directory.glob("*.tsv")):
        if p.stem != "status":
            files[p.stem.lower()] = p
    return files


@dataclass
class Counts:
    both: int = 0
    only_oracle: int = 0
    only_test: int = 0

    def add(self, other: Counts) -> None:
        self.both += other.both
        self.only_oracle += other.only_oracle
        self.only_test += other.only_test

    @property
    def precision(self) -> str:
        n = self.both + self.only_test
        return f"{self.both / n:.3f}" if n else MISSING

    @property
    def recall(self) -> str:
        n = self.both + self.only_oracle
        return f"{self.both / n:.3f}" if n else MISSING

    @property
    def f1(self) -> str:
        p = self.both + self.only_test
        r = self.both + self.only_oracle
        if not p or not r or not self.both:
            return MISSING if not (p and r) else "0.000"
        prec, rec = self.both / p, self.both / r
        return f"{2 * prec * rec / (prec + rec):.3f}"


def format_table(header: list[str], rows: list[list[str]]) -> str:
    widths = [max(len(str(x)) for x in col) for col in zip(header, *rows, strict=True)]
    lines = ["  ".join(h.ljust(w) for h, w in zip(header, widths, strict=True))]
    lines.append("  ".join("-" * w for w in widths))
    for r in rows:
        lines.append("  ".join(str(x).ljust(w) for x, w in zip(r, widths, strict=True)))
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "test_dir", type=Path, help="directory with test TSVs (e.g. zinterface)"
    )
    ap.add_argument(
        "oracle_dir", type=Path, help="directory with oracle TSVs (e.g. out/plip)"
    )
    ap.add_argument("--test-label", default="zinterface")
    ap.add_argument(
        "--oracle-label", default=None, help="default: oracle directory name"
    )
    ap.add_argument("--benchmark", type=Path, default=BENCHMARK_TSV)
    ap.add_argument("--ids", default="", help="comma-separated subset of PDB ids")
    ap.add_argument(
        "--types",
        default="",
        help="comma-separated interaction types to compare (default: all seen)",
    )
    ap.add_argument(
        "--exclude-types",
        default="",
        help="comma-separated interaction types to skip (e.g. water_bridge)",
    )
    ap.add_argument(
        "--detail", action="store_true", help="include the detail column in the key"
    )
    ap.add_argument(
        "--per-entry", action="store_true", help="also print a per-entry table"
    )
    ap.add_argument("--details", action="store_true", help="list every disagreement")
    ap.add_argument("--tsv", type=Path, help="write the per-type table as TSV here")
    args = ap.parse_args()

    oracle_label = args.oracle_label or args.oracle_dir.name
    test_label = args.test_label
    entries = {e.key: e for e in load_benchmark(args.benchmark)}
    test_files = tsv_files(args.test_dir)
    oracle_files = tsv_files(args.oracle_dir)

    ids = sorted(set(test_files) | set(oracle_files))
    if args.ids:
        ids = [i.lower() for i in args.ids.split(",")]
    common_ids = [i for i in ids if i in test_files and i in oracle_files]
    missing = {
        i: [
            lbl
            for lbl, f in ((test_label, test_files), (oracle_label, oracle_files))
            if i not in f
        ]
        for i in ids
        if i not in common_ids
    }

    wanted = {t for t in args.types.split(",") if t}
    excluded = {t for t in args.exclude_types.split(",") if t}

    outcomes: list[tuple[str, str, str]] = []  # (pdb, type, both|oracle|test)
    disagreements: list[tuple[str, Key, Hit]] = []
    subtype_mismatch = 0
    test_types: set[str] = set()
    oracle_types: set[str] = set()

    for pdb in common_ids:
        entry = entries.get(pdb)
        ppi_chain = entry.chain if entry is not None and entry.is_ppi else None
        test = collapse(pdb, read_tsv(test_files[pdb]), args.detail, ppi_chain)
        oracle = collapse(pdb, read_tsv(oracle_files[pdb]), args.detail, ppi_chain)
        test_types.update(k[1] for k in test)
        oracle_types.update(k[1] for k in oracle)
        for key in set(test) | set(oracle):
            itype = key[1]
            if (wanted and itype not in wanted) or itype in excluded:
                continue
            if key in test and key in oracle:
                outcomes.append((pdb, itype, "both"))
                if not args.detail and test[key].details != oracle[key].details:
                    subtype_mismatch += 1
            elif key in oracle:
                outcomes.append((pdb, itype, "oracle"))
                disagreements.append((oracle_label, key, oracle[key]))
            else:
                outcomes.append((pdb, itype, "test"))
                disagreements.append((test_label, key, test[key]))

    # A type that only one tool reports anywhere (e.g. water bridges, which
    # ProLIF does not compute here) says nothing about agreement: show it, but
    # keep it out of TOTAL and the per-entry table.
    one_sided = (test_types ^ oracle_types) - excluded
    per_type: dict[str, Counts] = defaultdict(Counts)
    per_entry: dict[str, Counts] = defaultdict(Counts)
    for pdb, itype, outcome in outcomes:
        c = Counts(
            both=outcome == "both",
            only_oracle=outcome == "oracle",
            only_test=outcome == "test",
        )
        per_type[itype].add(c)
        if itype not in one_sided:
            per_entry[pdb].add(c)

    order = {t: i for i, t in enumerate(INTERACTION_TYPES)}
    types = sorted(per_type, key=lambda t: (order.get(t, 99), t))
    header = [
        "interaction",
        "both",
        f"only_{oracle_label}",
        f"only_{test_label}",
        "precision",
        "recall",
        "f1",
    ]
    total = Counts()
    table = []
    for t in types:
        c = per_type[t]
        if t in one_sided:
            table.append(
                [f"{t}*", c.both, c.only_oracle, c.only_test, MISSING, MISSING, MISSING]
            )
            continue
        total.add(c)
        table.append(
            [t, c.both, c.only_oracle, c.only_test, c.precision, c.recall, c.f1]
        )
    table.append(
        [
            "TOTAL",
            total.both,
            total.only_oracle,
            total.only_test,
            total.precision,
            total.recall,
            total.f1,
        ]
    )

    print(
        f"# residue-pair agreement: test={test_label} ({args.test_dir}) "
        f"vs oracle={oracle_label} ({args.oracle_dir})"
    )
    print(f"# entries compared: {len(common_ids)}  key includes detail: {args.detail}")
    if missing:
        for pdb, labels in sorted(missing.items()):
            print(f"# skipped {pdb}: no TSV from {', '.join(labels)}")
    print()
    print(format_table(header, table))
    for t in sorted(one_sided):
        who = test_label if t in test_types else oracle_label
        print(
            f"# {t}*: reported only by {who}; excluded from TOTAL and per-entry counts"
        )
    if not args.detail and subtype_mismatch:
        print(
            f"\n# {subtype_mismatch} shared keys differ in detail "
            "(donor direction, parallel/tshaped, ...); rerun with --detail to count them apart"
        )

    if args.per_entry:
        print()
        rows = []
        for pdb in common_ids:
            c = per_entry[pdb]
            rows.append(
                [pdb, c.both, c.only_oracle, c.only_test, c.precision, c.recall, c.f1]
            )
        print(format_table(["pdb"] + header[1:], rows))

    if args.details:
        print()
        print(
            f"# disagreements ({len(disagreements)}): source = the tool that reports the pair"
        )
        rows = []
        for source, key, hit in sorted(disagreements, key=lambda x: (x[1], x[0])):
            pdb, itype, _det, c1, s1, i1, n1, c2, s2, i2, n2 = key
            side1 = f"{c1}/{n1}{s1}{'' if i1 == MISSING else i1}"
            side2 = f"{c2}/{n2}{s2}{'' if i2 == MISSING else i2}"
            rows.append(
                [
                    pdb,
                    itype,
                    ",".join(sorted(hit.details)),
                    side1,
                    side2,
                    f"only_{source}",
                    hit.min_distance,
                    ";".join(sorted(set(hit.atoms)))[:80],
                ]
            )
        print(
            format_table(
                [
                    "pdb",
                    "interaction",
                    "detail",
                    "side1",
                    "side2",
                    "found_by",
                    "min_dist",
                    "atoms",
                ],
                rows,
            )
        )

    if args.tsv:
        args.tsv.parent.mkdir(parents=True, exist_ok=True)
        with open(args.tsv, "w") as fh:
            fh.write("\t".join(header) + "\n")
            fh.writelines("\t".join(str(x) for x in r) + "\n" for r in table)
    return 0


if __name__ == "__main__":
    sys.exit(main())
