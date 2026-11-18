"""Shared helpers for the zinterface validation harness.

Everything here is oracle-agnostic: benchmark loading, structure preparation,
the common TSV schema and its writer/reader.
"""

from __future__ import annotations

import csv
import gzip
import math
import os
import shutil
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import gemmi

VALIDATION_DIR = Path(__file__).resolve().parent
OUT_DIR = VALIDATION_DIR / "out"
DATA_DIR = VALIDATION_DIR / "data"  # downloaded structures (gitignored)
BENCHMARK_TSV = VALIDATION_DIR / "benchmark_set.tsv"

MMCIF_ROOT = Path(
    os.environ.get(
        "ZINTERFACE_MMCIF_ROOT",
        Path.home() / "pdb/data/structures/divided/mmCIF",
    )
)
CCD_PATH = Path(
    os.environ.get(
        "ZINTERFACE_CCD",
        Path.home() / "pdb/data/monomers/components.cif.gz",
    )
)

SCHEMA = [
    "interaction",
    "detail",
    "model",
    "chain1",
    "resseq1",
    "icode1",
    "resname1",
    "atoms1",
    "chain2",
    "resseq2",
    "icode2",
    "resname2",
    "atoms2",
    "distance_A",
    "angle_deg",
    "angle2_deg",
    "offset_A",
]

INTERACTION_TYPES = [
    "hbond",
    "weak_hbond",
    "halogen_bond",
    "ionic",
    "pi_stacking",
    "cation_pi",
    "hydrophobic",
    "metal",
    "water_bridge",
    "clash",
]

MISSING = "."


@dataclass(frozen=True)
class Entry:
    """One benchmark row.

    Protein-ligand entries name a single ligand residue. Protein-protein
    entries have ``resname == resseq == "."`` and select the whole chain
    ``chain`` as side 1; side 2 is every other polymer chain.
    """

    pdb_id: str
    resname: str
    chain: str
    resseq: str
    note: str

    @property
    def is_ppi(self) -> bool:
        return self.resname == MISSING

    @property
    def key(self) -> str:
        return self.pdb_id.lower()

    def zinterface_select1(self) -> str:
        if self.is_ppi:
            return f"polymer,chain:{self.chain}"
        return f"resname:{self.resname},chain:{self.chain},resseq:{self.resseq}"

    def is_side1(self, chain: str, resseq: int | str, resname: str) -> bool:
        if self.is_ppi:
            return chain == self.chain
        return (
            chain == self.chain
            and str(resseq) == self.resseq
            and resname == self.resname
        )


def load_benchmark(
    path: Path = BENCHMARK_TSV, ids: list[str] | None = None
) -> list[Entry]:
    entries = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(
            (line for line in fh if not line.startswith("#")), delimiter="\t"
        ):
            entries.append(
                Entry(
                    pdb_id=row["pdb_id"].strip().lower(),
                    resname=row["ligand_resname"].strip(),
                    chain=row["ligand_chain"].strip(),
                    resseq=row["ligand_resseq"].strip(),
                    note=row.get("note", "").strip(),
                )
            )
    if ids:
        wanted = {i.lower() for i in ids}
        entries = [e for e in entries if e.key in wanted]
        missing = wanted - {e.key for e in entries}
        if missing:
            raise SystemExit(f"not in benchmark: {', '.join(sorted(missing))}")
    return entries


def mmcif_path(pdb_id: str, download: bool = True) -> Path:
    """Local mirror path, falling back to a cached RCSB download in data/."""
    pdb_id = pdb_id.lower()
    local = MMCIF_ROOT / pdb_id[1:3] / f"{pdb_id}.cif.gz"
    if local.exists():
        return local
    cached = DATA_DIR / f"{pdb_id}.cif.gz"
    if cached.exists():
        return cached
    if not download:
        raise FileNotFoundError(local)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
    with urllib.request.urlopen(url, timeout=60) as resp, open(cached, "wb") as fh:
        shutil.copyfileobj(resp, fh)
    return cached


def load_structure(pdb_id: str, keep_hydrogens: bool = False) -> gemmi.Structure:
    """First model, first alternate location, no hydrogens (by default).

    This is the common "view" of the structure that every oracle sees.
    """
    st = gemmi.read_structure(str(mmcif_path(pdb_id)))
    st.setup_entities()
    while len(st) > 1:
        del st[len(st) - 1]
    st.remove_alternative_conformations()
    if not keep_hydrogens:
        st.remove_hydrogens()
    return st


def is_polymer_residue(res: gemmi.Residue) -> bool:
    return res.entity_type == gemmi.EntityType.Polymer


def polymer_chains(st: gemmi.Structure) -> list[str]:
    seen: list[str] = []
    for ch in st[0]:
        if any(is_polymer_residue(r) for r in ch) and ch.name not in seen:
            seen.append(ch.name)
    return seen


def polymer_residue_keys(st: gemmi.Structure) -> set[tuple[str, int, str]]:
    keys = set()
    for ch in st[0]:
        for r in ch:
            if is_polymer_residue(r):
                keys.add((ch.name, r.seqid.num, icode_str(r.seqid.icode)))
    return keys


def icode_str(icode: str) -> str:
    icode = icode.strip()
    return icode if icode else MISSING


def fmt_float(value: float | str | None, ndigits: int = 2) -> str:
    if value is None or value == "" or value == MISSING:
        return MISSING
    try:
        v = float(value)
    except (TypeError, ValueError):
        return MISSING
    if math.isnan(v):
        return MISSING
    return f"{v:.{ndigits}f}"


def _sort_key(row: dict[str, str]):
    def num(x: str) -> int:
        try:
            return int(x)
        except ValueError:
            return 0

    return (
        row["interaction"],
        row["chain1"],
        num(row["resseq1"]),
        row["icode1"],
        row["chain2"],
        num(row["resseq2"]),
        row["icode2"],
        row["detail"],
        row["atoms1"],
        row["atoms2"],
    )


def write_tsv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    unique = {tuple(r[c] for c in SCHEMA): r for r in rows}
    ordered = sorted(unique.values(), key=_sort_key)
    with open(path, "w", newline="") as fh:
        fh.write("\t".join(SCHEMA) + "\n")
        fh.writelines("\t".join(str(r[c]) for c in SCHEMA) + "\n" for r in ordered)


def read_tsv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        lines = [line for line in fh if line.strip() and not line.startswith("#")]
    if not lines:
        return []
    reader = csv.DictReader(lines, delimiter="\t")
    missing = [c for c in SCHEMA if c not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")
    return list(reader)


def write_status(path: Path, rows: list[tuple[str, str, int, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("pdb_id\tstatus\tn_rows\tmessage\n")
        for pdb_id, status, n, msg in rows:
            msg = " ".join(str(msg).split())
            fh.write(f"{pdb_id}\t{status}\t{n}\t{msg}\n")
