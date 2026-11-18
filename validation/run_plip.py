"""Run PLIP on the benchmark set and normalise its XML report to the common TSV.

For each entry the structure is reduced to the common view (model 1, first
altloc, no hydrogens), written as PDB with gemmi, and analysed with the PLIP
command line (PLIP adds its own polar hydrogens with OpenBabel). The XML report
is parsed and every interaction is mapped back to residues/atom names through
the atom serial numbers of the PDB file we wrote.

Only interactions between side 1 (the benchmark ligand, or the selected chain
for protein-protein entries) and ATOM-record residues of the partner side are
kept, which mirrors `zinterface --select1 <ligand> --select2 polymer`.

Outputs (gitignored):
    out/plip/<pdb>.tsv          normalised interactions
    out/plip/status.tsv         per-entry status
    out/work/plip/<pdb>.pdb     PLIP input
    out/work/plip/<pdb>_report.xml
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

from common import (
    BENCHMARK_TSV,
    MISSING,
    OUT_DIR,
    Entry,
    fmt_float,
    load_benchmark,
    load_structure,
    polymer_chains,
    write_status,
    write_tsv,
)


@dataclass(frozen=True)
class AtomInfo:
    name: str
    resname: str
    chain: str
    resseq: int
    icode: str
    is_atom_record: bool

    @property
    def res_key(self) -> tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)


def read_pdb_atoms(path: Path) -> dict[int, AtomInfo]:
    atoms: dict[int, AtomInfo] = {}
    with open(path) as fh:
        for line in fh:
            rec = line[:6]
            if rec not in ("ATOM  ", "HETATM"):
                continue
            serial = int(line[6:11])
            atoms[serial] = AtomInfo(
                name=line[12:16].strip(),
                resname=line[17:20].strip(),
                chain=line[21].strip(),
                resseq=int(line[22:26]),
                icode=line[26].strip() or MISSING,
                is_atom_record=rec == "ATOM  ",
            )
    return atoms


def prepare_pdb(entry: Entry, path: Path) -> list[str]:
    st = load_structure(entry.pdb_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    st.write_pdb(str(path))
    return polymer_chains(st)


def run_plip_cli(entry: Entry, pdb: Path, workdir: Path, chains: list[str]) -> Path:
    cmd = ["plip", "-f", str(pdb), "-x", "-o", str(workdir), "--nofixfile", "-q"]
    if entry.is_ppi:
        receptor = [c for c in chains if c != entry.chain]
        cmd += ["--chains", repr([receptor, [entry.chain]])]
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    report = workdir / f"{pdb.stem}_report.xml"
    if proc.returncode != 0 or not report.exists():
        tail = (proc.stderr or proc.stdout).strip().splitlines()[-3:]
        raise RuntimeError(f"plip failed (rc={proc.returncode}): {' | '.join(tail)}")
    return report


def _text(node: ET.Element, tag: str) -> str:
    child = node.find(tag)
    return child.text.strip() if child is not None and child.text else ""


def _idx_list(node: ET.Element, tag: str) -> list[int]:
    child = node.find(tag)
    if child is None:
        return []
    return [int(i.text) for i in child.findall("idx") if i.text]


def _ids(node: ET.Element, tag: str) -> list[int]:
    t = _text(node, tag)
    return [int(t)] if t else []


class Normaliser:
    def __init__(self, entry: Entry, atoms: dict[int, AtomInfo]):
        self.entry = entry
        self.atoms = atoms
        self.rows: list[dict[str, str]] = []
        self.dropped = 0
        self.inconsistent = 0

    def _residue(self, serials: list[int]) -> AtomInfo | None:
        if not serials or any(s not in self.atoms for s in serials):
            return None
        infos = [self.atoms[s] for s in serials]
        keys = {i.res_key for i in infos}
        if len(keys) != 1:
            return None
        return infos[0]

    def add(
        self,
        interaction: str,
        detail: str,
        lig: list[int],
        prot: list[int],
        distance: str = "",
        angle: str = "",
        angle2: str = "",
        offset: str = "",
        xml_res: tuple[str, str] | None = None,
    ) -> None:
        r1 = self._residue(lig)
        r2 = self._residue(prot)
        if r1 is None or r2 is None:
            self.dropped += 1
            return
        if xml_res is not None and (str(r2.resseq), r2.chain) != xml_res:
            # PLIP's reported partner residue disagrees with the atom serials.
            self.inconsistent += 1
        if not self.entry.is_side1(r1.chain, r1.resseq, r1.resname):
            return
        if self.entry.is_ppi and not r1.is_atom_record:
            return
        if not r2.is_atom_record or r2.res_key == r1.res_key:
            return
        if self.entry.is_ppi and r2.chain == self.entry.chain:
            return
        self.rows.append(
            {
                "interaction": interaction,
                "detail": detail,
                "model": "1",
                "chain1": r1.chain,
                "resseq1": str(r1.resseq),
                "icode1": r1.icode,
                "resname1": r1.resname,
                "atoms1": ",".join(self.atoms[s].name for s in lig),
                "chain2": r2.chain,
                "resseq2": str(r2.resseq),
                "icode2": r2.icode,
                "resname2": r2.resname,
                "atoms2": ",".join(self.atoms[s].name for s in prot),
                "distance_A": fmt_float(distance),
                "angle_deg": fmt_float(angle),
                "angle2_deg": fmt_float(angle2),
                "offset_A": fmt_float(offset),
            }
        )


def normalise(entry: Entry, report: Path, atoms: dict[int, AtomInfo]) -> Normaliser:
    norm = Normaliser(entry, atoms)
    root = ET.parse(report).getroot()
    for site in root.iter("bindingsite"):
        inter = site.find("interactions")
        if inter is None:
            continue

        def res(node: ET.Element) -> tuple[str, str]:
            return (_text(node, "resnr"), _text(node, "reschain"))

        for n in inter.iter("hydrophobic_interaction"):
            norm.add(
                "hydrophobic",
                MISSING,
                _ids(n, "ligcarbonidx"),
                _ids(n, "protcarbonidx"),
                distance=_text(n, "dist"),
                xml_res=res(n),
            )
        for n in inter.iter("hydrogen_bond"):
            protisdon = _text(n, "protisdon") == "True"
            don, acc = _ids(n, "donoridx"), _ids(n, "acceptoridx")
            lig, prot = (acc, don) if protisdon else (don, acc)
            norm.add(
                "hbond",
                "donor2" if protisdon else "donor1",
                lig,
                prot,
                distance=_text(n, "dist_d-a"),
                angle=_text(n, "don_angle"),
                xml_res=res(n),
            )
        for n in inter.iter("water_bridge"):
            protisdon = _text(n, "protisdon") == "True"
            don, acc = _ids(n, "donor_idx"), _ids(n, "acceptor_idx")
            lig, prot = (acc, don) if protisdon else (don, acc)
            # distance = ligand-side heavy atom to water oxygen
            dist = _text(n, "dist_a-w") if protisdon else _text(n, "dist_d-w")
            norm.add(
                "water_bridge",
                MISSING,
                lig,
                prot,
                distance=dist,
                angle=_text(n, "water_angle"),
                angle2=_text(n, "don_angle"),
                xml_res=res(n),
            )
        for n in inter.iter("salt_bridge"):
            protispos = _text(n, "protispos") == "True"
            norm.add(
                "ionic",
                "cation2" if protispos else "cation1",
                _idx_list(n, "lig_idx_list"),
                _idx_list(n, "prot_idx_list"),
                distance=_text(n, "dist"),
                xml_res=res(n),
            )
        for n in inter.iter("pi_stack"):
            kind = _text(n, "type")
            norm.add(
                "pi_stacking",
                {"P": "parallel", "T": "tshaped"}.get(kind, kind.lower()),
                _idx_list(n, "lig_idx_list"),
                _idx_list(n, "prot_idx_list"),
                distance=_text(n, "centdist"),
                angle=_text(n, "angle"),
                offset=_text(n, "offset"),
                xml_res=res(n),
            )
        for n in inter.iter("pi_cation_interaction"):
            protcharged = _text(n, "protcharged") == "True"
            norm.add(
                "cation_pi",
                "cation2" if protcharged else "cation1",
                _idx_list(n, "lig_idx_list"),
                _idx_list(n, "prot_idx_list"),
                distance=_text(n, "dist"),
                offset=_text(n, "offset"),
                xml_res=res(n),
            )
        for n in inter.iter("halogen_bond"):
            norm.add(
                "halogen_bond",
                "donor1",
                _ids(n, "don_idx"),
                _ids(n, "acc_idx"),
                distance=_text(n, "dist"),
                angle=_text(n, "don_angle"),
                angle2=_text(n, "acc_angle"),
                xml_res=res(n),
            )
        for n in inter.iter("metal_complex"):
            metal, target = _ids(n, "metal_idx"), _ids(n, "target_idx")
            m = norm.atoms.get(metal[0]) if metal else None
            if m is not None and entry.is_side1(m.chain, m.resseq, m.resname):
                norm.add(
                    "metal",
                    "metal1",
                    metal,
                    target,
                    distance=_text(n, "dist"),
                )
            else:
                norm.add(
                    "metal",
                    "metal2",
                    target,
                    metal,
                    distance=_text(n, "dist"),
                )
    return norm


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--benchmark", type=Path, default=BENCHMARK_TSV)
    ap.add_argument("--out", type=Path, default=OUT_DIR / "plip")
    ap.add_argument("--work", type=Path, default=OUT_DIR / "work" / "plip")
    ap.add_argument("ids", nargs="*", help="subset of PDB ids")
    args = ap.parse_args()

    status = []
    for entry in load_benchmark(args.benchmark, args.ids or None):
        try:
            pdb = args.work / f"{entry.key}.pdb"
            chains = prepare_pdb(entry, pdb)
            report = run_plip_cli(entry, pdb, args.work, chains)
            norm = normalise(entry, report, read_pdb_atoms(pdb))
            write_tsv(norm.rows, args.out / f"{entry.key}.tsv")
            msg = []
            if norm.dropped:
                msg.append(f"{norm.dropped} records with unmappable atoms")
            if norm.inconsistent:
                msg.append(
                    f"{norm.inconsistent} records whose atom serials disagree with resnr"
                )
            if not norm.rows:
                msg.append("no interactions for side 1 (ligand not analysed by PLIP?)")
            st = "ok" if norm.rows and not norm.inconsistent else "warn"
            status.append((entry.key, st, len(norm.rows), "; ".join(msg) or MISSING))
            print(
                f"{entry.key}: {len(norm.rows)} rows {'; '.join(msg)}", file=sys.stderr
            )
        except Exception as exc:  # noqa: BLE001 - record the failure and continue
            status.append((entry.key, "failed", 0, str(exc)))
            print(f"{entry.key}: FAILED {exc}", file=sys.stderr)
    write_status(args.out / "status.tsv", status)
    return 0 if all(s[1] != "failed" for s in status) else 1


if __name__ == "__main__":
    sys.exit(main())
