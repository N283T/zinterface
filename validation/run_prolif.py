"""Run ProLIF on the benchmark set and write the common TSV schema.

Pipeline per entry (all from the same common view as run_plip.py: model 1,
first altloc, hydrogens stripped):

* receptor: hydrogens added by zhyd (reduce port; two passes so that no
  Asn/Gln/His flip moves heavy atoms), ATOM-record residues only, written as
  PDB and converted with MDAnalysis -> RDKit (explicit connectivity; bond
  orders and charges inferred from the explicit hydrogens).
* ligand: heavy atoms from the structure, bond orders/charges from the wwPDB
  Chemical Component Dictionary (CCD), a few SMARTS rules to set the usual
  charge state at pH ~7 (carboxylate, phosphate, sulfonate, aliphatic amine,
  amidine/guanidine), metal-ligand bonds as dative bonds, then hydrogens added
  with RDKit (``AddHs(addCoords=True)``).
* protein-protein entries: both sides are zhyd-protonated chains.

Outputs (gitignored):
    out/prolif/<pdb>.tsv        normalised interactions
    out/prolif/status.tsv       per-entry status (failures are recorded, not fatal)
    out/work/prolif/            intermediate files
    out/ccd/<CODE>.cif          CCD blocks extracted from components.cif.gz
"""

from __future__ import annotations

import argparse
import gzip
import os
import subprocess
import sys
import warnings
from pathlib import Path

import gemmi
from common import (
    BENCHMARK_TSV,
    CCD_PATH,
    MISSING,
    OUT_DIR,
    Entry,
    fmt_float,
    icode_str,
    load_benchmark,
    load_structure,
    write_status,
    write_tsv,
)
from rdkit import Chem, RDLogger
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")

ZHYD = Path(
    os.environ.get(
        "ZHYD",
        Path.home() / "ghq/github.com/N283T/zhyd/zig-out/bin/zhyd",
    )
)

# ProLIF interaction name -> (schema interaction, detail). ProLIF names are
# from the ligand's point of view (e.g. HBDonor = ligand donates).
PROLIF_MAP = {
    "Hydrophobic": ("hydrophobic", MISSING),
    "HBDonor": ("hbond", "donor1"),
    "HBAcceptor": ("hbond", "donor2"),
    "Cationic": ("ionic", "cation1"),
    "Anionic": ("ionic", "cation2"),
    "FaceToFace": ("pi_stacking", "parallel"),
    "EdgeToFace": ("pi_stacking", "tshaped"),
    "CationPi": ("cation_pi", "cation1"),
    "PiCation": ("cation_pi", "cation2"),
    "XBDonor": ("halogen_bond", "donor1"),
    "XBAcceptor": ("halogen_bond", "donor2"),
    "MetalDonor": ("metal", "metal1"),
    "MetalAcceptor": ("metal", "metal2"),
}

METALS = {
    "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE", "CO",
    "NI", "CU", "ZN", "CD", "HG", "PT", "PD", "AG", "AU", "MO", "W", "V", "CR",
}  # fmt: skip

# (SMARTS, formal charge for the atom mapped as :1). A -1 rule removes one H,
# a +1 rule adds one; atoms that are already charged are left alone.
CHARGE_RULES = [
    # carboxylic acid -> carboxylate
    ("[CX3](=O)[OX2H1:1]", -1),
    # phosphate / phosphonate OH -> O-
    ("[PX4](=O)[OX2H1:1]", -1),
    # sulfonic / sulfate OH -> O-
    ("[SX4](=O)(=O)[OX2H1:1]", -1),
    # amidine / guanidine: protonate the imine nitrogen
    ("[NX2;!a;!$(N-[O,N]);+0:1]=[CX3;!a](-[NX3;!a;+0;!$(N-C=O);!$(N-S(=O)=O)])", 1),
    # aliphatic amine (all neighbours sp3 C or H) -> ammonium
    ("[NX3;+0;!a;!$(N~[!#6;!#1]);!$(N-[#6]=,:[*]);!$(N-[#6]#*):1]", 1),
]
_CHARGE_PATTERNS = [(Chem.MolFromSmarts(s), q) for s, q in CHARGE_RULES]


# --------------------------------------------------------------------------
# CCD
# --------------------------------------------------------------------------


def ccd_blocks(codes: set[str], cache: Path) -> dict[str, gemmi.cif.Block]:
    cache.mkdir(parents=True, exist_ok=True)
    missing = {c for c in codes if not (cache / f"{c}.cif").exists()}
    if missing:
        current: str | None = None
        buf: list[str] = []

        def flush() -> None:
            if current in missing:
                (cache / f"{current}.cif").write_text("".join(buf))

        with gzip.open(CCD_PATH, "rt") as fh:
            for line in fh:
                if line.startswith("data_"):
                    flush()
                    current = line[5:].strip()
                    buf = []
                buf.append(line)
            flush()
    out = {}
    for c in codes:
        path = cache / f"{c}.cif"
        if path.exists():
            out[c] = gemmi.cif.read(str(path)).sole_block()
    return out


def ligand_from_ccd(
    residue: gemmi.Residue, chain: str, block: gemmi.cif.Block
) -> Chem.Mol:
    """RDKit molecule for one ligand residue, bond orders/charges from the CCD."""
    atoms = block.find("_chem_comp_atom.", ["atom_id", "type_symbol", "charge"])
    bonds = block.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"])
    coords = {a.name: a.pos for a in residue}

    rw = Chem.RWMol()
    index: dict[str, int] = {}
    for row in atoms:
        name = gemmi.cif.as_string(row[0])
        elem = gemmi.cif.as_string(row[1]).capitalize()
        if elem in ("H", "D") or name not in coords:
            continue
        atom = Chem.Atom(elem)
        charge = gemmi.cif.as_string(row[2])
        atom.SetFormalCharge(int(charge) if charge not in ("?", ".", "") else 0)
        index[name] = rw.AddAtom(atom)
    unknown = set(coords) - set(index)
    if unknown:
        raise ValueError(f"atoms not in CCD {residue.name}: {sorted(unknown)}")

    order = {
        "SING": Chem.BondType.SINGLE,
        "DOUB": Chem.BondType.DOUBLE,
        "TRIP": Chem.BondType.TRIPLE,
        "AROM": Chem.BondType.AROMATIC,
    }
    if bonds:
        for row in bonds:
            a1, a2 = gemmi.cif.as_string(row[0]), gemmi.cif.as_string(row[1])
            if a1 not in index or a2 not in index:
                continue
            i, j = index[a1], index[a2]
            mi = rw.GetAtomWithIdx(i).GetSymbol().upper() in METALS
            mj = rw.GetAtomWithIdx(j).GetSymbol().upper() in METALS
            if mi or mj:
                # metal-ligand bonds as dative bonds (donor -> metal) so the
                # donor keeps its normal valence and the residue stays one fragment
                donor, metal = (j, i) if mi else (i, j)
                rw.AddBond(donor, metal, Chem.BondType.DATIVE)
                continue
            rw.AddBond(
                i,
                j,
                order.get(gemmi.cif.as_string(row[2]).upper(), Chem.BondType.SINGLE),
            )

    conf = Chem.Conformer(rw.GetNumAtoms())
    for name, idx in index.items():
        p = coords[name]
        conf.SetAtomPosition(idx, Point3D(p.x, p.y, p.z))
    rw.AddConformer(conf, assignId=True)

    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    mol = apply_charge_rules(mol)
    mol = Chem.AddHs(mol, addCoords=True)

    hcount = 0
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            hcount += 1
            name = f"H{hcount}"
        else:
            name = next(n for n, i in index.items() if i == atom.GetIdx())
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f" {name:<3}" if len(name) < 4 else name)
        info.SetResidueName(residue.name)
        info.SetResidueNumber(residue.seqid.num)
        info.SetInsertionCode(residue.seqid.icode or " ")
        info.SetChainId(chain)
        info.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(info)
    return mol


def apply_charge_rules(mol: Chem.Mol) -> Chem.Mol:
    rw = Chem.RWMol(mol)
    changed = False
    for patt, charge in _CHARGE_PATTERNS:
        for match in rw.GetSubstructMatches(patt):
            # the mapped atom is the one tagged :1
            target = next(
                match[k]
                for k, a in enumerate(patt.GetAtoms())
                if a.GetAtomMapNum() == 1
            )
            atom = rw.GetAtomWithIdx(target)
            if atom.GetFormalCharge() != 0:
                continue
            nh = atom.GetTotalNumHs()
            if charge < 0 and nh == 0:
                continue
            atom.SetFormalCharge(charge)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(nh + charge)
            changed = True
    mol = rw.GetMol()
    if changed:
        Chem.SanitizeMol(mol)
    return mol


# --------------------------------------------------------------------------
# receptor
# --------------------------------------------------------------------------


def protonate(entry: Entry, workdir: Path) -> tuple[gemmi.Structure, list[str]]:
    st = load_structure(entry.pdb_id)
    workdir.mkdir(parents=True, exist_ok=True)
    src = workdir / f"{entry.key}_in.cif"
    dst = workdir / f"{entry.key}_h.cif"
    st.make_mmcif_document().write_file(str(src))

    # Asn/Gln/His flips swap heavy-atom coordinates, but every oracle (and
    # zinterface) must see the same heavy atoms, so the final run uses
    # --no-flip. On its own --no-flip disables the His mover and leaves every
    # His doubly protonated (HIP), so pass 1 runs the full optimiser only to
    # learn each His tautomer, and pass 2 (--no-flip) gets those tautomers as
    # explicit --protonation overrides. Metal-coordinating His keep the bound
    # nitrogen unprotonated. (zhyd's --fix loader fails with EndOfStream in
    # 0.4.0, so mover states cannot be forced directly.)
    pass1 = workdir / f"{entry.key}_pass1.cif"
    protfile = workdir / f"{entry.key}_protonation.txt"
    _zhyd(src, pass1)
    protfile.write_text(his_overrides(gemmi.read_structure(str(pass1)), st))
    _zhyd(src, dst, "--no-flip", "--protonation", str(protfile))

    hst = gemmi.read_structure(str(dst))
    hst.setup_entities()
    moved = heavy_atoms_moved(st, hst)
    if moved:
        raise RuntimeError(f"zhyd moved heavy atoms: {' '.join(moved[:5])}")
    fixes = [f"-{x}" for x in drop_overlapping_hydrogens(hst)]
    fixes += [f"+{x}" for x in add_missing_his_he1(hst)]
    return hst, fixes


def _zhyd(src: Path, dst: Path, *extra: str) -> None:
    proc = subprocess.run(
        [str(ZHYD), "run", str(src), "-o", str(dst), *extra],
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0 or not dst.exists():
        raise RuntimeError(f"zhyd failed: {proc.stderr.strip()[-300:]}")


def his_overrides(pass1: gemmi.Structure, ref: gemmi.Structure) -> str:
    """zhyd --protonation lines: one HIE/HID state per His of the common view."""
    metals = [a.pos for ch in ref[0] for r in ch for a in r if a.element.is_metal]
    tautomer = {}
    for ch in pass1[0]:
        for r in ch:
            if r.name == "HIS":
                hid = (
                    r.find_atom("HD1", "*") is not None
                    and r.find_atom("HE2", "*") is None
                )
                tautomer[(ch.name, r.seqid.num, r.seqid.icode)] = (
                    "HID" if hid else "HIE"
                )
    lines = ["# generated by run_prolif.py"]
    for ch in ref[0]:
        for r in ch:
            if r.name != "HIS":
                continue
            state = tautomer.get((ch.name, r.seqid.num, r.seqid.icode), "HIE")

            def bound(name: str, r=r) -> bool:
                a = r.find_atom(name, "*")
                return a is not None and any(a.pos.dist(m) < 2.8 for m in metals)

            if bound("ND1"):
                state = "HIE"
            elif bound("NE2"):
                state = "HID"
            icode = r.seqid.icode.strip()
            sel = f"{ch.name}:{r.seqid.num}" + (f":{icode}" if icode else "")
            lines.append(f"{sel} HIS {state}")
    return "\n".join(lines) + "\n"


def heavy_atoms_moved(
    ref: gemmi.Structure, new: gemmi.Structure, tol: float = 0.01
) -> list[str]:
    pos = {
        (ch.name, r.seqid.num, r.seqid.icode, a.name): a.pos
        for ch in new[0]
        for r in ch
        for a in r
        if not a.is_hydrogen()
    }
    moved = []
    for ch in ref[0]:
        for r in ch:
            for a in r:
                p = pos.get((ch.name, r.seqid.num, r.seqid.icode, a.name))
                if p is not None and p.dist(a.pos) > tol:
                    moved.append(f"{ch.name}/{r.name}{r.seqid.num}/{a.name}")
    return moved


def add_missing_his_he1(st: gemmi.Structure) -> list[str]:
    """Add the CE1 hydrogen to histidines where zhyd omitted it.

    zhyd (0.4.0) drops HE1 on histidines that coordinate a metal through ND1
    (e.g. 1RMD His6/His31, 3KS3 His119); the C-H-less ring cannot be
    kekulized. HE1 is placed 0.93 A from CE1 on the external bisector.
    """
    added = []
    for ch in st[0]:
        for r in ch:
            if r.name != "HIS" or r.find_atom("HE1", "*") is not None:
                continue
            ce1, nd1, ne2 = (r.find_atom(n, "*") for n in ("CE1", "ND1", "NE2"))
            if ce1 is None or nd1 is None or ne2 is None:
                continue
            u1 = ce1.pos - nd1.pos
            u2 = ce1.pos - ne2.pos
            v = u1 / u1.length() + u2 / u2.length()
            h = gemmi.Atom()
            h.name = "HE1"
            h.element = gemmi.Element("H")
            h.pos = ce1.pos + v * (0.93 / v.length())
            h.occ = ce1.occ
            h.b_iso = ce1.b_iso
            r.add_atom(h)
            added.append(f"{ch.name}/HIS{r.seqid.num}/HE1")
    return added


def drop_overlapping_hydrogens(st: gemmi.Structure, min_dist: float = 0.9) -> list[str]:
    """Remove H atoms closer than ``min_dist`` to any heavy atom.

    Works around a zhyd placement bug seen for N-terminal prolines (one NH2+
    hydrogen lands ~0.5 A from CD, e.g. 1HVI Pro1), which would otherwise give
    that carbon five bonds and abort the RDKit conversion.
    """
    ns = gemmi.NeighborSearch(st[0], st.cell, 3).populate()
    removed = []
    for ch in st[0]:
        for r in ch:
            if r.het_flag != "A":
                continue  # only the polymer part of zhyd's output is used
            bad = []
            for i, a in enumerate(r):
                if not a.is_hydrogen():
                    continue
                for m in ns.find_atoms(a.pos, "\0", radius=min_dist):
                    cra = m.to_cra(st[0])
                    if not cra.atom.is_hydrogen():
                        bad.append(i)
                        removed.append(f"{ch.name}/{r.name}{r.seqid.num}/{a.name}")
                        break
            for i in reversed(bad):
                del r[i]
    return removed


def write_receptor_pdb(st: gemmi.Structure, path: Path, keep) -> int:
    """Write the residues for which ``keep(chain, residue)`` holds to PDB."""
    out = gemmi.Structure()
    out.cell = st.cell
    model = gemmi.Model(1)
    n = 0
    for ch in st[0]:
        new = gemmi.Chain(ch.name)
        for r in ch:
            if keep(ch.name, r):
                new.add_residue(r)
                n += len(r)
        if len(new):
            model.add_chain(new)
    out.add_model(model)
    out.setup_entities()
    out.write_pdb(str(path))
    return n


def mol_from_pdb(path: Path):
    import MDAnalysis as mda
    import prolif as plf

    u = mda.Universe(str(path))
    atoms = u.atoms
    assert atoms is not None
    u.add_TopologyAttr("bonds", guess_bonds(atoms.positions, list(atoms.elements)))
    return plf.Molecule.from_mda(atoms)


COVALENT_RADII = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07,
    "SE": 1.20, "F": 0.57, "CL": 1.02, "BR": 1.20, "I": 1.39,
}  # fmt: skip


def guess_bonds(positions, elements) -> list[tuple[int, int]]:
    """Connectivity for a protonated polymer.

    MDAnalysis' default guess (0.55 x vdW sum) both misses disulfides and
    gives some hydrogens two partners, which breaks the RDKit conversion.
    Here every H is bonded only to its nearest heavy atom (<= 1.35 A) and
    heavy atoms are bonded when closer than the sum of covalent radii + 0.4 A.
    """
    from MDAnalysis.lib.distances import self_capped_distance

    elements = [e.upper() for e in elements]
    pairs, dists = self_capped_distance(positions, max_cutoff=2.6)
    bonds = []
    nearest_heavy: dict[int, tuple[float, int]] = {}
    for (i, j), d in zip(pairs, dists, strict=True):
        ei, ej = elements[i], elements[j]
        hi, hj = ei == "H", ej == "H"
        if hi and hj:
            continue
        if hi or hj:
            h, heavy = (i, j) if hi else (j, i)
            if d <= 1.35 and d < nearest_heavy.get(h, (9.9, -1))[0]:
                nearest_heavy[h] = (d, heavy)
            continue
        if ei not in COVALENT_RADII or ej not in COVALENT_RADII:
            continue  # metals etc. are not part of the receptor files
        if d <= COVALENT_RADII[ei] + COVALENT_RADII[ej] + 0.4:
            bonds.append((int(i), int(j)))
    bonds.extend((h, heavy) for h, (_, heavy) in nearest_heavy.items())
    return bonds


# --------------------------------------------------------------------------
# fingerprint -> TSV rows
# --------------------------------------------------------------------------


def atom_label(atom: Chem.Atom) -> tuple[str, str, int, str, str]:
    info = atom.GetPDBResidueInfo()
    return (
        info.GetChainId().strip(),
        info.GetResidueName().strip(),
        info.GetResidueNumber(),
        icode_str(info.GetInsertionCode()),
        info.GetName().strip(),
    )


def fingerprint_rows(entry: Entry, lig, prot) -> list[dict[str, str]]:
    import prolif as plf

    fp = plf.Fingerprint(list(PROLIF_MAP), count=True)
    fp.run_from_iterable([lig], prot, progress=False, n_jobs=1)
    rows = []
    for data in fp.ifp[0].values():
        for name, metas in data.items():
            interaction, detail = PROLIF_MAP[name]
            for md in metas:
                lig_atoms = [
                    lig.GetAtomWithIdx(i) for i in md["parent_indices"]["ligand"]
                ]
                prot_atoms = [
                    prot.GetAtomWithIdx(i) for i in md["parent_indices"]["protein"]
                ]
                lig_heavy = [a for a in lig_atoms if a.GetAtomicNum() > 1] or lig_atoms
                prot_heavy = [
                    a for a in prot_atoms if a.GetAtomicNum() > 1
                ] or prot_atoms
                if interaction == "halogen_bond":
                    # ProLIF reports (C, X) for the donor and (A, R) for the
                    # acceptor; keep only the halogen and the acceptor atom.
                    don, acc = (
                        (lig_heavy, prot_heavy)
                        if detail == "donor1"
                        else (prot_heavy, lig_heavy)
                    )
                    don[:] = [
                        a for a in don if a.GetSymbol() in ("Cl", "Br", "I", "F")
                    ] or don
                    del acc[1:]
                c1, n1, s1, i1, _ = atom_label(lig_heavy[0])
                c2, n2, s2, i2, _ = atom_label(prot_heavy[0])
                if not entry.is_side1(c1, s1, n1):
                    continue
                if entry.is_ppi and c2 == entry.chain:
                    continue
                angles = [v for k, v in md.items() if k.endswith("angle")]
                rows.append(
                    {
                        "interaction": interaction,
                        "detail": detail,
                        "model": "1",
                        "chain1": c1,
                        "resseq1": str(s1),
                        "icode1": i1,
                        "resname1": n1,
                        "atoms1": ",".join(atom_label(a)[4] for a in lig_heavy),
                        "chain2": c2,
                        "resseq2": str(s2),
                        "icode2": i2,
                        "resname2": n2,
                        "atoms2": ",".join(atom_label(a)[4] for a in prot_heavy),
                        "distance_A": fmt_float(md.get("distance")),
                        "angle_deg": fmt_float(angles[0] if angles else None),
                        "angle2_deg": fmt_float(angles[1] if len(angles) > 1 else None),
                        "offset_A": MISSING,
                    }
                )
    return rows


def run_entry(
    entry: Entry, workdir: Path, ccd_cache: Path
) -> tuple[list[dict[str, str]], list[str]]:
    import prolif as plf

    hst, removed_h = protonate(entry, workdir)
    if entry.is_ppi:
        lig_pdb = workdir / f"{entry.key}_side1.pdb"
        rec_pdb = workdir / f"{entry.key}_side2.pdb"
        write_receptor_pdb(
            hst, lig_pdb, lambda c, r: r.het_flag == "A" and c == entry.chain
        )
        write_receptor_pdb(
            hst, rec_pdb, lambda c, r: r.het_flag == "A" and c != entry.chain
        )
        lig = mol_from_pdb(lig_pdb)
    else:
        rec_pdb = workdir / f"{entry.key}_receptor.pdb"
        write_receptor_pdb(hst, rec_pdb, lambda c, r: r.het_flag == "A")
        st = load_structure(entry.pdb_id)
        residue = next(
            r
            for ch in st[0]
            for r in ch
            if entry.is_side1(ch.name, r.seqid.num, r.name)
        )
        block = ccd_blocks({entry.resname}, ccd_cache).get(entry.resname)
        if block is None:
            raise RuntimeError(f"{entry.resname} not found in CCD")
        lig = plf.Molecule.from_rdkit(ligand_from_ccd(residue, entry.chain, block))
        Chem.MolToPDBFile(lig, str(workdir / f"{entry.key}_ligand.pdb"))
    prot = mol_from_pdb(rec_pdb)
    return fingerprint_rows(entry, lig, prot), removed_h


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--benchmark", type=Path, default=BENCHMARK_TSV)
    ap.add_argument("--out", type=Path, default=OUT_DIR / "prolif")
    ap.add_argument("--work", type=Path, default=OUT_DIR / "work" / "prolif")
    ap.add_argument("--ccd-cache", type=Path, default=OUT_DIR / "ccd")
    ap.add_argument("ids", nargs="*", help="subset of PDB ids")
    args = ap.parse_args()

    if not ZHYD.exists():
        print(f"zhyd not found at {ZHYD} (set ZHYD=...)", file=sys.stderr)
        return 2

    entries = load_benchmark(args.benchmark, args.ids or None)
    ccd_blocks({e.resname for e in entries if not e.is_ppi}, args.ccd_cache)

    status = []
    for entry in entries:
        try:
            rows, removed_h = run_entry(entry, args.work, args.ccd_cache)
            write_tsv(rows, args.out / f"{entry.key}.tsv")
            msg = (
                f"zhyd H fixes (-removed, +added): {' '.join(removed_h)}"
                if removed_h
                else MISSING
            )
            status.append((entry.key, "ok" if rows else "warn", len(rows), msg))
            print(
                f"{entry.key}: {len(rows)} rows {'' if msg == MISSING else msg}",
                file=sys.stderr,
            )
        except Exception as exc:  # noqa: BLE001 - record the failure and continue
            status.append((entry.key, "failed", 0, f"{type(exc).__name__}: {exc}"))
            print(f"{entry.key}: FAILED {type(exc).__name__}: {exc}", file=sys.stderr)
    write_status(args.out / "status.tsv", status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
