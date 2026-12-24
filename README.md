# zinterface

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25596749.svg)](https://doi.org/10.5281/zenodo.25596749)

`zinterface` is a standalone Zig CLI that detects non-covalent interactions in
biomolecular structures. It covers protein–ligand, protein–protein and
protein–nucleic acid structures, in the spirit of PLIP, ProLIF, Arpeggio and
BINANA. It reads PDB, mmCIF and BinaryCIF (optionally gzipped), types atoms from the
wwPDB Chemical Component Dictionary, and writes deterministic TSV. It has no
runtime dependencies.

Reported interactions:

- hydrogen bonds
- halogen bonds
- ionic (salt bridges)
- π-stacking (parallel / T-shaped)
- cation–π
- hydrophobic contacts
- metal coordination
- water bridges
- optionally, weak CH…O hydrogen bonds and steric clashes

The exact definitions are in [docs/INTERACTIONS.md](docs/INTERACTIONS.md).

> Status: early development. The interface and defaults may still change.

## Build

The tested toolchain is Zig 0.17.1.

```sh
zig build -Doptimize=ReleaseFast
zig build test --summary all
./zig-out/bin/zinterface --help
```

The first build fetches one build-time dependency, [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons)
(`traj` module for XTC/DCD readers and `bcif` module for BinaryCIF). The binary itself
has no runtime dependencies.

## Ligand chemistry needs the CCD

Standard amino acids, nucleotides and water are embedded in the binary. For
ligands and modified residues, point `zinterface` at the CCD:

```sh
curl -O https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz
export ZINTERFACE_CCD=$PWD/components.cif.gz   # or pass --ccd PATH
```

Only the components present in the input structure are parsed. Decompressing
the CCD once (`gunzip -k components.cif.gz`) avoids roughly 1 s of
decompression per run, which matters when processing many structures. A
single-component CIF (for example a custom ligand definition) also works as
`--ccd`. Without a template, a ligand's bonds and chemistry are perceived from
geometry, and a warning is printed.

## Quick start

```sh
# Ligand(s) vs polymer — the default selections
zinterface complex.cif.gz > interactions.tsv

# One ligand vs the protein
zinterface --select1 resname:ATP --select2 protein complex.cif

# Protein–protein interface as a residue-level fingerprint
zinterface --select1 chain:A --select2 chain:B --residue complex.cif

# All interaction types, a looser H-bond cutoff
zinterface --types all --set hbond_max_da=3.8 complex.cif

# Binding-pocket residues within 5.0 Å of the ligand (with interaction tags)
zinterface --pocket --pocket-radius 5.0 complex.cif

# Inspect how every atom was typed
zinterface --features complex.cif
```

Selections are comma-separated conjunctions, and a leading `!` negates a
clause. Clauses:

- `all`, `polymer`, `protein`, `hetero`, `ligand`, `water`
- `ion`: free monoatomic ions
- `artifact`: common crystallization additives such as GOL, EDO, SO4 and PEG
- `heavy`, `backbone`, `sidechain`, `ca`
- `chain:ID`, `name:ATOM`, `element:EL`, `resname:RES`, `resseq:N`,
  `icode:CODE`

For example, `--select1 ligand,!artifact,!ion` keeps only "real" ligands.

## Batch processing

```sh
zinterface batch --threads 8 --ccd components.cif structures/ -o results/
```

`batch` writes one `<file>.interactions.tsv` per structure (or `.residue.tsv`
/ `.pocket.tsv` / `.features.tsv` with `--residue` / `--pocket` / `--features`)
and a deterministic `manifest.tsv` that records each file's status. Structures
are processed across worker threads (`-t`/`--threads N`, default `0` = auto
CPU count), while the CCD is read and indexed once and shared read-only across
workers. A failing structure is recorded in the manifest and makes the exit
status 1, but does not stop the batch. All single-structure options apply,
including `--ligand` to screen one pose file against many receptors.

## Docking poses (SDF)

```sh
zinterface --ligand poses.sdf receptor.pdb > poses.tsv
```

`--ligand` reads SDF or MOL files (V2000 or V3000, optionally gzipped). Each
record is placed into the receptor in turn as residue `UNL`, chain `L`, and
analysed against `--select2` (default `polymer`). The `model` column then
holds the 1-based pose number. Ligand chemistry comes from the file's bond
orders and charges, so no CCD is needed:

- `M  CHG` and atom-block charges are honoured.
- Aromaticity is read from aromatic bonds, or perceived from a Kekulé
  structure.
- When the record has no hydrogens, implicit hydrogens are derived from
  valence.

## Output

```text
interaction  detail  model  chain1  resseq1  icode1  resname1  atoms1  chain2  resseq2  icode2  resname2  atoms2   distance_A  angle_deg  angle2_deg  offset_A
hbond        donor2  1      A       300      .       BTN       O3      A       43       .       TYR       OH       2.58        .          .           .
ionic        cation1 1      B       902      .       MK1       N3      B       25       .       ASP       OD1,OD2  4.50        .          .           .
```

Side 1 is always `--select1`. `detail` records directionality: which side
donates or carries the cation, the stacking geometry, or the bridging water.

Other tables:

- `--residue`: a residue-pair fingerprint
- `--occupancy`: residue-pair frequencies across models or poses
- `--pocket`: binding-pocket residues of `--select2` within `--pocket-radius` Å
  (default `5.0`) of `--select1`, with contact counts, minimum distance,
  nearest atom pair, and interaction type tags
- `--features`: per-atom typing

`--json` writes any table as one JSON document, with typed numbers, `null`
for missing values and arrays of atom names.

## Ensembles and poses

```sh
# NMR ensemble: how often does each residue pair interact?
zinterface --model all --occupancy --select1 chain:A --select2 chain:B ensemble.cif

# Docking poses: interaction frequencies over all poses
zinterface --ligand poses.sdf --occupancy receptor.pdb
```

`--model all` parses the file once and analyses each model separately. In
the default atom-level table, the `model` column tells the models apart.

## MD trajectories

```sh
zinterface --traj md.xtc --select1 resname:LIG --select2 protein --occupancy topology.pdb
zinterface --traj md.dcd --stride 10 --first 100 --last 5000 --select1 chain:A --select2 chain:B top.pdb
```

`--traj` reads XTC (GROMACS) or DCD (NAMD/CHARMM). The structure argument is
the topology, and it must list the same atoms in the same order as the
trajectory. Every selected frame is analysed, and the `model` column holds
its 1-based frame number. `--no-hydrogens` is applied per frame, after the
coordinates are assigned.

MD naming is understood:

- Protonation and disulfide variants map to standard templates: HID, HIE,
  HIP, HSD, HSE, HSP, CYX, ASH, GLH, LYN.
- Water models are recognised as water: SOL, WAT, TIP3, …
- Record types are normalized by connectivity, so ligands, waters and ions
  written as `ATOM` still match `ligand`, `water` and `ion`.

Periodic images are not unwrapped, so make molecules whole first, for
example with `gmx trjconv -pbc mol`.

## Hydrogens

H-bond angles are checked only when the input has explicit hydrogens. For
heavy-atom-only structures, a distance criterion plus an antecedent-angle
criterion is used instead. To add hydrogens first, use
[`zhyd`](https://github.com/N283T/zhyd). Explicit hydrogens are trusted as
given: if their placement is doubtful, `--no-hydrogens` discards them and the
heavy-atom criteria apply.

## Validation

`validation/` contains a pixi environment and scripts that run PLIP and
ProLIF on a 26-entry benchmark set and compare them with `zinterface` at the
residue-pair level.

On that set, zinterface agrees with PLIP at F1 0.78 and with ProLIF at
F1 0.74. The two oracles agree with each other at F1 0.66. Per-type numbers
and an explanation of each disagreement are in
[docs/VALIDATION.md](docs/VALIDATION.md).

## License

MIT. `model.zig`, `parser.zig`, `gzip.zig` and `selection.zig` are adapted
from [`zcontact`](https://github.com/N283T/zcontact), and the XTC/DCD
readers and BinaryCIF decoder come from [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons),
fetched by `zig build`. Its XTC decoder is BSD 2-Clause (xdrfile/mdtraj); see
`THIRD_PARTY_NOTICES.md`. The embedded
standard-residue subset is from the wwPDB CCD (CC0).
