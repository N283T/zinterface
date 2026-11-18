# zinterface validation harness

External validation of `zinterface` against two established interaction
profilers, [PLIP](https://github.com/pharmai/plip) and
[ProLIF](https://github.com/chemosim-lab/ProLIF). Everything here is
self-contained: a project-local pixi environment, a benchmark list, one runner
per oracle that normalises its output to the zinterface TSV schema, and a
comparison script.

## Setup

```bash
cd validation
pixi install            # conda-forge: plip 3.0, openbabel, prolif 2.2, rdkit, mdanalysis, gemmi, ruff
```

Inputs, all overridable through environment variables:

| What | Default | Variable |
| --- | --- | --- |
| divided mmCIF mirror (read-only) | `~/pdb/data/structures/divided/mmCIF` | `ZINTERFACE_MMCIF_ROOT` |
| wwPDB CCD (`components.cif.gz`) | `~/pdb/data/monomers/components.cif.gz` | `ZINTERFACE_CCD` |
| `zhyd` binary (ProLIF only) | `~/ghq/github.com/N283T/zhyd/zig-out/bin/zhyd` | `ZHYD` |

Entries missing from the mirror are downloaded from files.rcsb.org into
`data/` (gitignored). Build zhyd with `zig build -Doptimize=ReleaseFast` in its
own checkout.

## Running

```bash
pixi run check-benchmark                 # every side-1 selection exists in its structure
pixi run run-plip                        # -> out/plip/<pdb>.tsv + out/plip/status.tsv
pixi run run-prolif                      # -> out/prolif/<pdb>.tsv + out/prolif/status.tsv
pixi run run-zinterface --bin ../zig-out/bin/zinterface   # -> out/zinterface/<pdb>.tsv
pixi run compare out/zinterface out/plip               # zinterface vs PLIP
pixi run compare out/zinterface out/prolif             # zinterface vs ProLIF
pixi run compare out/plip out/prolif --test-label plip --oracle-label prolif   # oracle sanity check
```

All runners accept a subset of PDB ids (`pixi run run-plip 1eve 3ptb`). The
whole PLIP pass takes ~30 s and the ProLIF pass ~40 s on an M-series laptop.
Everything under `out/` is generated and gitignored.

`run_zinterface.py` runs, for every benchmark entry,

```bash
zinterface --select1 <side 1> --select2 polymer out/work/common/<pdb>.cif
```

where side 1 is `resname:E20,chain:A,resseq:2001` for a ligand entry and
`polymer,chain:D` for a protein-protein entry. The input file is the *common
view* described below, so that zinterface and the oracles see identical atoms;
`--raw` feeds the original mirror file instead. Extra zinterface flags go after
`--`: `pixi run run-zinterface --bin ... -- --some-flag`.

### compare.py

```bash
python compare.py TEST_DIR ORACLE_DIR [--details] [--detail] [--per-entry]
                  [--types hbond,ionic] [--exclude-types water_bridge]
                  [--ids 1eve,3ptb] [--tsv table.tsv]
```

Rows are collapsed to residue pairs: the key is interaction type + side-1
residue + partner residue (chain, resseq, icode, resname); atom names are
ignored. `--detail` adds the `detail` column to the key (donor direction,
parallel vs T-shaped, ...). For each type it prints how many keys both sets
share, how many only the oracle / only the test set has, and precision and
recall of the test set against the oracle. `--details` lists every
disagreement with the minimum distance and the atoms involved. A type that
only one side reports anywhere (e.g. water bridges, which ProLIF does not
compute here) is marked with `*` and kept out of `TOTAL`. For protein-protein
entries, intra-chain rows (chain2 == side-1 chain) are ignored.

## Benchmark set

`benchmark_set.tsv` (columns `pdb_id ligand_resname ligand_chain
ligand_resseq note`) has 26 entries chosen to exercise every interaction type:

| Type | Entries |
| --- | --- |
| H-bond networks | 1STP biotin, 1HVI (both protease chains), 1M17/2ITO hinge |
| salt bridges | 3PTB benzamidine–Asp189, 4DFR methotrexate–Arg57, 1XDN ATP, 2W0S |
| π-stacking, parallel | 1EVE Trp84/Trp279, 1H2T m7G sandwich, 2W0S, 1XDN |
| π-stacking, T-shaped | 2W26 rivaroxaban, 1IEP imatinib, 1BRS |
| cation–π | 1EVE, 2REG choline cage, 4QNB/3OG7 (ligand ring + Lys), 1H2T |
| halogen bonds | 2W0S/1P5E (Br), 4AGL (I), 2ITO (Cl) |
| metal coordination | 1RMD Zn Cys3His, 3KS3 Zn His3, 5P21 Mg, 1A6M Fe–His (heme), 2CPP Fe–Cys (heme) |
| hydrophobic | 3ERT tamoxifen, 1IEP, 3OG7, the hemes |
| protein–protein | 1BRS barnase–barstar, 1VFB Fv–lysozyme, 1AO7 TCR/HLA-A2–Tax peptide |

Protein-protein rows use `.` for `ligand_resname` and `ligand_resseq`; side 1 is
the ATOM-record residues of `ligand_chain` and side 2 every other polymer chain.

## Common view and schema

Every tool sees the same atoms: model 1, the first alternate location of each
atom, hydrogens removed (gemmi). Residue numbering is author numbering
(`auth_asym_id`, `auth_seq_id`, insertion code). Side 2 is restricted to
ATOM-record residues, matching zinterface's `polymer` selection (so HETATM
residues such as MSE are not partners).

Output schema (tab-separated, header, `.` for missing values):

```
interaction detail model chain1 resseq1 icode1 resname1 atoms1 chain2 resseq2 icode2 resname2 atoms2 distance_A angle_deg angle2_deg offset_A
```

Side 1 is the ligand (or side-1 chain), side 2 the partner.

| PLIP | ProLIF | schema `interaction` / `detail` |
| --- | --- | --- |
| hydrophobic_interaction | Hydrophobic | `hydrophobic` / `.` |
| hydrogen_bond (protisdon=False / True) | HBDonor / HBAcceptor | `hbond` / `donor1` / `donor2` |
| salt_bridge (protispos=False / True) | Cationic / Anionic | `ionic` / `cation1` / `cation2` |
| pi_stack type P / T | FaceToFace / EdgeToFace | `pi_stacking` / `parallel` / `tshaped` |
| pi_cation (protcharged=False / True) | CationPi / PiCation | `cation_pi` / `cation1` / `cation2` |
| halogen_bond | XBDonor (XBAcceptor) | `halogen_bond` / `donor1` (`donor2`) |
| metal_complex (metal in side 1) | MetalDonor (MetalAcceptor) | `metal` / `metal1` (`metal2`) |
| water_bridge | (not run) | `water_bridge` / `.` |
| — | VdWContact | skipped |

Distances: PLIP H-bonds use donor–acceptor (heavy atom) distance, angle = PLIP
donor angle; π-stacking uses centroid distance, plane angle and PLIP offset;
halogen bonds report the C–X···A and X···A–R angles; water bridges report the
side-1 atom to water oxygen distance. ProLIF rows carry ProLIF's own distance
and angles; `offset_A` is `.`.

## How each oracle is run

**PLIP** (`run_plip.py`): the common view is written as PDB with gemmi and
analysed with the `plip` CLI (`-x --nofixfile`; protein-protein entries with
`--chains "[[<other chains>], [<side-1 chain>]]"`). PLIP adds its own polar
hydrogens with OpenBabel. The XML report is parsed and each record is mapped
back to residues and atom names through the atom serial numbers of the PDB we
wrote; records whose serials disagree with PLIP's `resnr`/`reschain` are counted
in `status.tsv` (none on the current set).

**ProLIF** (`run_prolif.py`):

- Receptor: hydrogens from zhyd, polymer (ATOM) residues only, converted with
  MDAnalysis → RDKit. Bonds are assigned explicitly (each H to its nearest heavy
  atom, heavy atoms by covalent radii + 0.4 Å) because MDAnalysis' default guess
  misses disulfides (bogus thiolates) and gives some hydrogens two partners.
- zhyd runs twice: a normal run only to learn each His tautomer, then the real
  run with `--no-flip` plus those tautomers as `--protonation` overrides. This
  keeps heavy atoms identical to the common view (checked; the run fails
  otherwise). Metal-coordinating His get the bound nitrogen unprotonated
  (ND1 bound → HIE, NE2 bound → HID).
- Ligand: heavy atoms from the structure, bond orders and charges from the CCD
  entry (atom names match, so no SMILES template matching is needed), metal
  bonds as RDKit dative bonds, a few SMARTS rules for the pH ~7 charge state
  (carboxylate, phosphate, sulfonate, aliphatic amine, amidine/guanidine), then
  `Chem.AddHs(addCoords=True)`.
- Fingerprint: the interactions in the mapping table with ProLIF defaults and
  `count=True`.

All 26 entries currently run through both oracles.

### zhyd issues worked around (zhyd 0.4.0)

`out/prolif/status.tsv` records every fix-up per entry.

- `--no-flip` alone makes every His doubly protonated (HIP), which would give
  ProLIF spurious cationic His; hence the two-pass scheme above.
- `--fix` cannot be used: its loader fails with `EndOfStream` under Zig 0.16
  (`src/optimize/fix.zig` still uses `readAlloc` on a streaming reader;
  `src/place/protonation.zig` already has the fix).
- His coordinating a metal through ND1 is written without HE1 (1RMD His6/31/43,
  3KS3 His119, 4AGL His179); the harness adds HE1 on the CE1 bisector.
- An N-terminal Pro NH2+ hydrogen is placed 0.5 Å from CD (1HVI Pro1, both
  chains); the harness drops hydrogens closer than 0.9 Å to a heavy atom.
- With flips enabled zhyd flipped the Zn-ligand His43 of 1RMD away from the
  zinc (metal coordination is not considered when scoring flips).

## PLIP vs ProLIF (sanity check of compare.py)

`python compare.py out/plip out/prolif --test-label plip --oracle-label prolif`,
26 entries, residue-pair keys without detail:

| interaction | both | only ProLIF | only PLIP | precision | recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| hbond | 60 | 27 | 38 | 0.612 | 0.690 | 0.649 |
| halogen_bond | 5 | 1 | 0 | 1.000 | 0.833 | 0.909 |
| ionic | 18 | 10 | 9 | 0.667 | 0.643 | 0.655 |
| pi_stacking | 8 | 3 | 3 | 0.727 | 0.727 | 0.727 |
| cation_pi | 9 | 1 | 0 | 1.000 | 0.900 | 0.947 |
| hydrophobic | 58 | 39 | 46 | 0.558 | 0.598 | 0.577 |
| metal | 11 | 0 | 0 | 1.000 | 1.000 | 1.000 |
| water_bridge* | 0 | 0 | 51 | . | . | . |
| **TOTAL** | 169 | 81 | 96 | 0.638 | 0.676 | 0.656 |

The two oracles disagree by definition in several places, so neither is ground
truth; treat agreement with *both* as the strongest signal:

- Hydrophobic: PLIP uses 4.0 Å between carbons bound only to C/H and keeps one
  contact per residue pair after clustering; ProLIF uses 4.5 Å but its SMARTS
  excludes terminal methyl and ring CH2 carbons (all heme methyl contacts are
  PLIP-only).
- Ionic: PLIP does not treat benzamidine (3PTB) as a cation, so the textbook
  Asp189 salt bridge is ProLIF-only; ProLIF counts any charged pair within
  4.5 Å, PLIP uses charge-group centres within 5.5 Å.
- H-bonds: PLIP places its own hydrogens with OpenBabel and uses D···A ≤ 4.1 Å
  with a donor angle ≥ 100°; ProLIF uses zhyd/RDKit hydrogens with
  D···A ≤ 3.5 Å and DHA 130–180°. Charge-assisted Arg/Lys–carboxylate H-bonds are
  often ProLIF-only.
- ProLIF halogen bonds include X···π contacts (1P5E Br13···Phe80).
- Water bridges are PLIP-only (ProLIF would need explicit water molecules).
