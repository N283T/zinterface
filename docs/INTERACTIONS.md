# Interaction definitions

This document is the reference for what `zinterface` reports. All distances
are in Å and all angles in degrees. Every comparison is inclusive. Each
threshold can be overridden with `--set NAME=VALUE`; `--list-params` prints
the current defaults.

## Pipeline

1. **Parse** one model of a PDB or mmCIF file (`--model N`), or every model
   (`--model all`), each analysed separately. Alternate locations are
   collapsed per residue (one coherent conformer chosen by summed occupancy),
   following `zcontact`.
2. **Templates.** Each residue is matched by name against the wwPDB Chemical
   Component Dictionary (CCD). Standard amino acids, nucleotides and water
   are embedded in the binary. Other components (ligands, modified residues)
   are loaded from `--ccd` / `$ZINTERFACE_CCD`. The full `components.cif.gz`
   works, and so does a single-component CIF.
   MD force-field residue names are mapped to their standard component
   first: HID, HIE, HIP, HSD, HSE and HSP become HIS; CYX and CYM become CYS;
   ASH becomes ASP; GLH becomes GLU; LYN becomes LYS; and water models (SOL,
   WAT, TIP3, …) become HOH.
3. **Topology.**
   - Intra-residue bonds and bond orders come from the template, with atoms
     matched by name.
   - Atoms the template does not name, and residues without a template, get
     bonds from covalent radii: `d <= r1 + r2 + 0.45`, with `d >= 0.4`.
   - Hydrogens the template does not name are attached to their nearest
     heavy atom within 1.35 Å.
   - Inter-residue bonds are always perceived from distance. This covers
     peptide, phosphodiester, disulfide, glycosidic and covalent-ligand
     bonds.
   - Metals and waters never get perceived bonds, and neither do `--ligand`
     poses: a pose is non-covalent by construction, so a short contact to it
     is reported as a clash.
   - Record types are normalized by connectivity. Peptide or nucleotide
     residues covalently linked into a chain are polymer (`ATOM`), for example
     MSE in mmCIF. Unlinked residues whose component is neither an amino acid
     nor a nucleotide are hetero (`HETATM`), so ligands, waters and ions in
     MD topologies written entirely as `ATOM` still match `ligand`, `water`
     and `ion`.
4. **Hydrogen counts.**
   - If a residue contains any hydrogen, the explicit hydrogens are used.
   - Otherwise the template-implied count is used.
   - A template that has no hydrogens at all (e.g. an SDF pose drawn without
     H) gets implicit hydrogens from valence: C 4, N 3 + q, O/S 2 + q, minus
     the sum of bond orders. Only bonds given as "aromatic" without a Kekulé
     order (SDF bond type 4) count 1.5.
   - Residues without a template fall back to `valence − Σ bond orders`.
   - Each inter-residue bond removes one template hydrogen from its atom,
     unless it replaces a template leaving atom that is absent from the
     structure. For example, the peptide C loses OXT, a peptide N loses one
     H, and a glycosidic C1 loses O1 while keeping H1.
   - Histidine's CCD formal charge (ND1 +1) is ignored. Its charge state
     comes from explicit hydrogens (see below).
5. **Typing** at pH 7. See below.
6. **Detection** between `--select1` (side 1) and `--select2` (side 2):
   - A pair is reported when one partner is entirely in side 1 and the other
     entirely in side 2.
   - Pairs within one residue are never reported.
   - Atom pairs separated by `min_bond_separation` (3) or fewer bonds are
     never reported.

## Atom typing

| Feature | Definition |
| --- | --- |
| H-bond donor | N, O or S carrying ≥ 1 hydrogen (explicit or implied) |
| H-bond acceptor | O, unless it carries a positive formal charge. N with no hydrogen, ≤ 2 heavy neighbours, not cationic. Histidine ND1/NE2 are both donor and acceptor when the residue has no hydrogens. |
| Hydrophobic | C bonded only to C/S/Cl/Br/I (and H). S bonded only to C with no H (thioether). Cl, Br or I bonded to carbon; free halide ions are not hydrophobic. |
| Halogen-bond donor | Cl, Br or I bonded to exactly one heavy atom, which is a carbon |
| Metal | Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn, Cd, Hg and other metallic elements |
| Weak donor | C carrying ≥ 1 hydrogen |

### Charged groups (pH 7)

These rules apply in this order. The same rules type polymer residues and
ligands.

| Group | Rule | Sign |
| --- | --- | --- |
| Carboxylate | C with exactly two terminal O and one other heavy neighbour, which is C. Both O are deprotonated. Covers ASP, GLU, C-terminal OXT and ligand acids. | − |
| Amidine / guanidine | Non-aromatic C with ≥ 2 non-aromatic N, a C=N double bond, no O/S neighbour, and three heavy neighbours. Every N's other heavy neighbours must be non-acyl, non-aromatic carbons, which excludes acylguanidines and guanine. Covers ARG and ligand amidines. | + |
| Phosphate / phosphonate | P with ≥ 2 terminal O. The terminal O are deprotonated. | − |
| Sulfate / sulfonate | S with ≥ 3 terminal O | − |
| Basic amine | Non-aromatic N with only single bonds, whose heavy neighbours are all carbons that are neither acyl-like nor aromatic. Covers LYS NZ and aliphatic amines. Quaternary N always qualifies. Peptide backbone N is excluded, so chain breaks do not create artificial N-termini. | + |
| Histidine | Cationic only when both ND1 and NE2 carry explicit hydrogens. The CCD's ND1 +1 charge is ignored. | + |
| Formal charge | Any remaining atom with a nonzero CCD formal charge. Metals and zwitterionic pairs (e.g. nitro) are excluded. | ± |

"Terminal O" means an oxygen whose only heavy neighbour is the central atom.
"Acyl-like" means the carbon carries a terminal O or any double or aromatic
bond, which excludes amides, anilines, amidines and similar.

### Aromatic rings

- Templated residues: 5- and 6-membered cycles whose atoms are aromatic.
  The CCD flags are OR-ed with Kekulé-based perception (the same rules as
  for SDF poses, below), because the CCD flags can miss rings such as
  guanine's pyrimidinone or half of the porphyrin pyrroles.
- Residues without a template: 5- and 6-membered cycles of C/N/O/S with
  ≤ 3 heavy neighbours, accepted when every atom lies within 0.15 Å of the
  mean plane.
- The ring centroid is the mean of the ring atoms. The normal is computed by
  Newell's method.

## Interactions

| Type | `detail` | Criteria (defaults) |
| --- | --- | --- |
| `hbond` | `donor1`/`donor2`/`either` | D…A ≤ 3.5 (`hbond_max_da`). If the donor has explicit H: some H with H…A ≤ 2.5 and D–H…A ≥ 120, and the best angle is reported. Otherwise: every heavy neighbour X of D has X–D…A ≥ 90 (`hbond_min_xda`). `either` means both atoms could donate and no hydrogens resolve which one does. |
| `weak_hbond` (opt-in) | `donor1`/`donor2` | C–H…A with explicit H only: C…A ≤ 3.6, H…A ≤ 2.7, C–H…A ≥ 130 |
| `halogen_bond` | `donor1`/`donor2` | X…A ≤ 4.0, C–X…A ≥ 135. If A has heavy neighbours, some Y has X…A–Y in [90, 150]. Reported angles: C–X…A, then the X…A–Y closest to 120. |
| `ionic` | `cation1`/`cation2` | Opposite-sign charged groups with centroid distance ≤ 5.5 |
| `pi_stacking` | `parallel`/`tshaped` | Ring centroid distance ≤ 5.5. The angle between ring normals is folded into [0, 90]. The offset is the smaller of the two lateral offsets (centroid of one ring projected onto the other ring's plane), and must be ≤ 2.0. `parallel` if angle ≤ 30, `tshaped` if angle ≥ 60. |
| `cation_pi` | `cation1`/`cation2` | Cationic group centroid to ring centroid ≤ 6.0, with lateral offset over the ring ≤ 2.0 |
| `hydrophobic` | `.` | Hydrophobic atom pair ≤ 4.0. Every atom pair is reported, with no clustering. |
| `metal` | `metal1`/`metal2` | Metal to N/O/S ≤ 3.0 |
| `water_bridge` | `water=CHAIN:RESSEQ` | A polar N/O atom on each side and a water O in neither selection. Each leg (polar atom ↔ water O) is 2.5–3.5 Å and must pass the `hbond` test in at least one direction (donor/acceptor roles, plus the D–H…A angle when hydrogens are explicit). The angle at the water must be in [70, 140]. By default any two valid legs count, including two acceptors, since water can donate to both. `water_bridge_relay_only=1` requires a donor on one side and an acceptor on the other. |
| `clash` (opt-in) | `.` | Non-metal heavy pair with d < r_vdW1 + r_vdW2 − 0.5. Donor–acceptor pairs at ≥ 2.5 are excluded. |

Default types are all of the above except `weak_hbond` and `clash`. Enable
those with `--add-types weak_hbond,clash`, or use `--types all`.

## Ligand poses (`--ligand`)

- Each SDF/MOL record becomes a component named `UNL`. Atoms are named by
  element and running index (`C1`, `C2`, `N1`, …).
- Bonds and orders come from the file. Formal charges come from `M  CHG`,
  which overrides the atom-block charge field.
- Aromaticity uses the file's aromatic bonds (type 4) when present, plus a
  Hückel test on every 5- or 6-membered ring of the Kekulé structure:
  - every ring atom must be sp2-like;
  - the ring's π electrons must total 6. An atom with an in-ring double (or
    aromatic) bond gives 1; a ring carbon with an exocyclic double bond, as in
    uracil or pyridone C=O, gives 0; a saturated N, O or S gives its lone pair
    (2).

  This makes benzene, pyrrole, uracil, guanine and pyridone aromatic, and
  leaves quinones and cyclohexadienes non-aromatic.
  Fused rings are re-examined until nothing changes.

## Output

- **Atom-level TSV** (default). Columns: `interaction detail model chain1
  resseq1 icode1 resname1 atoms1 chain2 resseq2 icode2 resname2 atoms2
  distance_A angle_deg angle2_deg offset_A`. `atoms*` lists group or ring
  atoms comma-joined, and missing values are `.`. Rows are sorted by
  interaction type, then by side-1 atom, then by side-2 atom.
- **`--residue`**: one row per (interaction, residue 1, residue 2), with a
  count and the minimum distance (an interaction fingerprint).
- **`--occupancy`**: one row per (interaction, residue 1, residue 2) across all
  frames, meaning all models with `--model all`, or all poses with
  `--ligand`.
  - Residues are identified by chain, number, insertion code and name, so the
    same residue matches across frames.
  - Columns: `frames` (frames in which the pair has at least one such
    interaction), `total_frames`, `fraction` and `min_distance_A` over all
    frames.
  - Rows are sorted by type, then residue 1, then residue 2.
- **`--features`**: per-atom typing, for inspection.
- **`--json`**: any of the tables above as one JSON document, shaped
  `{"tool", "version", "input", "table", "columns", "rows": [{...}]}`.
  - Each row object uses the TSV column names.
  - Numbers are numbers, and atom lists are arrays.
  - Missing values are `null`, and an empty insertion code is `""`.
  - Typing flags are booleans.

## Known limitations

- Protonation is rule-based at pH 7. There is no pKa prediction.
- Tautomers and histidine states are unknown without explicit hydrogens. Use
  [`zhyd`](https://github.com/N283T/zhyd) to add hydrogens for angle-checked
  H-bonds.
- Ligands without a CCD template get single bonds only. Groups that need bond
  orders (amidines) or aromaticity are then detected only through geometry
  (ring planarity) or terminal-O patterns.
- Symmetry mates and biological assemblies are not generated. Only the
  coordinates in the file are used.
