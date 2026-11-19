# Validation against PLIP and ProLIF

`validation/` runs [PLIP](https://github.com/pharmai/plip) 3.0.1 and
[ProLIF](https://github.com/chemosim-lab/ProLIF) 2.2.3 on the 26-entry
benchmark in `validation/benchmark_set.tsv`, and compares their output with
`zinterface` at the **residue-pair level**. The comparison key is the
interaction type, the side-1 residue and the side-2 residue; atoms and
`detail` are ignored. See `validation/README.md` for how to reproduce this.

The benchmark covers:

- hydrogen bonds, salt bridges, π-stacking and cation–π
- halogen bonds (Cl, Br, I)
- metal sites (Zn, Mg, heme Fe)
- hydrophobic pockets
- three protein–protein interfaces (barnase–barstar 1BRS, antibody–lysozyme
  1VFB, TCR–peptide–MHC 1AO7)

All tools see the same input structure: model 1, the first altloc, no
hydrogens. PLIP adds its own hydrogens. ProLIF gets hydrogens from `zhyd` and
ligand bond orders from the CCD. `zinterface` runs with default settings and
the CCD.

## Results (2026-11-19, zinterface `main`)

Numbers are precision, recall and F1 of zinterface, treating the oracle as
reference.

| Type | vs PLIP (P / R / F1) | vs ProLIF (P / R / F1) |
| --- | --- | --- |
| hbond | 0.71 / 0.84 / 0.77 | 0.73 / 0.97 / 0.83 |
| halogen_bond | 1.00 / 1.00 / 1.00 | 1.00 / 0.83 / 0.91 |
| ionic | 0.91 / 0.74 / 0.82 | 0.91 / 0.71 / 0.80 |
| pi_stacking | 1.00 / 0.82 / 0.90 | 0.89 / 0.73 / 0.80 |
| cation_pi | 0.90 / 1.00 / 0.95 | 0.90 / 0.90 / 0.90 |
| hydrophobic | 0.79 / 1.00 / 0.88 | 0.52 / 0.71 / 0.60 |
| metal | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 |
| water_bridge | 0.42 / 0.55 / 0.48 | — (ProLIF not run with waters) |
| **total** (excluding water bridges vs ProLIF) | 0.72 / 0.85 / 0.78 | 0.68 / 0.82 / 0.74 |

For reference, PLIP and ProLIF agree with each other at **F1 0.66** on the
same set. zinterface agrees with each oracle more closely than the two
oracles agree with each other.

## Where the tools disagree, and why

The disagreements were inspected one by one. Most come from differences in
definition, not detection errors.

- **Charge-assisted H-bonds.** zinterface reports ~30 more H-bonds than
  either oracle, almost all at 2.5–3.0 Å. Examples: Asp–Arg, heme
  propionate–Arg, phosphate–Lys/Arg, benzamidine–Gly219 O / Ser190 OG,
  methotrexate–Ile94 O. PLIP deletes H-bonds that overlap a salt bridge.
  zinterface reports both interactions.
- **Long H-bonds.** PLIP accepts D…A up to 4.1 Å, while zinterface stops at
  3.5 Å (`hbond_max_da`). Nearly all PLIP-only H-bonds lie between 3.5 and
  4.1 Å.
- **Bent backbone H-bonds.** Example: 3OG7 ligand O29 to Asp594 N at
  3.02 Å, with CA–N…O 85° and an ideal N–H…O of 118°. zinterface rejects it
  because the antecedent angle is below 90°.
- **Histidine.** PLIP treats every His as cationic. zinterface does so only
  when both ring N carry explicit hydrogens, so PLIP-only salt bridges
  involving His (1BRS Asp39–His102) are expected.
- **Termini.** zinterface types C-terminal carboxylates (OXT) as anions,
  so peptide C-termini salt bridges in 1AO7 and 1VFB appear only in
  zinterface.
- **Benzamidine (3PTB).** zinterface and ProLIF find the benzamidine–Asp189
  salt bridge. PLIP does not charge the amidine.
- **Heme.** PLIP perceives the porphyrin macrocycle, including Fe, as a
  ring that stacks on the proximal His. zinterface stacks only 5- and
  6-membered rings.
- **Metals.** ProLIF also reports metal–ligand pairs as ionic; zinterface
  reports them only as `metal`.
- **Hydrophobic.** ProLIF's SMARTS leave out terminal methyls and ring CH2.
  zinterface follows PLIP's carbon-bonded-only-to-C/H definition and matches
  PLIP fully on recall.
- **Water bridges.**
  - PLIP requires donor–hydrogen angles and allows water–polar distances up
    to 4.1 Å.
  - zinterface uses heavy atoms only (2.5–3.5 Å, angle at the water
    70–140°), and lets one water bridge two acceptors, since water can
    donate to both.
  - PLIP also prunes bridges heavily: a donor that already forms a direct
    H-bond is dropped, and each water keeps only the two bridges whose angle
    is closest to 110°.
  - Agreement here is therefore low, and this type should be read with its
    definition in mind.
  - Requiring each leg to pass the `hbond` test, PLIP's relay-only
    convention (`water_bridge_relay_only=1`), or PLIP's 4.1 Å distance each
    changed F1 by at most ±0.07. The default keeps the principled definition.

## Bugs found through this validation (fixed)

- HIS ND1 carries a +1 formal charge in the CCD, which made His cationic
  through the generic formal-charge rule.
- The CCD's aromatic flags miss uracil's ring, guanine's pyrimidinone and
  two porphyrin pyrroles. Aromaticity is now also perceived from the Kekulé
  structure with a Hückel π-electron count.
- Guanine was typed as a guanidinium cation. Amidine N substituents must now
  be unconjugated.
