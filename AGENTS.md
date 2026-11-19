# Project Instructions

## Project scope

- This repository is an independent member of the ZBioKit family.
- Its scope is **non-covalent interaction detection in biomolecular structures**:
  protein–ligand first, protein–protein and protein–nucleic acid through the
  same engine (in the spirit of PLIP, ProLIF, Arpeggio and BINANA).
- Keep the command-line tool useful on its own. The unified ZBioKit distribution is out of scope.

## Data and validation

- Local structural-biology data lives under `$HOME/pdb` (divided mmCIF mirror in
  `$HOME/pdb/data/structures/divided/mmCIF`, CCD in `$HOME/pdb/data/monomers/components.cif.gz`).
- Do not modify source datasets under `$HOME/pdb`. Keep small redistributable fixtures in `tests/`.
- PLIP and ProLIF are the comparison oracles. Use project-local environments
  (`validation/` with pixi); never install packages globally.

## Relationship to sibling projects

- Sibling repositories live under `$HOME/ghq/github.com/N283T` (`zsasa`, `zcontact`, `zhyd`, ...).
- `model.zig`, `parser.zig`, `gzip.zig` and `selection.zig` were copied from `zcontact` (MIT, same author).
- `src/traj/` (XTC/DCD readers) was copied from `ztraj` rather than depending on it. The XDR/XTC
  decoder is BSD-2 (xdrfile/mdtraj); see `THIRD_PARTY_NOTICES.md`.
- Keep this repository self-contained: do not import sibling projects as libraries.
- Hydrogen placement is out of scope; recommend `zhyd` (reduce port) for adding hydrogens.

## Engineering priorities

- Correctness and clearly documented scientific definitions come before speed.
- Every interaction type has its geometric criteria and defaults written in `docs/INTERACTIONS.md`.
- Deterministic, script-friendly TSV output and stable exit codes.
- Zig 0.16.0. The CI workflow is disabled on GitHub for now (re-enable with
  `gh workflow enable CI`); before every commit run the local check
  `zig fmt --check build.zig build.zig.zon src/*.zig src/traj/*.zig tests/*.zig && zig build test --summary all`.
- The GitHub repository is private for now.
