# zinterface — non-covalent interaction detection in biomolecular structures (in the spirit of PLIP, ProLIF, Arpeggio and BINANA)

Protein–ligand first; protein–protein and protein–nucleic acid through the same engine.
An independent member of the ZBioKit family: keep the command-line tool useful on its own.

## Checks

- Before every commit:
  `zig fmt --check build.zig build.zig.zon src/*.zig tests/*.zig && zig build test --summary all`.
- The GitHub CI workflow is disabled (re-enable with `gh workflow enable CI`), so run the checks locally.

## Reference & data

- PLIP and ProLIF are the comparison oracles, in the project-local pixi environment under `validation/`.
- Local data: divided mmCIF mirror in `$HOME/pdb/data/structures/divided/mmCIF`, CCD in
  `$HOME/pdb/data/monomers/components.cif.gz`. `$HOME/pdb` is read-only; keep small
  redistributable fixtures in `tests/`.

## Invariants

- Every interaction type has its geometric criteria and defaults written in `docs/INTERACTIONS.md`;
  keep code and that document in step.

## Gotchas

- `model.zig`, `parser.zig`, `gzip.zig` and `selection.zig` were copied from `zcontact` (MIT, same author).
- XTC/DCD readers (`traj` module) and BinaryCIF decoding (`bcif` module) come from `zbiokit-commons`
  as a package dependency. `src/traj.zig` wraps `traj`; `src/parser.zig` wraps `bcif`.
  The XDR/XTC decoder is BSD-2 (xdrfile/mdtraj); see `THIRD_PARTY_NOTICES.md`.

## Do not

- Do not depend on a sibling repository (`$HOME/ghq/github.com/N283T/...`) except through a narrow
  module that pulls in nothing beyond what zinterface uses (as with `zbiokit-commons`); copy small pieces instead.
- Do not add hydrogen placement; recommend `zhyd` (reduce port) for adding hydrogens.
- Do not install packages globally; the unified ZBioKit distribution is out of scope here.
