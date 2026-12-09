# umol

**umol** (pronunciation: *micromole*) is an experimental molecular representation
and manipulation library in Rust with Python bindings.

Two extensions to the conventional molecular graph underlie the library:

- **Graph + typed overlays:** the molecular graph contains only atoms and localized
  bonds, while aromatic systems, stereochemistry, coordination and multicenter
  bonds, and noncovalent interactions live in typed relational overlays.
- **Attribute lattice:** atom, bond, and overlay attributes form a lattice, so
  concrete molecules and substructure patterns share the single type `Molecule`.
  Similarly, `Reaction` represents both specific reactions and transformation rules.

umol does not hard-code a single definition of chemical validity; instead,
explicit **chemistry models** specify admissible valence states, aromaticity, and
stereochemistry.

## Installation

Install the distribution `umol-py`, which provides the import package `umol`:

```bash
pip install umol-py
```

Prebuilt wheels include the native Rust library and the vendored CoordGen 2D
layout engine.

!!! note "Alpha release"
    umol is in `0.x` alpha testing; interfaces may still change between minor
    releases. See the
    [release notes](https://github.com/dayhofflabs/umol/blob/main/RELEASE_NOTES.md)
    for recent changes and migration guidance.

## Quick example

```python
from umol import Molecule, Reaction

ethanol = Molecule.from_smiles("CCO")
print(ethanol.render())
print(ethanol.to_smiles())

# Patterns and molecules share the same type
hydroxyl = Molecule.parse('{:atoms ["O#h"]}')
assert hydroxyl.has_substructure_match(ethanol)

# Apply a reaction rule
rule = Reaction.from_reaction_smiles(
    "[CH3:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[CH3:8]"
    ">>[CH3:1][c:2]1[cH:4][cH:5][c:6]([CH3:8])[o:3]1.[OH2:7]"
)
diketone = Molecule.from_smiles("CC(=O)CCC(=O)C")
product_sets = list(diketone.react(rule))
assert len(product_sets[0]) == 2  # substituted furan and water
```

## Where to go next

- **[Getting Started](guides/getting-started.md)** — reading and writing SMILES,
  MOL/SDF, and umol notation.
- **[Model & Editing](guides/model-and-editing.md)** — views vs. owned values,
  `Edits`, transactions, and molecular transforms.
- **[Chemistry Models & Resolution](guides/chemistry-models.md)** — custom
  `AtomTypeRegistry`, `ChemistryModel`, and `ResolveConfig`.
- **[Matching, Symmetry & Fingerprints](guides/matching-and-fingerprints.md)** —
  substructure search, prepared queries, symmetry reduction, and ECFP fingerprints.
- **[Reactions](guides/reactions.md)** — applying, tracking, and composing rules.
- **[Depiction](guides/depiction.md)** — 2D layout and SVG output.
- **[API Reference](api/index.md)** — complete reference for every public class in
  `umol`.

For the mathematical model and its algebra, see the
[whitepaper](https://github.com/dayhofflabs/umol/blob/main/docs/umol-whitepaper.pdf).
Rust API references live on [docs.rs](https://docs.rs/umol-graph).
