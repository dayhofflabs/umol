# Model & Editing

## Views, owned values, and lifecycle

`Molecule` owns its molecular graph and overlays. Indexing into `mol.atoms`,
`mol.bonds`, `mol.aromatic_systems`, `mol.dative_bonds`, `mol.multicenter_bonds`,
`mol.noncovalent_bonds`, `mol.stereo_atoms`, or `mol.stereo_bonds` returns a
**live view** backed by the owning `Molecule`:

- Assigning an attribute on a view mutates the owning `Molecule` immediately.
- Calling `.form()` on a view produces a detached, owned `*Form` value.
- Structural changes on the owning molecule (such as in-place transforms or
  committed transactions) invalidate outstanding views and iterators, which then
  raise `InvalidatedViewError`.

```python
from umol import Molecule

mol = Molecule.from_smiles("CCO")
labelled = mol.copy()
labelled.atoms[0].isotope_mass = 13
assert mol.atoms[0].isotope_mass != labelled.atoms[0].isotope_mass
```

## Combining and splitting

`combine` forms the disjoint union of two molecules while preserving existing
entity IDs in the left operand; `split` separates a molecule into its connected
components:

```python
from umol import Molecule

ammonia = Molecule.from_smiles("N")
hydrogen_chloride = Molecule.from_smiles("Cl")

combined = ammonia.combine(hydrogen_chloride)
components = combined.split()
assert len(components) == 2
```

## Structural edits

Collect structural changes into an `Edits` batch and apply it to a molecule:

```python
from umol import AtomForm, BondForm, Edits, Molecule

source = Molecule.parse('{:atoms ["C#h3"]}')
edits = Edits()
chlorine = edits.add_atom(AtomForm.parse("Cl"))
edits.add_bond(0, chlorine, BondForm.parse("1"))
product = source.apply(edits)
```

- On success, `apply` returns the modified molecule and preserves `source`.
- On failure, `apply` raises an exception and still preserves `source`.
- `edits` is consumed either way (reusing a consumed batch raises `ConsumedError`).

For multi-step interactive mutations with explicit commit or rollback, open a
`MoleculeEditor` transaction via `mol.edit()`.

## Transforming molecules

Every molecular transform comes in two forms: a non-mutating method returning a
new `Molecule`, and an in-place `*_into` counterpart.

### Folding and unfolding hydrogens

```python
from umol import FoldHydrogensSelection, Molecule, UnfoldHydrogensSelection

mol = Molecule.from_smiles("CCO")
explicit = mol.unfold_hydrogens()
folded = explicit.fold_hydrogens()

# Restrict unfolding to a single partner atom (atom 2, the oxygen)
oh_explicit = mol.unfold_hydrogens(selection=UnfoldHydrogensSelection(partners=[2]))
# Fold only selected explicit hydrogen atom IDs
re_folded = oh_explicit.fold_hydrogens(selection=FoldHydrogensSelection(hydrogens=[3]))
```

### Aromaticity, kekulization, charge delocalization, and stereo

Molecules also provide:

- `aromatize` / `aromatize_into`
- `kekulize` / `kekulize_into`
- `delocalize_charge` / `delocalize_charge_into`
- `add_stereo` / `add_stereo_into`, `remove_stereo` / `remove_stereo_into`, and
  `enumerate_stereo`
