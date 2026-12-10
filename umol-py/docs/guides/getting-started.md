# Getting Started

## Reading and writing SMILES

`Molecule.from_smiles` parses SMILES and resolves implicit hydrogens, charge,
aromaticity, and stereochemistry under a default chemistry model:

```python
from umol import Molecule

mol = Molecule.from_smiles("CCO")  # ethanol: 3 atoms, 2 bonds
text = mol.render()                # umol notation; str(mol) is equivalent
smiles = mol.to_smiles()
unresolved = Molecule.from_smiles("CCO", resolve=False)
```

With `resolve=False`, ingestion performs format conversion and format-owned
defaults while leaving unspecified attributes open without resolution.

Wildcard atoms (`*` and `[*]`) are accepted directly in SMILES with omitted
fields left undetermined; see
[Chemistry Models & Resolution](chemistry-models.md) for configuring
`WildcardPolicy`.

## MOL and SDF files

`Molecule.from_mol` and `Molecule.from_sdf` ingest CTfile structures with the
same `resolve`, `chemistry_model`, and `resolve_config` options as SMILES.

## umol notation

Structures whose bonding goes beyond localized two-center bonds can be written
directly in umol's EDN notation. Diborane has four terminal B–H bonds and two
three-center, two-electron bonds:

```python
from umol import Molecule

diborane = Molecule.parse("""
  {:atoms ["B" "H" "B" "H" "H" "H" "H" "H"]
   :bonds [[0 4 "1"] [0 5 "1"] [2 6 "1"] [2 7 "1"]]
   :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,1,0]"}
                       {:atoms [0 3 2] :attrs "[0,1,1]"}]}
""")
```

Parsing umol notation preserves the attributes as written and does not
implicitly run chemistry-model resolution. To construct concrete molecules
(filling omitted atom/bond fields with zeroed defaults), pass
`defaults=MoleculeDefaults.concrete()`.

### Preserving notation metadata

Atom aliases and other notation metadata can be preserved explicitly across a
round trip:

```python
from umol import Molecule

named, metadata = Molecule.parse_with_metadata('{:atoms [[:oxygen "O#h2"]]}')
text = named.render_with_metadata(metadata)
```

## Element shortcuts

The `E` namespace provides terse access to `Element` values:

```python
from umol import E, Element

assert E.C == Element("C")
assert E.Cl == Element("Cl")
```
