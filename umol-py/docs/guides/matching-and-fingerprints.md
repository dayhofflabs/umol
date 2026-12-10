# Matching, Symmetry & Fingerprints

## Substructure search

Because attributes form a lattice, a substructure query is an ordinary
`Molecule` with open attributes. These patterns distinguish histidine's
nitrogens by aromatic contribution:

```python
from umol import Molecule

histidine = Molecule.from_smiles("O=C([C@H](Cc1c[nH]cn1)[NH3+])[O-]")

pyrrole_n = Molecule.parse('{:atoms ["N#a2"]}')  # contributes two pi electrons
pyridine_n = Molecule.parse('{:atoms ["N#a"]}')  # contributes one
aromatic_n = Molecule.parse('{:atoms ["N#a+"]}') # any aromatic contribution
any_n = Molecule.parse('{:atoms ["N"]}')

assert len(pyrrole_n.substructure_matches(histidine)) == 1
assert len(pyridine_n.substructure_matches(histidine)) == 1
assert len(aromatic_n.substructure_matches(histidine)) == 2
assert len(any_n.substructure_matches(histidine)) == 3
assert aromatic_n.has_substructure_match(histidine)
assert aromatic_n.count_substructure_matches(histidine) == 2
```

Each match is a `MoleculeCorrespondence` mapping pattern entities to host
entities (`match.atoms.matched_pairs`, `match.bonds`, `match.aromatic_systems`,
and the remaining overlay families).

## Prepared queries and symmetry reduction

For repeated queries or deduplication of symmetric embeddings, configure
`SubstructureSearchConfig` and prepare the reused pattern and/or host once:

```python
from umol import (
    Molecule,
    PreparedSubstructureHost,
    PreparedSubstructurePattern,
    SubgraphIsomorphismAlgorithm,
    SubstructureMatchAlgorithm,
    SubstructureSearchConfig,
)

histidine = Molecule.from_smiles("O=C([C@H](Cc1c[nH]cn1)[NH3+])[O-]")
aromatic_n = Molecule.parse('{:atoms ["N#a+"]}')

search = SubstructureSearchConfig(
    match_algorithm=SubstructureMatchAlgorithm.GraphAndOverlays(),
    subgraph_isomorphism_algorithm=SubgraphIsomorphismAlgorithm.BitsetRi(),
    reduce_pattern_symmetry=True,
)
prepared_pattern = PreparedSubstructurePattern(aromatic_n, config=search)
prepared_host = PreparedSubstructureHost(histidine)
assert prepared_pattern.count_matches(prepared_host) == 2
```

## Path constraints

Patterns can carry molecule-scope `:path` constraints (and `:intramolecular`
sugar) combined with `:and`, `:or`, and `:not`, which substructure matching
evaluates over simple paths of localized bonds under three-valued logic.

## Graph symmetry and stereo readings

`mol.graph_symmetry(GraphSymmetryConfig())` computes automorphism orbits and
reusable `GraphSymmetry` auxiliary data for stereogenicity, chirality, and
topicity queries without copying the molecule:

```python
from umol import GraphSymmetryConfig, Molecule, MoleculeDefaults, StereoModel, Stereogenicity

source = Molecule.parse(
    '{:atoms ["C" "F" "Cl" "Br" "I"] '
    ':bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]}',
    defaults=MoleculeDefaults.concrete(),
)
stereo = source.add_stereo(StereoModel.default())
symmetry = stereo.graph_symmetry(GraphSymmetryConfig()).into_graph_symmetry()
assert stereo.stereo_atoms[0].with_symmetry(symmetry).stereogenicity() == Stereogenicity.Stereogenic
```

## Fingerprints and canonicalization

Feature generation and bit-vector folding are separate operations:

```python
from umol import HashedFingerprintConfig, Molecule

ecfp = HashedFingerprintConfig.Ecfp(radius=2)
a = Molecule.from_smiles("CCO").hashed_fingerprint(config=ecfp).fold(2048)
b = Molecule.from_smiles("COC").hashed_fingerprint(config=ecfp).fold(2048)
similarity = a.tanimoto(b)
```

Canonical equality and canonicalization compare structures up to relabeling:

```python
from umol import Molecule

mol = Molecule.from_smiles("CCO")
assert mol.canonical_eq(Molecule.from_smiles("OCC"))
canonical = mol.canonicalize()
```

!!! note
    Canonical representatives may change between `0.x` releases and are not
    persistent identifiers.
