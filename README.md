# umol

umol (pronunciation: micromole) is an experimental molecular representation and
manipulation library in Rust with Python bindings. Two extensions to the conventional
molecular graph model are introduced. The molecular graph itself consists only of
atoms and localized bonds, while aromatic systems, stereochemistry, coordination and
multicenter bonds, and noncovalent interactions are represented by typed relations
overlays. The atom, bond, and overlay attributes form a lattice, which allows to
represent concrete molecules and patterns by the same type `Molecule`. Similarly,
`Reaction` represents both specific reactions and transformation rules. Strict
definitions of the molecular graph and overlays admit algebraic laws that are checked
by property testing.

umol does not enforce a fixed definition of a valid molecule. Instead, chemistry models
define admissible valence states, aromaticity, and stereochemistry. The umol library
provides format ingestion, substructure matching, fingerprints, canonicalization,
structural editing and transactions, reaction application and composition, and SVG
depiction. This guide introduces the Python interface, followed by a Rust example.

## Getting started

Install the distribution `umol-py`, which provides the import package `umol`:

```console
pip install umol-py
```

Version 0.12.0 is an alpha release; interfaces may still change. See the
[release notes](https://github.com/dayhofflabs/umol/blob/main/RELEASE_NOTES.md)
for changes since 0.11.0, including API migration guidance. The
[whitepaper](https://github.com/dayhofflabs/umol/blob/main/docs/umol-whitepaper.pdf)
develops the molecular model and its algebra.

## Reading and writing molecules

SMILES ingestion parses the input and resolves implicit details under a default
chemistry model, including hydrogens, charge, and unpaired electrons:

```python
from umol import Molecule

mol = Molecule.from_smiles("CCO")  # ethanol: 3 atoms, 2 bonds
text = mol.render()                # umol notation; str(mol) is equivalent
smiles = mol.to_smiles()
unresolved = Molecule.from_smiles("CCO", resolve=False)
```

With `resolve=False`, ingestion applies format conversion and format-owned
defaults, preserving unspecified attributes without resolution.

MOL and SDF ingestion is also available. Structures with more general bonding
can be written directly in umol's notation. Diborane has four terminal B–H
bonds and two three-center, two-electron bonds:

```python
diborane = Molecule.parse("""
  {:atoms ["B" "H" "B" "H" "H" "H" "H" "H"]
   :bonds [[0 4 "1"] [0 5 "1"] [2 6 "1"] [2 7 "1"]]
   :multicenter-bonds [{:atoms [0 1 2] :attrs "[1,1,0]"}
                       {:atoms [0 3 2] :attrs "[0,1,1]"}]}
""")
```

The multicenter overlays record the participating atoms and their individual
electron contributions. Parsing umol notation preserves the specified
attributes; it does not implicitly resolve them under a chemistry model.

Aliases and other notation metadata can be retained explicitly across a round trip:

```python
named, metadata = Molecule.parse_with_metadata('{:atoms [[:oxygen "O#h2"]]}')
text = named.render_with_metadata(metadata)
```



## Drawing molecules and reactions

`depict()` generates a two-dimensional layout using the
[CoordGen](https://github.com/schrodinger/coordgenlibs) library. The resulting
`Depiction` renders as SVG text and displays directly in Jupyter:

```python
from pathlib import Path

adenine = Molecule.from_smiles("NC1=NC=NC2=C1N=CN2")  # 9H-adenine, Kekulé form
drawing = adenine.depict()
Path("adenine.svg").write_text(drawing.render_svg(), encoding="utf-8")
```

<img src="docs/images/adenine.svg" alt="9H-adenine in Kekulé form" width="240">

The black-and-white renderer includes atom annotations, tetrahedral wedges and
hashes, cis/trans geometry, and aromatic-system contours. Reactions provide the
same depiction methods.

## Choosing a chemistry model

A chemistry model determines the range of valid molecules. For example, this
atom-typing registry accepts trivalent phosphorus and rejects pentavalent
phosphorus:

```python
from umol import (
    AtomTypeRegistry, ChemistryModel, ValenceCandidateSource,
    ValenceModel, ValenceTieBreak,
)

registry = AtomTypeRegistry.from_toml("""
[P]
3 = ["P #n #v3"]
[F]
1 = ["F #n3 #v"]
""")

default = ChemistryModel.default()
strict = ChemistryModel(
    connectivity=default.connectivity,
    valence=ValenceModel(
        candidates=ValenceCandidateSource.AtomTyping(registry=registry),
        tie_break=ValenceTieBreak.Strict,
    ),
    aromaticity=default.aromaticity,
    stereo=default.stereo,
)

accepted = Molecule.from_smiles("FP(F)F", chemistry_model=strict)
# Molecule.from_smiles("FP(F)(F)(F)F", chemistry_model=strict)
# raises ContradictionError:
# no atom-typing match for AtomId(1) (element P, charge Some(0))
```

Atom typing enumerates admissible valence states. The alternative counts-based
candidate source uses saturation targets for implicit hydrogen filling; those
targets are not an exhaustive list of admissible atom types.

## Substructure search

A pattern is a molecule with open attribute definitions. These patterns
distinguish the nitrogen atoms in histidine by their aromatic contribution:

```python
histidine = Molecule.from_smiles("O=C([C@H](Cc1c[nH]cn1)[NH3+])[O-]")

pyrrole_n = Molecule.parse('{:atoms ["N#a2"]}')  # contributes two pi electrons
pyridine_n = Molecule.parse('{:atoms ["N#a"]}')  # contributes one
aromatic_n = Molecule.parse('{:atoms ["N#a+"]}') # any aromatic contribution
any_n = Molecule.parse('{:atoms ["N"]}')

len(pyrrole_n.substructure_matches(histidine))   # 1
len(pyridine_n.substructure_matches(histidine))  # 1
len(aromatic_n.substructure_matches(histidine))  # 2
len(any_n.substructure_matches(histidine))       # 3, including ammonium
aromatic_n.has_substructure_match(histidine)     # True
aromatic_n.count_substructure_matches(histidine) # 2
```

Each match is a correspondence from pattern entities to host entities.
`match.atoms.matched_pairs` contains atom pairs; `match.bonds`,
`match.aromatic_systems`, and the other components cover the remaining families.

Algorithm choice and symmetry reduction can be configured explicitly, and reused
patterns or hosts can be prepared once for repeated queries:

```python
from umol import (
    PreparedSubstructureHost, PreparedSubstructurePattern,
    SubstructureSearchConfig, SubstructureMatchAlgorithm,
    SubgraphIsomorphismAlgorithm,
)

search = SubstructureSearchConfig(
    match_algorithm=SubstructureMatchAlgorithm.GraphAndOverlays(),
    subgraph_isomorphism_algorithm=SubgraphIsomorphismAlgorithm.BitsetRi(),
    reduce_pattern_symmetry=True,
)
prepared_pattern = PreparedSubstructurePattern(aromatic_n, config=search)
prepared_host = PreparedSubstructureHost(histidine)
count = prepared_pattern.count_matches(prepared_host)
```



## Fingerprints and canonicalization

Compute ECFP4 fingerprints and compare their folded bit vectors:

```python
from umol import HashedFingerprintConfig

ecfp = HashedFingerprintConfig.Ecfp(radius=2)
a = Molecule.from_smiles("CCO").hashed_fingerprint(config=ecfp).fold(2048)
b = Molecule.from_smiles("COC").hashed_fingerprint(config=ecfp).fold(2048)
similarity = a.tanimoto(b)  # approximately 0.1111
```

Feature generation and folding are separate operations. ECFP feature identifiers
use a fixed, versioned 64-bit hashing scheme.

Canonicalization provides a common representation for equivalent structures:

```python
same = mol.canonical_eq(Molecule.from_smiles("OCC"))  # True
canonical = mol.canonicalize()
```

Canonical representatives may change between 0.x releases. They are not
persistent identifiers.

## Combining and splitting

Combination forms a disjoint union; splitting recovers its connected components:

```python
ammonia = Molecule.from_smiles("N")
hydrogen_chloride = Molecule.from_smiles("Cl")

combined = ammonia.combine(hydrogen_chloride)
components = combined.split()  # two Molecule values
```

Existing entity ids are preserved by combination, and each appended entity family
follows the corresponding family of the left operand.

## Editing molecules

Entity views allow direct assignment to atom, bond, and overlay attributes. For
example, label the first carbon of a copy of ethanol with carbon-13:

```python
labelled = mol.copy()
labelled.atoms[0].isotope_mass = 13
```

Structural changes can be collected in an edit batch:

```python
from umol import AtomForm, BondForm, Edits

source = Molecule.parse('{:atoms ["C#h3"]}')
edits = Edits()
chlorine = edits.add_atom(AtomForm.parse("Cl"))
edits.add_bond(0, chlorine, BondForm.parse("1"))
product = source.apply(edits)
```

On success, `apply` returns the modified molecule and preserves `source`. On
failure, it raises an exception and also preserves `source`. The edit batch is
consumed in either case. Applying a batch does not require a transaction.

## Transforming molecules

Hydrogens can be converted between explicit atoms and implicit counts:

```python
explicit = mol.unfold_hydrogens()
folded = explicit.fold_hydrogens()
```

These methods return independent molecules and preserve their receivers. Their
`_into` counterparts modify the receiver in place. Molecules also provide
`aromatize`, `kekulize`, and `delocalize_charge`, with corresponding `_into` methods.

## Applying reactions

A reaction can be read from mapped reaction SMILES or from umol notation.
`Reaction.from_reaction_smiles` also accepts `resolve=False` to convert both sides
without resolution.
This Paal–Knorr cyclization converts hexane-2,5-dione into a substituted furan
and water:

```python
from umol import Reaction

rule = Reaction.from_reaction_smiles(
    "[CH3:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[CH3:8]"
    ">>[CH3:1][c:2]1[cH:4][cH:5][c:6]([CH3:8])[o:3]1.[OH2:7]"
)
diketone = Molecule.from_smiles("CC(=O)CCC(=O)C")

products = list(rule.apply(diketone))  # two applications, one for each symmetric match
```

Application preserves the host molecule and yields a product molecule for each
applicable match.

To also obtain the correspondence from the host to a product, use `tracked_apply`:

```python
product, correspondence = next(rule.tracked_apply(diketone))
```

Each product is one graph containing both the furan and water. To obtain separate
product components per match, use `react`:

```python
product_sets = list(diketone.react(rule))
len(product_sets[0])  # 2: furan and water
```

`Molecule.react_all(reactants, rule)` combines several reactants before applying
the rule and splitting its products. For repeated application across a rule
library or molecule corpus, prepare the reused reactions and/or hosts and enable
symmetry reduction to avoid duplicate products:

```python
from umol import (
    PreparedReaction, PreparedSubstructureHost, ReactionApplicationConfig,
)

cfg = ReactionApplicationConfig(
    reduce_pattern_symmetry=True,
    reduce_host_symmetry=True,
)
prepared_rule = PreparedReaction(rule, config=cfg)
prepared_host = PreparedSubstructureHost(diketone)
unique_products = list(prepared_rule.apply(prepared_host))  # 1 deduplicated product
```

## Composing reactions

Composition constructs a reaction for each admissible overlap between the first
reaction's product side and the second reaction's reactant side. Given reactions
`first` and `second` and a host molecule `host`:

```python
composites = first.compose(second)
```

Applying the composite reactions gives the same set of products as applying the
two reactions in sequence:

```python
sequential = {
    str(product.canonicalize())
    for intermediate in first.apply(host)
    for product in second.apply(intermediate)
}
composed = {
    str(product.canonicalize())
    for composite in composites
    for product in composite.apply(host)
}
sequential == composed  # True
```

The comparison uses sets of canonical products. The two routes can produce
different multiplicities through symmetry or repeated overlaps.

## Using umol in Rust

The crates separate representation, chemistry operations, graph algorithms,
and external formats. A small application that reads and depicts a molecule
needs:

```toml
[dependencies]
umol-graph = "0.12.0"
umol-graph-ir = "0.12.0"
umol-io = { version = "0.12.0", features = ["depiction"] }
```

```rust
use std::error::Error;
use std::fs;
use umol_graph::ingest;
use umol_graph_ir::ir::Molecule;
use umol_io::depict::Depict;

fn main() -> Result<(), Box<dyn Error>> {
    let molecule = ingest::ingest_smiles("CCO")?;
    let pattern: Molecule = r#"{:atoms ["O"]}"#.parse()?;
    println!("{molecule}");
    println!("{pattern}");
    fs::write("ethanol.svg", molecule.depict()?.render_svg())?;
    Ok(())
}
```

Depiction enables the vendored CoordGen build and requires a C++11 compiler.
Prebuilt Python wheels include the native implementation.

The Rust API references are organized by crate:
[graph IR](https://docs.rs/umol-graph-ir),
[chemistry operations](https://docs.rs/umol-graph),
[graph algorithms](https://docs.rs/umol-graph-core), and
[format IO and depiction](https://docs.rs/umol-io).

### Building from source

With default features, the four libraries below build for WebAssembly without
a target C or C++ compiler. Select them explicitly because a workspace build
also includes native libraries and the Python bindings.

```sh
rustup target add wasm32-unknown-unknown
cargo build --locked --target wasm32-unknown-unknown --lib \
    -p umol-graph-core -p umol-graph-ir -p umol-io -p umol-graph
```

The pure Rust `TrailIr` algorithm is always available for graph automorphisms
and canonical labeling. For native builds, add `features = ["nauty"]` to a
path dependency on `umol-graph`, `umol-graph-ir` or `umol-graph-core` to compile
the vendored C backend. To build `umol-graph` with both algorithms, run

```sh
cargo build --locked -p umol-graph --lib --features nauty
```

Graph-core callers select an algorithm explicitly. Import `AutomorphismAlgorithm`
from `umol_graph_core` and pass `AutomorphismAlgorithm::Nauty` to use the C
backend. Higher-level configs still default to `TrailIr`. The Python bindings
include both algorithms.

## External libraries

The optional [nauty](https://pallini.di.uniroma1.it/) backend (Apache 2.0)
comes from Brendan McKay and Adolfo Piperno's nauty and Traces project.
Two-dimensional molecular layouts use
[CoordGen](https://github.com/schrodinger/coordgenlibs) (licensed under BSD 3 Clause
license), developed by Schrödinger. Versions, source provenance, and license locations are
recorded in the [third-party code inventory](docs/third-party-code.md).

## License

Except where a crate states otherwise, umol is available under either the
[Apache License 2.0](https://github.com/dayhofflabs/umol/blob/main/LICENSE-APACHE)
or the [MIT license](https://github.com/dayhofflabs/umol/blob/main/LICENSE-MIT),
at your option. Vendored sources and licenses are recorded in the
[third-party provenance document](https://github.com/dayhofflabs/umol/blob/main/docs/third-party-code.md).
