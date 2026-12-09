# Reactions

A `Reaction` can be parsed from mapped reaction SMILES (`Reaction.from_reaction_smiles`)
or from umol reaction notation (`Reaction.parse`). Pass `resolve=False` to
`from_reaction_smiles` to keep both sides unresolved.

## Applying reactions

This Paal–Knorr cyclization converts hexane-2,5-dione into a substituted furan
and water:

```python
from umol import Molecule, Reaction

rule = Reaction.from_reaction_smiles(
    "[CH3:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[CH3:8]"
    ">>[CH3:1][c:2]1[cH:4][cH:5][c:6]([CH3:8])[o:3]1.[OH2:7]"
)
diketone = Molecule.from_smiles("CC(=O)CCC(=O)C")

products = list(rule.apply(diketone))  # two applications (one per symmetric match)
assert len(products) == 2

# Also obtain the host-to-product correspondence
product, correspondence = next(rule.tracked_apply(diketone))

# Split each product graph into separate component molecules
product_sets = list(diketone.react(rule))
assert len(product_sets[0]) == 2  # furan and water
```

For multi-reactant rules, `Molecule.react_all(reactants, rule)` combines the
reactants before applying the rule and splitting the products.

## Prepared reactions and symmetry reduction

For repeated application across a rule library or molecule corpus, prepare the
reaction and/or host once and enable symmetry reduction to deduplicate
symmetry-equivalent products:

```python
from umol import (
    Molecule,
    PreparedReaction,
    PreparedSubstructureHost,
    Reaction,
    ReactionApplicationConfig,
)

rule = Reaction.from_reaction_smiles(
    "[CH3:1][C:2](=[O:3])[CH2:4][CH2:5][C:6](=[O:7])[CH3:8]"
    ">>[CH3:1][c:2]1[cH:4][cH:5][c:6]([CH3:8])[o:3]1.[OH2:7]"
)
diketone = Molecule.from_smiles("CC(=O)CCC(=O)C")

cfg = ReactionApplicationConfig(
    reduce_pattern_symmetry=True,
    reduce_host_symmetry=True,
)
prepared_rule = PreparedReaction(rule, config=cfg)
prepared_host = PreparedSubstructureHost(diketone)
unique_products = list(prepared_rule.apply(prepared_host))
assert len(unique_products) == 1
```

## Composing reactions

`first.compose(second)` constructs a composite `Reaction` for each admissible
overlap between `first`'s product side and `second`'s reactant side:

```python
from umol import Molecule, Reaction

first = Reaction.from_reaction_smiles("[CH3:1][OH:2]>>[CH3:1][Cl:2]")
second = Reaction.from_reaction_smiles("[CH3:1][Cl:2]>>[CH3:1][F:2]")
host = Molecule.from_smiles("CO")

composites = first.compose(second)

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
assert sequential == composed
```
