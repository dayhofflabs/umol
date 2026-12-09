# Chemistry Models & Resolution

umol separates structural representation from chemical validity. A
`ChemistryModel` combines four sub-models:

- `ConnectivityModel` — structural connectivity rules.
- `ValenceModel` — admissible valence states (via `AtomTypeRegistry` atom typing
  or counts-based saturation targets) and tie-breaking policy.
- `AromaticityModel` — aromaticity perception rule, scope, and tie-breaking.
- `StereoModel` — supported stereochemical kinds and perception rules.

## Custom atom-typing registry

An `AtomTypeRegistry` enumerates admissible atom states grouped by element and
localized valence in TOML. This registry accepts trivalent phosphorus (`PF3`) and
rejects pentavalent phosphorus (`PF5`):

```python
from umol import (
    AtomTypeRegistry,
    ChemistryModel,
    ContradictionError,
    Molecule,
    ValenceCandidateSource,
    ValenceModel,
    ValenceTieBreak,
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
```

Passing `"FP(F)(F)(F)F"` under `strict` raises `ContradictionError`.

## Controlling resolution and wildcards

`ResolveConfig` configures isotope, aromaticity, stereo, and wildcard handling
during ingestion (`Molecule.from_smiles(..., resolve_config=...)`) or explicit
`mol.resolve(...)`:

```python
from umol import Molecule, ResolveConfig, WildcardPolicy

# Admit wildcard atoms during partial resolution
default_resolve = ResolveConfig.default()
cfg = ResolveConfig(
    aromaticity=default_resolve.aromaticity,
    stereo=default_resolve.stereo,
    wildcards=WildcardPolicy.Admit,
)
fragment = Molecule.from_smiles("*CCO", resolve_config=cfg)
assert fragment.has_wildcards()
```

With the default `WildcardPolicy.Strict`, resolving a molecule that contains an
undetermined element raises an error; `WildcardPolicy.Admit` resolves the
concrete atoms while leaving wildcard atoms undetermined.
