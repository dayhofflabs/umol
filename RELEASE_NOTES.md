# umol 0.12.0

Changes since 0.11.0. This release updates the default subgraph-isomorphism and
automorphism solvers, adds prepared matching and reaction workflows with
optional symmetry reduction, evaluates molecule-scope path constraints, adds
wildcard SMILES and resolution support, adds selective hydrogen transforms,
updates atomic weights to IUPAC 2023, and improves 2D SVG depiction. It
includes breaking Rust, Python, and DSL changes.

## Matching, symmetry, and prepared workflows

- Add BitsetRi (new default) and Glasgow subgraph-isomorphism algorithms, and
  remove Vf2, Ullmann, Ri, and ArcMatch.
- Add TrailIr as the default automorphism algorithm alongside edge-colored
  Nauty.
- Add optional reduce_pattern_symmetry and reduce_host_symmetry settings on
  SubstructureMatchConfig, SubstructureSearchConfig, and
  ReactionApplicationConfig.
- Add reusable PreparedSubstructurePattern, PreparedSubstructureHost, and
  PreparedReaction for repeated matching and reaction application, along with
  has_substructure_match and count_substructure_matches.
- Enforce simple graphs in umol-graph-core Graph (removing SubdividedGraph and
  NonSimpleGraphError).

## Path constraints and DPO checks

- Add molecule-scope :path constraints (PathExpr) and :intramolecular DSL
  sugar, evaluated during substructure matching under three-valued logic
  (:and, :or, :not).
- Narrow :connected to a whole-molecule keyword (:connected instead of
  {:connected {...}}).
- Extend reaction DPO dependency checks to bond deletions, dependent overlays,
  and stereo virtual-ligand compatibility on #h/#n edits. Simplify
  DpoContradiction to Dangling and VirtualLigand.

## Wildcards, transforms, data, and depiction

- Accept SMILES wildcard atoms (* and [*]) directly in the OpenSMILES parser
  with omitted fields left undetermined, and add WildcardPolicy (Strict and
  Admit) on ResolveConfig for partial resolution with wildcards.
- Add FoldHydrogensSelection and UnfoldHydrogensSelection to fold explicit
  hydrogens or unfold implicit hydrogens on selected atoms.
- Update standard atomic weights to the IUPAC 2023 table.
- Improve 2D SVG depiction following IUPAC/ACS conventions, including wedge
  joins, atom label alignment and masking, bridged rings, cumulene carbons,
  and prostereogenic stereo rendering.

## Migration from 0.11.0

- Replace removed SubgraphIsomorphismAlgorithm variants (Vf2, Ullmann, Ri,
  ArcMatch) with BitsetRi, Glasgow, Vf2Rdkit, or RayKirsch.
- Update Rust SubstructureMatchConfig struct literals for the new
  automorphism_algorithm, reduce_pattern_symmetry, and reduce_host_symmetry
  fields. Remove Result unwrapping on Molecule::substructure_matches and
  sibling match methods (SubstructureMatchError is removed).
- Pass FoldHydrogensSelection or UnfoldHydrogensSelection (`.default()` for
  all atoms) to Rust fold_hydrogens, unfold_hydrogens, and their _into
  methods. Python methods default selection=None.
- Replace DSL {:connected {}} with :connected, and use {:intramolecular [a b]}
  or {:path ...} for pair connectivity.
- Update Rust ResolveConfig struct literals for wildcards: WildcardPolicy, and
  update DpoContradiction matches to Dangling and VirtualLigand.

umol remains an alpha library. Canonical representatives may change between
0.x releases and are not persistent identifiers.
