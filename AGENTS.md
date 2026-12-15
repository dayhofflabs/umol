# Working in umol

umol is a Rust workspace for explicit molecular representations and operations, with Python
bindings in `umol-py`. Graph IR, graph views, geometry, and external formats are distinct models;
a format boundary is not the molecular model.

## Map

- `umol-graph-ir` defines the molecular and reaction DSLs and their semantic graph IR.
- `umol-graph-core` provides graph data structures and domain-independent graph
  algorithms.
- `umol-graph` provides chemistry-aware operations over the graph-IR model.
- `umol-io` owns external-format boundary representations and parsers.
- `umol-coordgen-sys` provides the vendored native boundary for feature-gated
  2D coordinate generation.
- `umol-geometric*` provides geometric representations and their connection to
  the graph model.
- `umol-py` exposes the supported high-level surface to Python.

The graph IR, graph views, geometric, and external-format representations are distinct
models. Do not treat a format boundary type as the one true molecular model.

## Crate map

| Crate | Responsibility |
| --- | --- |
| `umol-coordgen-sys` | Feature-gated vendored CoordGen source and native 2D-coordinate boundary |
| `umol-graph-ir`, `umol-graph-ir-macros` | Molecular and reaction DSLs, graph IR, constraints, edits, deltas, and validation vocabulary |
| `umol-chem` | Elements, isotopes, spin, occupation, units, and other chemistry vocabulary |
| `umol-edn`, `umol-edn-macros` | EDN parsing, formatting, and macros |
| `umol-graph-core` | Graph storage, relations, rewriting primitives, and graph algorithms |
| `umol-graph` | Chemistry models, resolution, validation, transformations, matching, and fingerprints |
| `umol-io` | SMILES and CTfile boundary objects, TableIR, parsing, and format configuration |
| `umol-geometric-core` | Coordinates, orientations, and geometric primitives |
| `umol-geometric` | Geometric molecular models |
| `umol-geometric-graph` | Conversion between geometric and graph molecular models |
| `umol-perm` | Permutations, cosets, and related stereo algebra |
| `umol-params` | Model-dependent chemistry parameters |
| `umol-msym`, `umol-msym-sys` | Molecular-symmetry wrapper and native interface |
| `umol-nauty-sys` | Vendored native foundation for nauty integration |
| `umol-py` | Python bindings and Python package |
| `umol-utils` | Small cross-cutting infrastructure |

## Repository rules

- At the `umol-graph-core` and `umol-io` algorithm layers, callers select algorithms explicitly.
  Higher layers may use operation-specific config defaults; algorithm choice is not a chemistry
  parameter.
- Chemistry-dependent rules (element, charge, valence, electron-contribution, stereogenic
  eligibility) belong in explicit chemistry models (`ChemistryModel`, `ValenceModel`,
  `AromaticityModel`, `StereoModel`), never in hardcoded element or charge tables inside
  perceivers, transforms, or consumers. Treat pre-existing hardcoded tables as defects to flag,
  not precedent to mirror.
- Keep external formats behind boundary types. Conversion to graph IR may be lossy or model-dependent.
- Rust/Python boundary methods are `from_rust` and `to_rust`; prefixed Rust imports in `umol-py`
  drop `umol-`.
- Expose a Rust type or method in `umol-py` only when there is a concrete Python use case; do not
  mirror low-level IR plumbing for blanket Rust/Python parity. For every exposed surface, every
  Python/Rust difference needs a specific justification: names, semantics, lifecycle, ownership,
  and copying. Preserve Rust operations; do not create domain operations in bindings. Prior code,
  tests, or acceptance do not justify a deviation. Apply `docs/development/python-api.md`;
  unreviewed differences remain unresolved.
- Names and visibility are design decisions across all scopes (`pub`, `pub(crate)`, `pub(super)`,
  and private helpers). Do not hide unfinished design in internal glue, reintroduce retired names
  or shapes under narrower visibility, indiscriminately re-export, or proliferate seams.
- Practice terminology parsimony: do not coin new role/type suffixes or domain vocabulary outside
  `docs/development/nomenclature.md` without flagging them first, even on internal types and
  helpers — future agents treat existing names as precedent.
- Before changing an invariant-bearing public API, enumerate its intended public symbols and match
  each constructor, conversion, visibility, and failure boundary to a settled decision. Reconcile
  every changed symbol before completing a staged subitem; passing tests do not override the contract.
- Closed or producer-issued types gain no arbitrary-parts, bytes, handles, or independent-context
  constructor unless explicitly settled. Public transformations must preserve their invariant.
- Property tests state laws; preserve the stated law when changing generators or assertions.
  Algorithm work starts with correctness fixtures, properties, and benchmarks. External comparisons
  are evidence, not runtime dependencies.
- Code states current behavior; discussion documents preserve reasoning and history.

Normative guides are `docs/development/data-types.md` (construction and fallibility),
`integrity.md` (representation contracts), `operations.md` (operation semantics),
`nomenclature.md` (terms and public names),
`property-tests.md` (property suites), and `python-api.md` (binding semantics and ownership).
Discussion documents are non-normative and must not be cited from source comments or public rustdoc.

## Working rules

- Be direct and compact: answer first; omit preambles, restatements, closings, filler, flattery, and
  repeated context. Correct errors plainly and retain user corrections for the session.
- Inspect files and code before claims or edits. Say what is unknown; never invent paths, symbols,
  signatures, or behavior. Own mistakes instead of deflecting to pre-existing or out-of-scope work.
- Keep scope exact: no speculative features, adjacent refactors during a fix, or unnecessary files.
- Never perform mutating git operations; read-only git is allowed.
- Prefer direct code for one-off work. Before load-bearing design changes, discuss simplicity,
  generality, and correctness. Expose structural problems rather than hiding them in stubs, shims,
  bridges, or helpers; ask when the principled design is unclear.
- When an edit hits an existing seam or naming pattern that conflicts with settled design, do not
  mirror it or add a new helper to match it. Wire directly to the settled abstraction with zero new
  bridge helpers, or stop before editing and flag the seam in a few lines (contain locally vs. fix
  inline).
- Core-crate changes require (i) a demonstrated consumer benefit or measured bottleneck (never
  symmetry-only additions or one-off hacks) and (ii) a full SIN review. In experimental crates,
  mark provisional shortcuts explicitly, log repeated core-IR unpacking or workarounds as core
  gaps, and never copy core anti-patterns. Triage core gaps before coding: batch algebraic/API
  gaps into a pruned worklist and staged implementation plan on a core branch; isolate
  chemistry-model defects into a dedicated worklist rather than patching them inline mid-feature.
- Do not design for backward compatibility; make breaking changes when technically necessary. Do not
  infer real scale from guesses or treat current tests/benchmarks as representative during design.
  Prefer a maintained library to manual reimplementation.
- When asked only for options, do not append unsolicited recommendations.
- Prefer names to explanatory comments. No long comments, self-talk, implementation history,
  decorative dividers, or stock values such as 42. Put imports at module scope and use `module.rs`,
  not `module/mod.rs`.
- In prose, use bare type/trait/constant names and parent-qualified free functions.
- Apply `ir-literal-extraction` before graph-IR literal extraction in `umol-graph` or higher crates.
- Before implementation, inspect the whole requested subitem. Resolve routine choices from the
  specifications, repository rules and prior decisions. Group any new or changed public API
  signatures and genuinely unresolved design decisions into one review before the affected edits.
  Show bare signatures and wait for confirmation. Reuse approvals already given. For staged work,
  present foreseeable decisions for the next subitem at the preceding handoff when possible.
- When a requirement would materially change behavior, cost or scope, check whether the user has
  settled the tradeoff. If it remains open, flag it in the grouped review with the concrete cost
  and the simpler option. This applies even when the requirement appears in existing documentation.
- Choose internal helpers, including cross-module helpers, and make mechanical caller migrations
  without further approval. Apply the same design and naming rules and report the Symbol Diff.
- Once work starts, carry it through verification without requiring the user to monitor progress.
  Interrupt only for a decision that blocks the agreed work. Continue independent work while waiting.
- Fix in-scope issues. Track each unresolved finding as an explicit open item in the active worklist
  with evidence and a way to verify resolution. Surface open items at handoff, including any for
  which there is no worklist. Keep incomplete scope open.
- Before declaring any code edit or staged subitem complete, inspect the full diff and report a
  compact **Symbol Diff** listing every added or renamed non-test item (`struct`, `enum`, `trait`,
  `type`, `fn`, `mod`, Python `class`/`def`) across all visibilities with a one-line reason and any
  newly coined suffix/term checked against `docs/development/nomenclature.md`. Passing checks do
  not replace this review. When challenged, inspect producers and consumers before defending or
  editing.
- A request for outstanding SIN (semantics, interfaces, nomenclature) requires an independent
  completeness audit of the named scope. Inventory public and internal structures, stored state,
  defaults, failure and lifecycle behavior, Rust/Python surfaces, and requirements from later subitems.
- Check design assumptions against relevant producers, consumers, tests, properties, and normative
  guides. Treat plans as claims to verify. Distinguish explicit user decisions, implemented facts,
  consequences settled by repo rules, and unresolved questions. Preserve approved decisions and
  expose conflicting requirements; existing code or plan text does not establish design approval.
- Keep SIN audits read-only unless edits are requested. In a dedicated SIN discussion, present
  unresolved questions one at a time. For implementation, use the grouped review above.
  Before declaring all SIN settled, state the checked coverage and any unexamined areas. Resolving
  the questions surfaced so far does not establish that the audit is complete.

## Authority and synchronization

- `AGENTS.md` is the sole repository instruction file; `CLAUDE.md` only points here.
- `.agents/hooks.json` configures read-only repository agent lifecycle hooks (never mutates git).
- `.agents/skills` and `.claude/skills` expose the same names. A shared skill has one canonical
  body and a redirect in the other catalog; keep redirect frontmatter aligned.
- Current code and tests define implemented behavior.
- `discussion/000-status.md` defines discussion status. Proposed work is not implemented; a
  completed record covers only its completed scope. Basenames are at most 55 characters.
- `scratch/` holds temporary data, experiments, and exploratory code and outputs.
- `materials/` holds background information such as datasets, papers, and external reference sources;
  do not place exploratory code or experimental outputs there.

## Session start

1. Read this file.
2. Run `git status --short`; preserve unrelated changes.
3. Read the status vocabulary and relevant rows in `discussion/000-status.md`.
4. Open the named or linked discussion document.
5. Inspect the current API, implementation, tests, and benchmarks before claims or edits.
6. Load applicable repository skills before implementation planning or test edits.
7. Before PyO3 builds or Python tests, activate `umol-py/.venv` and confirm Python 3.13.

Start from the status index and follow relevant links; never read the archive chronologically.

## Verification

- Format: `cargo +nightly fmt --all`
- Test: `cargo test --workspace`
- Lint: `cargo clippy --workspace --all-targets -- -D warnings`
- Python: activate `umol-py/.venv`, run `maturin develop`, then `pytest -q umol-py/tests`

Use narrow checks while iterating, then the plan's gate. Run feature-gated property and conformance
suites explicitly; the default workspace test does not cover them.
Keep verification proportional to the change. Check available space before repeated builds and
limit cache growth with `CARGO_INCREMENTAL=0` or a temporary target directory as appropriate.
