# Development guides

These are living, normative guides for repository development. They are updated in place when a
rule changes and carry neither dates nor implementation status.

- [Algorithm execution contracts](algorithms.md) defines result-delivery forms, the
  visitor/collector layering, uniform delivery across selector variants, the streamability
  requirement, and the payload and emission-order contracts.
- [Data type contracts](data-types.md) defines construction, conversion, validation tiers,
  transformation, representation ownership and crate layering, provenance, fallibility, and public
  contract review.
- [Operation semantics](operations.md) defines resolver refinement, conflicts, discharge, and
  failure recovery, and model-dependent conformance validation of constraints and explicit entities.
- [Representation integrity](integrity.md) defines the narrow closed-container exception, inventories
  every molecule, reaction, and reaction-span integrity check, and records the concrete failure each
  check prevents.
- [Nomenclature](nomenclature.md) defines repository-specific terms and public naming conventions.
- [Python API](python-api.md) defines ownership, mutability, view, editor, conversion, and nested
  value contracts for the Python bindings.
- [Property tests](property-tests.md) defines executable-specification, evidence, documentation,
  and property-suite organization policy.
- [Releases](releases.md) defines release scope, whitepaper and README review, version updates,
  verification and publication.

Dated documents under `discussion/` retain design rationale, alternatives, implementation plans,
and historical snapshots. They may record the provenance of a settled rule but are not normative.
Source comments and public rustdoc must be self-contained and must not require a discussion document
to explain their contract.

When a discussion settles a general development rule, update the applicable living guide in the
same work item. Do not copy the rule into a second guide. `discussion/000-status.md` tracks dated
work; living guides do not appear in that status table.

## Rust documentation examples

Include an example when it helps a reader use a public API. Examples are optional. Run executable
examples as doctests. Keep correctness tests, edge cases and properties in the regular test suites.

Use `compile_fail` to illustrate invalid API use and `no_run` for examples that can compile but
need resources unavailable in CI. Use `ignore` only when the example cannot be tested and explain
why.

Run `scripts/run-ci.sh doctest` to check the workspace with all features. Repeat a doctest under
another feature combination only when the example demonstrates behavior specific to that combination.
