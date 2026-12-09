# 265 — 0.12 release preparation

Status: Completed
Date: 2026-12-09
Relates: [202](202-release-followups-2026-08-19.md),
[249](249-release-0-11-preparation-2026-11-16.md),
[release guide](../docs/development/releases.md)

## Scope and boundaries

Prepare 0.12.0 using `v0.11.0` as the release baseline (PRs `#51`–`#61`).

- Retain Python `>=3.9`, `abi3-py39`, Rust `1.87`, and `ubuntu-24.04` wheel-build/test runners.
- Defer Sphinx docstrings and the Read the Docs Python documentation site beyond 0.12.0.
- `0.12.0` is the last release that distributes `docs/umol-whitepaper.pdf` directly in the
  repository; after publication and arXiv submission, the whitepaper link switches to the
  permanent arXiv URL under doc 202.
- Git mutations, tagging, and release-workflow dispatch remain author-controlled.

## Preparation and verification

- Updated the workspace version to `0.12.0`, all 39 internal dependency requirements across 11
  member manifests, and all 19 workspace package entries in `Cargo.lock`.
  `cargo metadata --locked --offline --no-deps --format-version 1` agrees.
- Audited dependencies with `cargo audit` and `-W unused-crate-dependencies`: moved test-only
  `serde_json` (`umol-chem`), `map-macro` (`umol-io`), and `umol-edn` (`umol-graph`) to
  `[dev-dependencies]`; removed unused `num`, `num-traits`, and `umol-params` from
  `umol-geometric` and unused `indexmap` and `umol-utils` from `umol-graph-ir`; ran targeted
  MSRV-safe `cargo update -p serde_json -p rustix -p pin-project-lite` (`serde_json 1.0.157`,
  `rustix 1.1.6`, `pin-project-lite 0.2.19`, `libc 0.2.191`, `linux-raw-sys 0.12.1`), clearing
  all vulnerabilities, unsound, and yanked advisories (leaving only three unmaintained notices:
  optional `chrono`, transitive `paste`, and dev-only `pin-utils`). Recorded the audit and
  unused-dependency procedure in `docs/development/releases.md`.
- Verified all 19 publication targets in `.github/workflows/release.yml` match the workspace
  and appear in valid dependency order. No workflow or support-policy files were changed.
- Replaced `RELEASE_NOTES.md` with `0.12.0` changes since `v0.11.0` and migration guidance.
- Updated `README.md` version references (`0.12.0`, baseline `0.11.0`, Rust dependency examples).
  The `Prepared*` snippets added since `v0.11.0` and refreshed `docs/images/adenine.svg` were
  retained. All 20 executable README blocks (19 Python blocks and the Rust `depiction` example)
  executed cleanly against the `0.12.0` checkout and rebuilt Python extension.
- Refreshed `docs/umol-whitepaper.pdf` (byte-identical to the author-edited `0.12.0` manuscript
  `main.pdf`; clean `pdflatex` + `biber` arXiv tarball `umol-cheminformatics.tar.gz` verified).
- Rebuilt `umol-py` `0.12.0` in `umol-py/.venv` (Python `3.13.18`) via `maturin develop --locked`.
  The full Python suite passed: `3,891 passed, 2 skipped`.
- Ran the whitepaper driver `tests/run.py` against this `0.12.0` checkout and rebuilt Python
  extension: all 12 Rust listings (13 test cases) and all 30 Python/data test cases passed.
- Passed `cargo +nightly fmt --all -- --check`,
  `cargo clippy --locked --workspace --all-targets --all-features -- -D warnings`,
  `RUSTDOCFLAGS="-D warnings" cargo doc --locked --workspace --all-features --no-deps`,
  `cargo +1.87.0 check --locked --workspace --all-targets --all-features` (MSRV), and
  `git diff --check`. The author additionally ran workspace-wide `nextest` with `--all-features`
  and local fuzz checks.

## Closeout — 2026-12-09

Release preparation and local verification for `0.12.0` are complete. Commit, PR/merge,
`v0.12.0` tag, manual dispatch of `.github/workflows/release.yml`, and post-publication
verification follow the release guide. Publication has not occurred.
