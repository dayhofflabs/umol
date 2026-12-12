# 270 — Solid wedge joins and hashed wedge termination

Status: In Progress
Date: 2026-12-12
Relates: [264](264-iupac-acs-depiction-style-2026-12-03.md)

## Scope

Improve legibility where the wide end of a wedge meets a plain single bond at an unlabeled
atom. The bends in `scratch/wedges.pdf` illustrate the problem. Keep the ACS proportions from
264 §2.7. Exact agreement with ChemDraw is unnecessary.

- **Solid wedges.** The perpendicular base leaves a visible step at a bend. Where there is
  exactly one continuation, extend or trim each tapered side to meet the corresponding edge
  of the plain bond. Use the miter limit from 264 §2.6 to avoid spikes at acute angles.
  Preserve terminal wedges and the existing join between two solid wedges.
- **Hashed wedges.** The last bar sits on the atom and merges with the outgoing bond. Leave
  enough clearance to distinguish the two. Keep round caps and the nominal 2.5 pt hash spacing
  for a 14.4 pt bond (*The ACS Style Guide*, 3rd ed., Box 17-2, p. 381). On short wedges,
  keep at least three bars and reduce the end gap as needed.

Preserve atom positions, wedge selection, stereochemical sense and separate SVG references
for each bond.

## Deferred

Keep CoordGen and leave its coordinates unchanged. Defer two problems beyond these joins.

- **Bridged rings.** In camphor, the two methyl bonds at the bridge are each 37% of a
  nominal bond length and only 27° apart.
- **Label clearance.** In CH₃S(=O)Br, the S and Br label masks can hide every bar of the
  hashed S–Br bond.

## Staged implementation plan

All changes are internal to `umol-io`. Each subitem includes its own `#[rstest]` cases.

### S0 — Identify the continuation

- [x] **S0a** (`src/depict/molecule.rs`, `benches/svg.rs`) — **additive (green)** `[dep: none]`
  At the 120° bend in `acyclic_smaller_branch`, both configurations select bond 7 and
  leave bond 8 plain. The tests check both segments' endpoints and references. Local
  Criterion estimates for rendering the prepared depictions were 4.153 µs for
  `hashed_wedge_bend` (Th0) and 2.435 µs for `solid_wedge_bend` (Th1) with
  `cargo bench --locked -p umol-io --features depiction --bench svg`
  (Rust 1.99.1, aarch64-apple-darwin).
- [ ] **S0b** (`src/depict.rs`, `src/depict/molecule.rs`) — **breaking (red→green)** `[dep: S0a]`
  Carry the optional far endpoint of the continuation on WedgeItem. In `molecule::depict`,
  use the unlabeled base atom's two incident bonds. The other bond must be a plain single
  bond after wedge selection. Update WedgeItem literals in both modules, `src/depict/reaction.rs`
  and `src/svg.rs` together. Exclude terminal, labeled and branched bases, multiple bonds and
  other wedges. Test that coincident unrelated atoms cannot supply a continuation.

### S1 — Render the junction

- [ ] **S1a** (`src/svg.rs`) — **additive (green)** `[dep: S0b]`
  Use Segment2D::offset to locate the outgoing bond edges half a stroke width from its axis.
  Intersect each edge with the corresponding wedge side using
  `umol_geometric_core::line_intersection`. Close the polygon against the stroke without a gap.
  Bound acute joins and retain the flat base for degenerate geometry. Check both turns with
  a single wedge in the scene, reversed bond order, short segments and unchanged shared-base joins.
- [ ] **S1b** (`src/svg.rs`) — **additive (green)** `[dep: S0b]`
  In `svg::render_wedge`, allow for the outgoing stroke and round caps when placing the last
  hash. Redistribute the bars over the available length, preserving the taper. Check positions,
  widths and clearance on unit and long bonds, the three-bar minimum with reduced clearance
  on short bonds, and unchanged terminal hashes.

### S2 — Verify molecule and reaction SVG

- [ ] **S2a** (`src/svg.rs`, `src/depict/reaction.rs`) — **additive (green)** `[dep: S1a, S1b]`
  Check separate bond and wedge groups, masks and references on both reaction sides.
  Run `cargo test -p umol-io --features "depiction proptest"` and repeat the `svg` benchmark.
  Inspect the bends at publication size and compare camphor and norbornanol with the baseline.

The critical path runs from S0a through S0b to both independent S1 subitems, then S2a.
All three stages are required.
