# 270 — Solid wedge joins and hashed wedge termination

Status: Completed
Date: 2026-12-12
Relates: [264](264-iupac-acs-depiction-style-2026-12-03.md),
[225](225-depiction-problems-2026-09-09.md)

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
for each bond. Bridged-ring crowding and label clearance remain deferred in 225 §4.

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
- [x] **S0b** (`src/depict.rs`, `src/depict/molecule.rs`) — **breaking (red→green)** `[dep: S0a]`
  After wedge selection, `molecule::depict` records the far endpoint in `WedgeItem.continuation`
  only when the base is unlabeled and its sole other bond is a plain single bond. Bond IDs
  distinguish incident bonds even when unrelated atoms coincide. Tests cover both bond
  directions, terminal, labeled and branched bases, multiple and nonliteral bond orders,
  shared wedge bases and preservation of the endpoint in reaction items.

### S1 — Render the junction

- [x] **S1a** (`src/svg.rs`) — **additive (green)** `[dep: S0b]`
  `svg::solid_wedge_bond_polygon` intersects each tapered side with the corresponding stroke
  edge and closes the polygon through the start of the outer edge to avoid a notch. An outer
  corner beyond the miter limit gets a bevel. The base stays flat for degenerate geometry,
  an inner corner beyond the limit or a join that would run past either segment's far end.
  Tests cover both turns, reversed bond order, short segments and acute angles. The hashed
  bend, camphor and norbornanol SVGs matched their pre-change baselines byte for byte.
- [x] **S1b** (`src/svg.rs`) — **additive (green)** `[dep: S0b]`
  `svg::hashed_wedge_segment` leaves one stroke width of clear space after accounting for
  the round caps and the outgoing bond's angle. Short wedges share the available space
  between three bars and the end gap. If shortening would make the bars touch, they use
  the full length. `svg::render_wedge` spreads the taper across the resulting span with
  the original tip and base widths. The 120° unit bend has six bars. Terminal hashes
  retain their original positions and count.

### S2 — Verify molecule and reaction SVG

- [x] **S2a** (`src/svg.rs`, `src/depict/reaction.rs`) — **additive (green)** `[dep: S1a, S1b]`
  Tests check that both wedge kinds and their continuations retain separate SVG groups
  and source references under the same label mask in a molecule and on both reaction
  sides. Reflecting the product layout switches the wedge kind and preserves the
  stereochemical configuration. `cargo test --locked -p umol-io --features "depiction proptest"`
  passed all 4,696 tests. With `conformance` also enabled, all 17,579 passed.

  At a 14.4 pt bond length the solid bend has no visible step and the last hash clears
  the outgoing bond. Camphor and norbornanol matched their baseline SVGs byte for byte.
  Repeating the S0a benchmark gave 3.891 µs for the hashed bend (down 0.262 µs) and
  2.752 µs for the solid bend (up 0.317 µs). These times cover SVG rendering alone.

The critical path runs from S0a through S0b to both independent S1 subitems, then S2a.
All three stages are required.
