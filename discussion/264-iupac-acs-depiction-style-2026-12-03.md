# 264 — IUPAC and ACS 1996 depiction style

Status: Completed
Date: 2026-12-03
Relates: [220](220-readable-depiction-2026-09-02.md),
[225](225-depiction-problems-2026-09-09.md),
[228](228-svg-render-configuration-2026-09-15.md),
[230](230-label-mask-extents-2026-09-29.md),
[262](262-iupac-depiction-rules-2026-12-03.md),
[270](270-stereo-wedge-joins-2026-12-12.md),
[operations](../docs/development/operations.md)

## 1. Scope and provenance

This document closes the remaining IUPAC graphical-standard discrepancies parked in
[262 §4](262-iupac-depiction-rules-2026-12-03.md), fixes visual and standard-compliance defects
identified by auditing the current lowering/SVG code and rendered previews, calibrates `umol-io`
SVG and reaction-annotation proportions to the ACS Document 1996 style sheet, and refreshes the
`README.md` adenine SVG asset.

### Primary sources

- **ST** — J. Brecher, *Graphical representation of stereochemical configuration (IUPAC
  Recommendations 2006)*, Pure Appl. Chem. **78**(10), 1897–1970 (2006),
  `materials/depiction/10.1351_pac200678101897.pdf` (`ST-0.3`, `ST-1.3.3`).
- **GR** — J. Brecher, *Graphical representation standards for chemical structure diagrams (IUPAC
  Recommendations 2008)*, Pure Appl. Chem. **80**(2), 277–410 (2008),
  `materials/depiction/10.1351_pac200880020277.pdf` (`GR-0.6`, `GR-1.1`–`GR-1.6`, `GR-1.10`,
  `GR-1.10.3`–`GR-1.10.4`, `GR-2.1.1`–`GR-2.1.3`, `GR-2.1.7`, `GR-5.1`–`GR-5.5`).
- **ACS** — A. M. Coghill & L. R. Garson (eds.), *The ACS Style Guide*, 3rd ed., American Chemical
  Society (2006), `materials/depiction/ACS_style_guide.pdf` (Chapter 15 pp. 353–356; Chapter 17
  pp. 375–385, **Figure 17-1** p. 376, **Box 17-2** p. 381).
- **Reference font metrics** — DejaVu Sans (`DejaVuSans.ttf`, 2048 upem) and Arial/Liberation Sans
  (`Arial.ttf`, 2048 upem) per [230](230-label-mask-extents-2026-09-29.md).

### Scope boundaries

- **In scope:** `umol-io` depiction scene, molecule/reaction lowering, and SVG rendering
  (`depict.rs`, `depict/molecule.rs`, `depict/reaction.rs`, `svg.rs`), affected tests in `umol-io`
  and `umol-py`, and regenerating `docs/images/adenine.svg`. No public Rust or Python type, trait,
  or method signatures change (`SvgConfig::default().mapping_index_text_size` updates to `0.42`
  with the ACS scale).
- **Out of scope:** automatic selective hydrogen unfolding inside `umol-io` (blocked by crate
  dependency direction `umol-graph -> umol-io` and `Depict`'s 1-to-1 frame contract; callers use
  `umol-graph`'s `HydrogenUnfolder` explicitly), wavy bonds for undetermined stereo (`ST-0.4` /
  `ST-4.4`), overlay bonds (`GR-1.7`–`GR-1.9`), contracted labels/abbreviations (`GR-2.2`–`GR-2.3`),
  and enhanced stereo (`ST-6`).

## 2. Settled design decisions

### 2.1 Isolated methane and two-atom components (`GR-2.1.1`, `GR-2.1.2`)

- **Isolated carbon (`GR-2.1.1` pp. 299–300, `GR-2.1.2` p. 301):** `molecule::atom_label` no longer
  suppresses `implicit_hydrogens` on undecorated isolated carbons. Methane (`C#h4`) renders as
  `CH₄`; a bare carbon atom (`C#h0`) still renders as `C`.
- **Two-atom components (`GR-2.1.2` p. 302 and standalone `C–X`):** Any carbon atom with degree 1
  whose sole neighbor also has degree 1 is labeled explicitly (retaining its `implicit_hydrogens`,
  isotopes, charges, and unpaired electrons). This covers ethane (`H₃C–CH₃`), ethene (`H₂C=CH₂`),
  ethyne (`HC≡CH`), bare `C–C`, methanol (`H₃C–OH`), formaldehyde (`H₂C=O`), HCN (`HC≡N`), and bare
  `C–O` in O(1) without component traversal, including inside multi-component molecules such as
  `CC.CCO`, while leaving terminal carbons in 3+-atom components unlabeled.

### 2.2 Polyradicals and radical ions (`GR-5.3`, `GR-5.5`)

- `molecule::append_charge_and_unpaired` (shared by atom labels and aromatic-system annotations)
  formats unpaired electrons before formal charge per `GR-5.3` (p. 376) and `GR-5.5` (p. 377):
  - `unpaired == 1`, uncharged → `•`
  - `unpaired == n > 1`, uncharged → `{n}•` (never adjacent `••`, reserved for lone pairs under
    `GR-5.2`)
  - `unpaired == 1`, charged → `•+`, `•−`, `•2+`, `•2−`, `•12−`
  - `unpaired == n > 1`, charged → `({n}•)+`, `({n}•)−`, `({n}•)2+`, `({n}•)12−` (parentheses prevent
    ambiguity over whether `{n}` applies to the charge per `GR-5.5`)
  - `unpaired == None`, charged → `+`, `−`, `2+`, `2−` (unchanged)
- Add exact `max(DejaVu Sans, Arial/Liberation Sans)` advance width for `'('` and `')'` in
  `svg::character_advance`: `max(799, 682) = 799` (at `2048` units/em).

### 2.3 Vertical stacking, reversed isotopic ions, and per-run SVG label masks (`GR-2.1.3`, `GR-2.1.7`, `GR-5.1`)

- **Primary-row charge (`GR-2.1.7` p. 306):** When `LabelAlignment` is `Above` or `Below` (with
  `hydrogen_count > 0`), `charge_and_unpaired` stays on the primary atom row alongside the element
  and isotope (`[isotope^][element][charge_and_unpaired^]`, anchored on `element`'s center), while
  the secondary stacked row holds only `[H[_count]]`.
- **Dynamic `Above` row clearance:** Moving `charge_and_unpaired` onto the primary row places
  `H₂`'s subscript `₂` directly above `N`'s superscript `+` at the same x-offset. For `Above`
  stacking, compute the vertical row separation from the horizontally overlapping primary/upper run
  pairs (`ATOM_LABEL_STACK_OFFSET.max(primary_ascent + upper_depth + ATOM_LABEL_STACK_ROW_GAP)`),
  keeping plain `NH` and `NH₂` tight at `ATOM_LABEL_STACK_OFFSET` while expanding `Above` rows
  cleanly whenever facing scripts (`₂` over `+`, or `H` over `¹⁵` on narrow elements) would collide.
- **Reversed isotopic ions (`GR-2.1.3`, `GR-5.1`):** When `alignment == LabelAlignment::Right`,
  `hydrogen_count == 0`, and both `isotope` and `charge_and_unpaired` are present (e.g.,
  `[18O-]C=O`), keep the charge on the right (`¹⁸O⁻`) instead of emitting adjacent left
  superscripts (`⁻¹⁸O` / `²⁻¹⁸O`).
- **Per-run mask rectangles:** At ACS 1996 `10 pt / 14.4 pt` text size, a single full-height
  bounding rectangle across decorated or stacked labels erases incoming diagonal or vertical bonds
  through empty space beneath superscripts or above subscripts (e.g., `C–NH₂` in adenine,
  `¹⁵NH₂⁺` in charged amines). `svg::render_atom_mask` emits one rounded
  `<rect class="umol-atom-mask">` per typographic run (base run, left superscript, right subscript,
  right superscript, and separately per row for vertical stacks), keeping continuous coverage over
  every glyph per [230](230-label-mask-extents-2026-09-29.md) while keeping single-element labels
  (`O`, `N`, `Cl`, `F`) as a single rectangle. `SvgViewBox` unions all run boxes for each atom.

### 2.4 Bridged-ring `ST-1.3.3` wedge precedence on CoordGen layouts

- CoordGen lays out camphor's bridged 6-ring with `170.8°` and `172.6°` bridgehead ring-edge angles
  (geometrically valid, non-degenerate `wedge_coset`). In `molecule::single_wedge_geometry`,
  shortest bridged-ring bridgehead bonds (`is_shortest_bridge`, `topological_role == 0`) are already
  exempt from `reentrant_wedge`; they are now also exempt from the soft `170°` `collinear_plain`
  penalty so `ST-1.3.3` wedges the 1-carbon `C(CH₃)₂` bridge and leaves the bridgehead methyl plain.

### 2.5 Centered double-bond extension and acyclic *trans*/tetrasubstituted offset (`GR-1.10`, `GR-1.10.3`, `GR-1.10.4`)

- **Seamless centered double-bond joins (`GR-1.10` p. 296, ACS Fig. 17-1):** Extend `pub(crate)`
  `DoubleBondAlignment::Centered` to carry four unitless trim factors
  (`left_start`, `left_end`, `right_start`, `right_end`, all `0.0` by default):
  - At each **unlabeled** endpoint of a `Centered` double bond, for each side (`Left` / `Right`),
    if at least one other incident bond lies on that side, set the side's factor to `cot(theta)`
    for the tightest angle `theta` to the double bond on that side (`0.0` at labeled endpoints or
    when no bond lies on that side).
  - In `svg::render_bond`, each `±BOND_GAP / 2` line shifts its start by `+factor * (BOND_GAP / 2)`
    and its end by `-factor * (BOND_GAP / 2)` along the bond direction: `theta > 90°` gives
    `cot(theta) < 0` (extending outward so ketones `120°`, camphor `135°`, and cyclopropanone
    `150°` land cleanly on the adjacent bonds with zero V-notch), while `theta < 90°` gives
    `cot(theta) > 0` (shortening cleanly to stop on an acute adjacent bond). Outward extension is
    clamped by `MAX_CENTERED_DOUBLE_BOND_EXTENSION_FACTOR = 2.0` (and adjacent bond length in
    lowering); inward shortening uses `DOUBLE_BOND_MAX_TRIM_FRACTION`.
- **Acyclic *trans*-disubstituted and tetrasubstituted double bonds (`GR-1.10.3`, `GR-1.10.4` p. 298):**
  `GR-1.10.3` explicitly marks centered acyclic *trans*-alkenes (`R–CH=CH–R`) `Not acceptable`, and
  `GR-1.10.4` prefers offset placement for tetrasubstituted alkenes. In
  `molecule::acyclic_double_bond_side`, when `left_count == right_count > 0`, pick the screen-top
  side (`unit_left_normal.y > GEOMETRY_EPSILON`, breaking exact-vertical ties by
  `unit_left_normal.x > 0.0`). This is atom/bond relabeling-invariant and automatically shortens
  only the *cis* endpoint via `double_bond_endpoint_trim`, leaving the *trans* endpoint unshortened
  per `GR-1.10` p. 296.

### 2.6 Solid-wedge mitered joins and hashed-wedge geometry (`ST-0.3`, `GR-1.3`, `ACS Box 17-2`)

- **Mitered shared-base join for meeting solid wedges:** When two `WedgeKind::Solid` wedges meet at
  the same `base` vertex (e.g., both bridgehead wedges meeting at norbornanol's unsubstituted
  `–CH₂–` bridge apex), flat-ended trapezoids leave an outer V-notch. In `svg::render` /
  `svg::render_wedge`, pairs of `WedgeKind::Solid` items sharing `base` intersect their outer and
  inner tapered side rays (clamping extreme acute miters to a clean bevel at
  `MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH` with `MAX_WEDGE_MITER = 2.5`) so both polygons share a
  seamless join edge while preserving separate `<g data-umol-item="wedge">` groups and
  `data-umol-references`.
- **Hashed-wedge cap compensation and spacing-based count (`GR-1.3`, `ACS Box 17-2`):**
  - Subtract `BOND_WIDTH / 2.0` from each hash bar's segment half-length
    (`(half_width - BOND_WIDTH / 2.0).max(0.0)`) so `stroke-linecap="round"` yields a visual outer
    envelope from `BOND_WIDTH` at `wedge.tip` (eliminating the `2×`-width sideways nub at
    stereocenters) to `2 * WEDGE_BASE_HALF_WIDTH` at `wedge.base` (matching `WedgeKind::Solid`
    width exactly).
  - Compute the hash bar count from segment length and `WEDGE_HASH_SPACING`:
    `((segment.length() / WEDGE_HASH_SPACING).round() as usize + 1).max(WEDGE_MIN_HASH_COUNT)`
    with `WEDGE_MIN_HASH_COUNT = 3` (`GR-1.3`), keeping hash spacing consistent across short
    bridged bonds, unit bonds, and elongated bonds.

### 2.7 ACS Document 1996 scale-invariant proportions and reaction/aromatic annotations

`umol-io` emits a unitless SVG `viewBox` normalized to bond length `= 1.0`. Dividing **Box 17-2**
(*ACS Style Guide* p. 381: `14.4 pt` fixed bond length, `0.6 pt` line width, `18%` bond spacing,
`2.0 pt` bold width, `2.5 pt` hash spacing, `1.6 pt` margin width, `10 pt` Helvetica/Arial) by
`14.4 pt` gives a scale-invariant proportional preset (`GR-0.6`, ACS Ch. 15 p. 356), using
ChemDraw's `1.5 × bold width = 3.0 pt` wedge base width (confirmed visually over `2.0 pt`):

| Constant (`umol-io`) | Previous | ACS 1996 value | Derivation |
| --- | --- | --- | --- |
| `svg::BOND_WIDTH` | `0.06` | `0.042` | `0.6 pt / 14.4 pt = 0.0417` |
| `svg::BOND_GAP` | `0.12` | `0.18` | `18%` of bond length |
| `svg::WEDGE_TIP_HALF_WIDTH` | `0.03` | `0.021` | `BOND_WIDTH / 2 = 0.3 pt / 14.4 pt` |
| `svg::WEDGE_BASE_HALF_WIDTH` | `0.1` | `0.104` | `1.5 × 2.0 pt / 2 / 14.4 pt = 0.1042` (`3.0 pt` base) |
| `svg::WEDGE_HASH_SPACING` | fixed `8` bars | `0.174` | `2.5 pt / 14.4 pt = 0.1736` (`7` bars / `~3×` line gap on unit bond) |
| `svg::DASHED_CONTOUR_WIDTH` | `0.04` | `0.03` | Proportional to `BOND_WIDTH` |
| `svg::TEXT_SIZE` | `0.45` | `0.694` | `10 pt / 14.4 pt = 0.6944` (cap height `~0.50`, `GR-1.1`) |
| `svg::SCRIPT_TEXT_SIZE` | `0.315` | `0.52` | `7.5 pt / 14.4 pt = 0.5208` (`75%` of `TEXT_SIZE`; also aromatic annotations) |
| `svg::MAPPING_INDEX_TEXT_SIZE` | `TEXT_SIZE * 0.85` (`0.3825`) | `0.42` | `6.0 pt / 14.4 pt = 0.4167` (`~60%` of `TEXT_SIZE`, inside ACS 5–8 pt range) |
| `reaction::MAP_INDEX_COMPONENT_OFFSET` | `0.35` (`dist 0.495`) | `0.40` (`dist 0.566`) | Preserves `~0.105` clearance between `0.694` atom labels and `0.42` indices |
| `svg::ATOM_LABEL_HORIZONTAL_CLEARANCE` | `0.08` | `0.111` | `1.6 pt / 14.4 pt = 0.1111` |
| `svg::ATOM_LABEL_VERTICAL_CLEARANCE` | `0.08` | `0.111` | `1.6 pt / 14.4 pt = 0.1111` |
| `svg::ATOM_LABEL_MASK_CORNER_RADIUS` | `0.24` | `0.22` | Rounded within `clearance × √2/(√2−1)` and script box height |
| `svg::ATOM_LABEL_STACK_OFFSET` | `0.5` | `0.77` | `~1.11 × TEXT_SIZE` base stack offset (expanded dynamically on `Above` script overlap) |
| `svg::ATOM_LABEL_STACK_ROW_GAP` | — | `0.06` | Minimum font-metric vertical clearance between overlapping `Above` and primary runs |

- Non-mapping `DepictionItem::Text` items (aromatic-system charge/radical annotations per
  `GR-5.4`/`GR-5.5`) render at `SCRIPT_TEXT_SIZE` (`0.52`, half-height `0.215 < 0.28`
  `AROMATIC_ANNOTATION_CLEARANCE`), keeping them clean inside 5- and 6-membered rings.

### 2.8 `README.md` adenine SVG

Regenerate `docs/images/adenine.svg` directly from the snippet in `README.md`
(`Molecule.from_smiles("NC1=NC=NC2=C1N=CN2").depict().render_svg()`).

## 3. Staged implementation plan

Notation: `S0`–`S3` are green stage milestones; `S0a`, `S0b`, ... are individually reviewable
subitems carrying their own `#[rstest]` tests.

### Stage S0 — IUPAC lowering fixes (`umol-io`, `umol-py` test parity)

- **S0a** *(done)* (`umol-io/src/depict/molecule.rs`, `umol-io/src/svg.rs`, `umol-py/tests/test_depiction.py`) — **breaking (red→green)** `[dep: none]`
  - Remove isolated-carbon `implicit_hydrogens` suppression (`C#h4` → `CH₄`, `C#h0` → `C`) and
    explicitly label carbons in any 2-atom component (`H₃C–CH₃`, `H₂C=CH₂`, `HC≡CH`, `C–C`,
    `H₃C–OH`, `H₂C=O`, `HC≡N`, `C–O`).
  - Update affected 2-atom fixtures (`skeleton_carbon`, `isolated_carbon` in `molecule.rs`;
    `test_render_molecule`, `test_render_reaction`, `test_render_reaction_with_config` in `svg.rs`;
    `test_depiction_render_svg_with` in `umol-py/tests/test_depiction.py`) and add `#[rstest]`
    cases for methane, bare carbon, ethane, ethene, ethyne, methanol, formaldehyde, HCN, and
    multi-component `CC.CCO`.
- **S0b** *(done)* (`umol-io/src/depict/molecule.rs`) — **breaking (red→green)** `[dep: none]`
  - Update `molecule::append_charge_and_unpaired` to emit `GR-5.3` / `GR-5.5` polyradical and
    radical-ion scripts (`•`, `2•`, `•+`, `•2−`, `(2•)+`, `(2•)12−`).
  - Update existing radical/annotation unit tests and add `#[rstest]` cases across `1`/`2`/`3`
    unpaired electrons and neutral/single/multiple charges.
- **S0c** *(done)* (`umol-io/src/depict/molecule.rs`) — **additive (green)** `[dep: none]`
  - Exempt `is_shortest_bridge` candidates from the soft `170°` `collinear_plain` penalty in
    `molecule::single_wedge_geometry`.
  - Add `#[rstest]` cases for camphor (flattened `171°`/`173°` layout and full CoordGen `depict()`)
    and norbornanol verifying 1-carbon bridge wedges and plain bridgehead methyl.
- **S0d** *(done)* (`umol-io/src/depict.rs`, `umol-io/src/depict/molecule.rs`, `umol-io/src/svg.rs`) — **breaking (red→green)** `[dep: S0a]`
  - Extend `DoubleBondAlignment::Centered` with four unitless endpoint trim/extension factors
    (`left_start`, `left_end`, `right_start`, `right_end`) and compute `cot(theta)` joins at
    unlabeled endpoints in `molecule::double_bond_alignment` (`GR-1.10` p. 296), rendered with
    safe extension/trim clamping in `svg::render_bond`.
  - Update `molecule::acyclic_double_bond_side` to offset balanced acyclic double bonds
    (`left_count == right_count > 0`, i.e., *trans*-disubstituted per `GR-1.10.3` and
    tetrasubstituted per `GR-1.10.4`) toward the screen-top side with atom/bond relabeling
    invariance.
  - Update existing `double_bond_alignment` and `render_bond` tests and add `#[rstest]` cases for
    ketones (`120°`), 5-ring ketones (`135°`), cyclopropanone (`150°`), acute angles (`60°`),
    labeled endpoints (`0.0`), reversal symmetry, acyclic *trans*-alkene offset + relabeling
    invariance, and tetrasubstituted acyclic alkenes.

### Stage S1 — SVG label masking, `GR-2.1.7` stacking, reversed isotopic ions, and wedges (`umol-io/src/svg.rs`)

- **S1a** *(done)* (`umol-io/src/svg.rs`) — **breaking (red→green)** `[dep: S0b]`
  - Add `'('` / `')'` advance width (`799`) to `svg::character_advance`.
  - Fix `GR-2.1.7` stacked rendering in `svg::render_atom` to keep `charge_and_unpaired` on the
    primary row and only `H[_count]` on the stacked row, with dynamic `Above` row clearance
    preventing facing script overlap (`H₂` over `¹⁵N⁺`).
  - Fix reversed isotopic ions (`alignment == Right`, `hydrogen_count == 0`, both `isotope` and
    `charge_and_unpaired`) to render `¹⁸O⁻` rather than `⁻¹⁸O`.
  - Replace single-rect `atom_label_box` with per-run mask boxes (`atom_label_mask_boxes`) unioned
    into `SvgViewBox` and rendered as separate `<rect class="umol-atom-mask">` elements per run.
  - Update `svg.rs` atom rendering/mask tests and add `#[rstest]` coverage for `(2•)+`, stacked
    `¹⁵NH₂⁺` (`Above`/`Below` clearance + primary-row charge), `¹⁸O⁻` (`Right`), and lower-bond
    clearance beneath superscripts/subscripts.
- **S1b** *(done)* (`umol-io/src/svg.rs`) — **breaking (red→green)** `[dep: none]`
  - Implement shared-base mitered join for pairs of `WedgeKind::Solid` wedges meeting at the same
    `base` point (with `MAX_WEDGE_MITER` bevel clamp).
  - Compensate `WedgeKind::Hashed` bar half-lengths for `stroke-linecap="round"` (`BOND_WIDTH / 2`)
    and derive bar count from bond length and `WEDGE_HASH_SPACING` (`WEDGE_MIN_HASH_COUNT = 3`).
  - Update `test_render_wedge` and add `#[rstest]` cases for meeting solid wedges (acute
    norbornanol apex, 90° apex, ultra-acute bevel clamp, isolated solid wedge unchanged) and hashed
    wedges (tip/base visual width parity with solid wedges, unit/short/long/zero-length spacing).

### Stage S2 — ACS Document 1996 proportions and annotation calibration (`umol-io`, `umol-py`)

- **S2a** *(done)* (`umol-io/src/svg.rs`, `umol-io/src/depict.rs`, `umol-io/src/depict/reaction.rs`, `umol-py/src/depict.rs`, `umol-py/tests/test_depiction.py`) — **breaking (red→green)** `[dep: S0d, S1a, S1b]`
  - Update `svg.rs` constants to the ACS 1996 table in §2.7 (`3.0 pt` wedge base, `0.174` hash
    spacing, `0.42` `MAPPING_INDEX_TEXT_SIZE`, `SCRIPT_TEXT_SIZE = 0.52` for non-mapping aromatic
    annotations in `render_text`), update `reaction::MAP_INDEX_COMPONENT_OFFSET` to `0.40`, and
    update `SvgConfig::mapping_index_text_size` rustdoc in `depict.rs`.
  - Update unit/integration assertions in `svg.rs`, `reaction.rs`, `umol-py/src/depict.rs`, and
    `umol-py/tests/test_depiction.py`, keeping doc 230 reference-font coverage invariants green.

### Stage S3 — README asset refresh and verification gate

- **S3a** *(done)* (`docs/images/adenine.svg`, `discussion/264-iupac-acs-depiction-style-2026-12-03.md`, `discussion/000-status.md`) — **verification (green)** `[dep: S0a, S0b, S0c, S0d, S1a, S1b, S2a]`
  - Regenerate `docs/images/adenine.svg` from `README.md`'s exact snippet and visually verify
    rendered PNGs (`adenine`, `serine`, `pyranose`, `camphor`, `norbornanol`, `isotope_charged`,
    `ethane`, `methane`, `formaldehyde`, `methanol`, `trans`-2-butene, radical ions, `[18O-]C=O`,
    cyclopentadienyl anion, and a mapped reaction).
  - Run full verification gate (`cargo +nightly fmt --all -- --check`, `cargo test -p umol-io`
    default and `--features "depiction proptest"`,
    `cargo clippy --workspace --all-targets -- -D warnings`,
    `cargo test -p umol-py --features depiction --lib`, isolated wheel build +
    `pytest -q umol-py/tests/test_depiction.py`), then close out doc 264 and `discussion/000-status.md`.

### Critical path

`S0a → S0d → S2a → S3a` and `S0b → S1a → S2a → S3a` (`S0c` and `S1b` run independently and
converge before `S2a`/`S3a`).

## 4. Verification and closeout

All stages `S0a`–`S3a` landed on `fix/depict-style` with no public Rust or Python signature changes
(`SvgConfig::default().mapping_index_text_size` updated to `0.42`).

- **Visual check:** Regenerated `docs/images/adenine.svg` from `README.md`'s exact snippet and
  inspected PNG renders (`rsvg-convert -b white -w 420`) of `adenine`, `serine`, `pyranose`,
  `camphor`, `norbornanol`, `acetone`, `isotope_charged` (and stacked `Above` `¹⁵NH₂⁺`), `ethane`,
  `methane`, `formaldehyde`, `methanol`, `trans`-2-butene, radical ions (`2•`, `•+`, `(2•)+`),
  `[18O-]C=O`, cyclopentadienyl anion, and mapped reactions (`CCO → CC=O` and `C–O → N–C=O`).
- **Automated gate (2026-12-03):**
  - `cargo +nightly fmt --all -- --check`: pass
  - `cargo test -p umol-io --quiet`: 4198 lib + 16 integration passed
  - `cargo test -p umol-io --features "depiction proptest" --quiet`: 4602 lib + 27 depiction + 28
    proptest passed
  - `cargo clippy --workspace --all-targets -- -D warnings`: pass (0 warnings)
  - `cargo clippy -p umol-py --features depiction --all-targets -- -D warnings`: pass (0 warnings)
  - `cargo test -p umol-py --features depiction --lib --quiet` (Python 3.13.18): 1858 passed, 2
    ignored
  - Isolated wheel (`umol-py --features depiction`) + `pytest -q umol-py/tests/test_depiction.py`:
    70 passed
- **Note on future follow-up:** On mapped reactions where a right-aligned multi-character label
  (such as `HO`) extends into the bond's largest angular gap, `reaction::mapping_index_offset`
  places the mapping index from bond directions alone without label-extent awareness; improving
  label-aware mapping-index placement remains outside this document's scope.
