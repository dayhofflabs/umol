# 262 — IUPAC depiction rules and lowering plan

Status: Completed
Date: 2026-12-03
Relates: [220](220-readable-depiction-2026-09-02.md),
[225](225-depiction-problems-2026-09-09.md),
[228](228-svg-render-configuration-2026-09-15.md),
[230](230-label-mask-extents-2026-09-29.md),
[263](263-selective-hydrogen-transforms-2026-12-03.md),
[264](264-iupac-acs-depiction-style-2026-12-03.md),
[operations](../docs/development/operations.md)

## 1. Scope and provenance

This document catalogs all graphical representation rules from the two IUPAC structure-diagram
recommendations verified directly against the published *Pure and Applied Chemistry* PDFs, records
the offline ChemDraw probe evidence used where the standards leave concrete tie-breaking open, and
defines a staged implementation plan for `umol-io` depiction lowering and SVG rendering.

### Authoritative primary sources

| Tag | Citation | Local primary PDF |
| --- | --- | --- |
| **ST** | J. Brecher, *Graphical representation of stereochemical configuration (IUPAC Recommendations 2006)*, Pure Appl. Chem. **78**(10), 1897–1970 (2006), DOI `10.1351/pac200678101897` (`ST-0`–`ST-6`) | `materials/depiction/10.1351_pac200678101897.pdf` |
| **GR** | J. Brecher, *Graphical representation standards for chemical structure diagrams (IUPAC Recommendations 2008)*, Pure Appl. Chem. **80**(2), 277–410 (2008), DOI `10.1351/pac200880020277` (`GR-0`–`GR-13`, Tables I–III) | `materials/depiction/10.1351_pac200880020277.pdf` |

Every `ST-*` and `GR-*` identifier below appears verbatim in the published *Pure Appl. Chem.* PDFs.

### Non-normative empirical evidence

Offline reference exports from ChemDraw 26.1 (ACS Document 1996 style, `BondLength = 14.40 pt`) in
gitignored `scratch/chemdraw-probe/`:

- `chemdraw/` — 50 CDXML exports (37 base motifs covering wedges, directional labels, cumulenes,
  and double bonds, plus 13 `_enhanced` variants; uniform scaling across all 50 files).
- `chemdraw_sweeps/` — 6 multi-fragment CDXML sweeps totaling 178 achiral label probes across
  degree 1 (fine 1°–5° boundary angles, elements, isotopes, charges, radicals), degree 2 bent
  (`NH`, `NH₂⁺`, `¹³CH₂`), degree 3 trigonal/T-shaped, and isolated small species.
- `chemdraw_wedges/` — 2 SMILES-imported CDXML sheets totaling 24 stereochemical fragments across
  acyclic, simple ring, quaternary ring, fused ring, spiro, bridged bicyclic, and special
  heteroatom centers.

External comparisons are offline design evidence only, never runtime dependencies.

## 2. Catalog of IUPAC rules

Disposition tags used below:

- **In place** — already satisfied by current `umol-io` / CoordGen behavior.
- **Planned (`S#`)** — implemented in the staged plan in §5.
- **Layout backend** — owned by 2D coordinate generation (CoordGen), not depiction lowering.
- **Graph-IR / model** — chemical representation choice on `Molecule` (including explicit vs.
  implicit `H`), outside depiction lowering.
- **Deferred** — outside `umol-io`'s current depiction scope.

### 2.1 Brecher (2006) — Stereochemical Configuration (`ST-0`–`ST-6`, pp. 1897–1970)

#### `ST-0` Introduction (pp. 1899–1910)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `ST-0.1` | 1900–1902 | **Overview:** four acceptability tiers (*preferred*, *acceptable*, *not acceptable*, *wrong*) distinct from formal correctness/ambiguity. Angles are approximate within **±10°** (`"linear"` means `170°–190°`); `"adjacent"` and `"separated by"` refer to 2D cyclic angular order. | Guiding principle (`±10°` tolerance used in `S1a`, `S3a`, `S3b`) |
| `ST-0.2` | 1902–1904 | **Plain bonds:** nonstereogenic atoms use plain lines; maximize plain bonds on stereogenic atoms; draw simple and fused rings with plain ring bonds, restricting stereobonds to acyclic substituents except where no reasonable alternative exists (spiro fusion `ST-1.3.4`, or all acyclic neighbors are stereocenters `ST-0.5`). | In place & enforced (`S3a`, `S3b`) |
| `ST-0.3` | 1904–1906 | **Hashes, dashes, and wedges:** solid wedges project up (nearer viewer) and hashed wedges project down (farther from viewer), **both** with narrow end at the stereogenic center and wide end at the ligand. Reject unwedged bold bonds for stereocenters, dashed lines (reserved for partial/H-bonds), and mixed hashed-bond styles. | In place (`WedgeItem` narrow `tip`, wide `base`) |
| `ST-0.4` | 1907–1908 | **Wavy bonds:** constant-amplitude wavy bonds denote unknown configuration (prefer plain bonds unless emphasizing unknown stereo or inside perspective diagrams/adjacent double bonds `ST-4.4`). | Deferred (`umol-io` omits nonliteral/undetermined stereo per doc 220) |
| `ST-0.5` | 1908–1909 | **Stereobonds between stereocenters:** avoid placing a stereobond directly between two stereocenters whenever any alternative exists. When unavoidable (e.g., center surrounded by four stereocenters), prefer **solid** wedges over hashed wedges (hashed bonds between stereocenters are always ambiguous) and minimize the count of stereobonds. | In place & strengthened (`S3a`, `S3b`) |
| `ST-0.6` | 1909 | **Asterisks:** avoid asterisks to mark stereocenters (confusable with isotopes, radicals, or excited states). | In place (never emitted) |
| `ST-0.7` | 1909–1910 | **CIP stereodescriptors:** `(R)`/`(S)`/`(E)`/`(Z)` text may supplement graphical stereobonds but never replace them. | Deferred |
| `ST-0.8` | 1910 | **Mixtures of diastereoisomers:** no consensus graphical shorthand; depict separate diagrams with explanatory text (`ST-6.3`). | Deferred |

#### `ST-1` Tetrahedral Configurations (pp. 1910–1936)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `ST-1.1` | 1910–1919 | **Tetrahedral configurations depicted with four explicit bonds:** exhaustive 20-case taxonomy (`ST-1.1.1`–`ST-1.1.20`); graphically larger horizontal substituent on the right where choices tie. | Planned (`S3b`) |
| `ST-1.1.1` | 1911 | *Preferred:* 2 adjacent plain bonds (`< 180°`, ideally `120°`) + 1 solid wedge + 1 hashed wedge (separated by `<` plain angle, ideally `60°`, collinear bisectors preferred). Preferred when ≥ 2 acyclic substituents have similar graphical size, at geminal ring vertices, and at spiro fusions. | Planned (`S3b`) |
| `ST-1.1.2` | 1911–1912 | *Preferred / acceptable:* 3 plain bonds (every adjacent pair `< 180°`, ideally `120°`) + 1 wedged bond on a graphically small substituent. Preferred in fused/bridged rings or when one acyclic substituent is graphically much larger than the others. | Planned (`S3b`) |
| `ST-1.1.3` | 1913 | *Acceptable, not preferred:* 2 bonds of the same wedged type + 1 of the opposite wedged type + 1 plain (or opposite), separated by `90°` with alternating bond types. | Not emitted (`ST-1.1.1` / `ST-1.1.2` cover all layouts) |
| `ST-1.1.4` | 1913–1914 | *Restricted:* 3 plain bonds with one adjacent pair `≥ 180°` + 1 wedged bond inside that largest space. Preferred only when all three plain bonds belong to the same small fused ring system; **must not be used when all four substituents are acyclic**. | Planned (`S3b`: avoided via `ST-1.1.1` 2-wedge selection; last-resort fallback only) |
| `ST-1.1.5`–`ST-1.1.8` | 1914–1915 | *Avoid (not acceptable):* formally unambiguous 3-wedge or non-90° alternating arrangements; rejected for over-abundance of stereobonds or reader confusion. | Never emitted |
| `ST-1.1.9`–`ST-1.1.11` | 1915–1917 | *Never use:* formally ambiguous 3-identical-wedge (`≥ 180°`), non-adjacent plain (`≠ 180°`) + opposing wedges, or adjacent 2-same-wedge + 2-plain arrangements. | Never emitted |
| `ST-1.1.12`–`ST-1.1.20` | 1917–1919 | *Not acceptable for tetrahedral:* arrangements denoting square planar (`ST-2.6`), square pyramidal (`ST-2.7`/`ST-2.10`), or see-saw (`ST-2.8`) configurations. | Never emitted |
| `ST-1.2` | 1919–1925 | **Tetrahedral configurations depicted with three explicit bonds** (implicit `H` or lone pair): exhaustive 12-case taxonomy (`ST-1.2.1`–`ST-1.2.12`). `H` may be omitted when unambiguous (wide-end neighbor has ≤ 2 heavy neighbors including the wedge, or is nonstereogenic), and must not be omitted if the wedged neighbor is itself asymmetric (`ST-0.5`). | Planned (`S3a`); selective explicit `H` belongs to `Graph-IR / model` |
| `ST-1.2.1` | 1920 | *Preferred:* 2 plain bonds separated by `< 180°` (ideally `120°`) + 1 wedged bond opposing the A–B angle (bisecting preferred) on a graphically small substituent. | Planned (`S3a`) |
| `ST-1.2.2` | 1921 | *Acceptable, not preferred:* 1 plain + 1 solid + 1 hashed (`≥ 180°` between plain and an adjacent wedge). | Not needed (single wedge preferred) |
| `ST-1.2.3` | 1921–1922 | *Not acceptable generally; **preferred when C is a bridgehead bond of a bridged ring system***: 2 plain bonds (`< 180°`) + 1 wedged bond inside the smaller space between them. Not acceptable at re-entrant non-perspective ring angles (`ST-1.4`). | Planned (`S3a`: admitted for bridged-ring bridge bonds) |
| `ST-1.2.4` | 1922 | *Discouraged:* 2 plain bonds + 1 wedged bond separated by `≥ 180°` from an adjacent plain bond. | Planned (`S3a`: penalized below `ST-1.2.1`; fallback only) |
| `ST-1.2.5`–`ST-1.2.7` | 1923 | *Avoid:* formally unambiguous 2-wedge/3-wedge 3-bond arrangements (over-abundance of stereobonds). | Never emitted |
| `ST-1.2.8`–`ST-1.2.9` | 1924 | *Never use:* formally ambiguous 3-wedge arrangements. | Never emitted |
| `ST-1.2.10`–`ST-1.2.12` | 1924–1925 | *Not acceptable for tetrahedral:* denote trigonal planar (`ST-1.2.10`–`ST-1.2.11`) or T-shaped (`ST-1.2.12`, 2 plain bonds at `180°` + 1 wedged bond). | Never emitted (`ST-1.2.12` penalized in `S3a`) |
| `ST-1.3.1` | 1925 | **Stereogenic centers with two bonds in a ring:** 1 exocyclic substituent → 1 wedge bisecting outer angle (implicit `H`); 2 simple exocyclic substituents → 1 solid + 1 hashed (`~60°`); 1 complex + 1 simple exocyclic substituent → plain bond to complex group, 1 wedge to simple substituent. | Planned (`S3a`, `S3b`) |
| `ST-1.3.2` | 1926 | **Stereogenic centers at ring fusion atoms:** wedge the exocyclic substituent (making an implicit `H` explicit if needed; vertical orientation preferred on vertical fusion bonds as in steroids). | Planned (`S3a` prefers explicit `H`/exocyclic substituent, falls back to non-fusion ring bond when `H` is implicit); selective explicit `H` is `Graph-IR / model` |
| `ST-1.3.3` | 1926–1927 | **Stereogenic centers at bridgehead atoms:** when the bridge contains fewer atoms than any other path between bridgeheads (e.g., bicyclo[2.2.1]heptane / norbornane / camphor), wedge the **bridging bonds** and draw bridgehead substituents as **plain bonds** (never opposite wedge on substituent; avoid wedging substituent instead of bridge). | Planned (`S3a`, `S3b`) |
| `ST-1.3.4` | 1927–1928 | **Stereogenic centers at spiro fusion atoms:** 2 plain bonds on one ring + 1 solid & 1 hashed wedge on the other ring. Prefer wedging the **smaller ring** when sizes differ, the distorted ring when sizes are equal, and the **non-fused ring** when the spiro atom also participates in a regular ring fusion; use another style if adjacent to another stereocenter (`ST-0.5`). | Planned (`S3b`) |
| `ST-1.4` | 1928–1929 | **Tetrahedral centers at re-entrant atoms:** avoid stereobonds at inward-pointing (re-entrant) ring vertices (especially epoxides and macrocycles ≥ 9). | Layout backend + `S3a` angle scoring |
| `ST-1.5` | 1930 | **Tetrahedral stereocenters including higher-order bonds:** place wedges only on single-bonded ligands (sulfoximides, phosphates, etc.); avoid wedged/hashed double bonds. | In place (`order == 1` filter) |
| `ST-1.6` | 1930–1931 | **Systems with an even number of consecutive double bonds (allenes / axial chirality):** wedges on one end only (preferring explicit `H`). | Deferred (axial stereo out of scope) |
| `ST-1.7` | 1931–1932 | **Hindered biaryls:** solid/hashed perspective wedges on aryl ring bonds adjacent to the hindered single bond. | Deferred |
| `ST-1.8` | 1933–1934 | **Fischer projections:** vertical bonds receding, horizontal projecting; restricted to carbohydrates and avoided for machine interpretation. | Deferred |
| `ST-1.9` | 1934–1935 | **Haworth projections:** perspective carbohydrate rings; avoid for general/machine use. | Deferred |
| `ST-1.10` | 1935 | **Mills depictions:** flat ring polygons with standard in-plane wedges/hashes (and explicit `H` where present). | Supported (`S3a`, `S3b`) |
| `ST-1.11` | 1936 | **H-Dot/H-Dash/H-Circle:** legacy ring-fusion `H` markers; strongly deprecated. | In place (never emitted) |

#### `ST-2`–`ST-6` Non-Tetrahedral, Perspective, Double-Bond, Other, and Mixture Configurations (pp. 1936–1969)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `ST-2.1`–`ST-2.13` | 1936–1952 | **Configurations at non-tetrahedral atoms:** `2.1` Linear (`L-2`), `2.2` Angular (`A-2`), `2.3` T-shaped (`TS-3`), `2.4` Trigonal planar (`TP-3`), `2.5` Trigonal pyramidal (`TPY-3`), `2.6` Square planar (`SP-4`), `2.7` Square pyramidal 4-ligand (`SPY-4`), `2.8` See-saw (`SS-4`), `2.9` Trigonal bipyramidal (`TBPY-5`), `2.10` Square pyramidal 5-ligand (`SPY-5`), `2.11` Octahedral (`OC-6`), `2.12` Trigonal prismatic (`TPR-6`), `2.13` Higher coordination numbers. | Deferred (`ST-2.5` pyramidal centers modeled as tetrahedral + lone pair are handled by `S3a`) |
| `ST-3.1`–`ST-3.3` | 1953–1957 | **Use of perspective to indicate configuration:** restrictions on perspective drawings (`ST-3.1`), plain bonds conveying absolute configuration in perspective drawings (`ST-3.2`), and solid/bold (never hashed) bonds emphasizing foreground perspective (`ST-3.3`). | Layout backend / Deferred |
| `ST-4.1` | 1957–1958 | **Positioning of substituents on double bonds:** plain bonds at `~120°`, cis/trans sides explicit; two substituents on the same acyclic double-bond atom must never lie on the same side. | In place (CoordGen + `verify::check_cis_trans`) |
| `ST-4.2` | 1958 | **Other systems with an odd number of consecutive double bonds:** coplanar terminal substituents conveying *E*/*Z*. | Deferred (cumulene stereo out of scope; `=C=` label covered by `S1a`) |
| `ST-4.3` | 1958–1959 | **Double bonds in rings:** small rings (≤ 6) expected *cis*; large rings (≥ 9) drawn non-convex with intended *cis*/*trans* geometry explicit. | Layout backend + `verify::verify_molecule_layout` |
| `ST-4.4` | 1959–1961 | **Double bonds of unspecified configuration:** linear 180° bond (when 1 sub per end) or wavy substituent bond (never joining another stereocenter); crossed double bond not acceptable for general use. | Deferred (`umol-io` omits undetermined stereo) |
| `ST-4.5` | 1961 | **Double bonds with implicit bonds to substituents:** prefer explicit bonds to avoid accidental cis/trans implication. | In place |
| `ST-5.1`–`ST-5.4` | 1961–1963 | **Other configurations:** `5.1` Planar chirality, `5.2` Helicenes, `5.3` Möbius bands, `5.4` Molecular propellers. | Deferred |
| `ST-6.1`–`ST-6.5` | 1963–1969 | **Enantiomers: mixtures and unknown absolute configurations:** `6.1` Representation goals (8 distinct states), `6.2` Absence of indicators indicates configuration as drawn, `6.3` Mixtures represented with explanatory text (`"and"` / `"and enantiomer"`, never `"+"`), `6.4` Racemic and known-ratio mixtures, `6.5` Avoid `"racemate"`/`"rac"` and `"relative"`/`"rel"` as structural labels. | Deferred (enhanced stereo out of scope; `ST-6.2` satisfied for definite depictions) |

---

### 2.2 Brecher (2008) — Chemical Structure Diagrams (`GR-0`–`GR-13`, pp. 277–410)

#### `GR-0` Introduction (pp. 280–288)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `GR-0.1` | 281–282 | **Overview:** four acceptability tiers (*preferred*, *acceptable*, *not acceptable*, *wrong*); consistency and context disambiguate strokes and text. | Guiding principle |
| `GR-0.2` | 282–283 | **Presentation media:** print vs. screen sizing; diagrams intended for computer processing require unambiguous explicit styles (`SOFTWARE CAUTION` notes). | Guiding principle |
| `GR-0.3` | 283–284 | **Text:** plain roman sans-serif or serif font used consistently throughout a diagram (no mixed fonts/styles, no `< 5 pt`). | In place (`font-family="sans-serif"`, fixed sizes in `svg.rs`) |
| `GR-0.4` | 284–285 | **Lines:** uniform stroke width close to accompanying text stroke width; avoid `< 0.5 pt`. | In place (`svg.rs`) |
| `GR-0.5` | 285 | **Colors:** single monochrome color (`black` / `currentColor`) by default; avoid red/green contrast and non-standard element coloring. | In place (`currentColor`) |
| `GR-0.6` | 285–288 | **Size of diagrams:** resize uniformly (bonds and text together); rotate around single bonds or abbreviate before shrinking labels to illegibility. | In place (scalable SVG `viewBox`) |

#### `GR-1` Bonds (pp. 288–298)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `GR-1.1` | 289 | **Bond lengths:** single consistent bond length (`≥ 2×` atom-label height where possible; exceptions in bridged/congested systems). | In place (normalized to `1.0` bond-length unit; see §4 on text-height ratio) |
| `GR-1.2` | 289 | **Bond widths:** unbroken lines roughly matching label stroke width (`0.25×` to `4×`). | In place (`svg.rs`) |
| `GR-1.3` | 289 | **Bond patterns:** hashed/dashed/wavy bonds with uniform spacing (`2–4×` line width) and at least 3 visible segments. | In place (`WEDGE_HASH_COUNT = 8`, dashed contour) |
| `GR-1.4` | 290 | **Terminal single bonds:** unlabeled terminal single bonds denote methyl; avoid short terminal bonds (confusable with minus signs). | In place |
| `GR-1.5` | 290–291 | **Bonds with bends:** restricted to Haworth/Fischer carbohydrate linkages (smooth curves) and cyclic-peptide closures; avoid sharp bends. | In place (straight segments only) |
| `GR-1.6` | 292 | **Multiple bonds:** parallel segments in close proximity (`≤ 33%` of bond length); linear `180°` alignment for triple bonds and cumulenes (`=C=`), centered parallel lines on cumulenes. | In place (`BOND_GAP = 0.12`) + Planned (`S2a` centered cumulenes) |
| `GR-1.7` | 292–294 | **Coordination bonds:** `1.7.1` Single-atom coordination (plain single bonds, explicit `H`, avoid dative arrows/zwitterions), `1.7.2` Contiguous-atom π-coordination (curves for resonance-equivalent systems, plain bond to system). | Deferred (dative bonds omitted per doc 220) |
| `GR-1.8` | 295 | **Partial bonds:** dotted lines (`≥ 3` dots; dashed fallback) for hydrogen bonds and partial bond orders. | Deferred (noncovalent bonds omitted per doc 220) |
| `GR-1.9` | 295 | **Multi-center bonds:** depict with regular pairwise bonds (never curves). | Deferred (multicenter bonds omitted per doc 220) |
| `GR-1.10` | 296–298 | **Sidedness of double bonds:** three orientations (offset left, offset right, centered). On offset bonds, one segment lies on the bond axis and the offset segment is shortened so its endpoints fall on the **angle bisector** between the double bond and each adjoining cis-side bond; **do not shorten** an unsubstituted end or an end whose only substituent is *trans* to the offset segment. Centered bonds extend cleanly to meet adjacent bonds. | Planned (`S0d`, `S2a`) |
| `GR-1.10.1` | 297 | *Double bonds with asymmetric substitution:* offset toward the side with more substituents (including single-ring endocyclic double bonds and *cis* alkenes). | Planned (`S2a`) |
| `GR-1.10.2` | 297 | *Double bonds with two substituents on one end, and no substituents on the other:* acyclic terminal double bonds (carbonyls `=O`, terminal `=CH₂`, imines `=NH`) are drawn **centered**. | Planned (`S2a`) |
| `GR-1.10.3` | 297–298 | *trans-Double bonds with one substituent on each end:* endocyclic *trans* double bonds offset toward the ring interior; acyclic *trans* direction is not prescribed (see §3.3 for symmetry-preserving choice). | Planned (`S2a`) |
| `GR-1.10.4` | 298 | *Double bonds with four substituents:* ring double bonds offset toward the ring center; **fusion double bonds** between two rings offset toward whichever ring has the **greatest number of other double bonds**, with an explicit preference for **6-membered rings** (e.g., alternating single/double benzene rings); acyclic tetrasubstituted bonds may offset either way or stay centered when one end's substituents are identical/symmetric. | Planned (`S2a`) |

#### `GR-2` Atom Labels and Other Chemically Significant Text (pp. 299–327)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `GR-2.1.1` | 299–300 | **Hydrogen atoms:** implicit `H` attached to labeled atoms written as `H` (with numeric subscript for `> 1`) immediately after the element (or before it when attached on the left end of a bond); labeled atoms without `H` imply zero attached hydrogens; explicit `H` atoms at end of explicit bonds are acceptable where needed. | Planned (`S0b`, `S0c`, `S1b`) |
| `GR-2.1.2` | 300–302 | **Labeling of carbon atoms:** omit `C` at ordinary bent vertices; **explicitly label** isolated carbons (no bonds), **any carbon with two identical collinear bonds** (cumulenes `=C=` and `180°` collinear `C–C–C` single bonds; dot allowed only for `C=C=C`, never with heteroatoms; never show `=C=` by putting double bonds on opposite sides), and two-atom single-bond molecules (`CC`, `C=C`, `C#C`) so they do not read as stray lines (see §4 regarding current `skeleton_carbon` test). | Planned (`S1a`: isolated, decorated, and collinear identical-bond carbons) |
| `GR-2.1.3` | 302–303 | **Isotopes:** left-superscripted total mass number immediately before the element symbol (`¹³CH₃`, `H₃¹³C–`, `¹⁵NH₃⁺`, `⁺H₃¹⁵N–`). Optional `D`/`T` shorthand avoided when mixed with other isotopes (`umol-io` keeps mass numbers). | In place (`Left`) + Planned (`S0c` right/vertical placement) |
| `GR-2.1.4` | 304 | **Oxidation numbers:** superscripted Roman numeral / `0` immediately after element; omit when explicit bonding specifies state. | Deferred (not a graph-IR atom field) |
| `GR-2.1.5` | 304–305 | **Positioning of atom labels:** bonds point directly at the attachment element symbol without touching characters; single-character labels center on the character; multi-character labels anchor on the bonded element (first letter left-to-right, last letter right-to-left, or whole symbol when symmetric) at the geometric vertex so visible bonds terminate cleanly at the element. | Planned (`S0c`: element-centered anchoring + asymmetric `svg::atom_label_box`) |
| `GR-2.1.6` | 305–306 | **Orientation of atom labels:** if a multi-character label has bonds to its right and none to its left, reverse group order so subsequent symbols extend left of the anchored attachment atom while keeping repeat counts attached to the right of their own symbol (`HO–`, `H₂N–`, `H₃¹³C–`, `H₃Si–`). | Planned (`S0c`, `S1b`) |
| `GR-2.1.7` | 306–308 | **Multi-line atom labels:** labels with bonds on both left and right (degree 2 vertical, or degree 3 with a vertical bond) may stack `H` vertically `Above` or `Below` the anchored attachment atom into the open half-plane; keep isotopes, counts, charges, and radicals with their associated element symbol; **multi-line labels on `< 2` bonds are not acceptable**; prefer single-line when overlap is equal. | Planned (`S0c`, `S1b`) |
| `GR-2.2` | 308–313 | **Structural abbreviations:** `2.2.1` Three-letter amino acid abbreviations, `2.2.2` Single-letter abbreviations (and Table II nicknames, Table GR-2.2 element-symbol clashes). | Deferred (per-atom `AtomLabel` model only) |
| `GR-2.3` | 313–326 | **Atom labels representing more than one non-hydrogen atom:** `2.3.1`–`2.3.9` contracted multiatom formulas, branching, ordering, and Table III contracted labels. | Deferred |
| `GR-2.4` | 326–327 | **Formulas:** standalone molecular formula typography. | Deferred |

#### `GR-3`–`GR-13` Orientation, Substituents, Charges, Delocalization, and Extended Conventions (pp. 327–408)

| Rule | Page | Standard title & verbatim rule summary | Disposition |
| --- | --- | --- | --- |
| `GR-3.1`–`GR-3.6` | 327–350 | **Orientation of structures:** `3.1` General (`3.1.1` horizontal, `3.1.2` principal groups right, `3.1.3` rings bottom-left), `3.2` Chains (`3.2.1` horizontal, `3.2.2` branching double bonds upwards), `3.3` Depiction of rings (`3.3.1` ≤ 8 regular polygons, `3.3.2` ≥ 9 non-convex, `3.3.3` fused, `3.3.4` bridged), `3.4` Orientation of rings (`3.4.1`–`3.4.3`), `3.5` Positioning of double bonds in rings (`3.5.1`–`3.5.2`), `3.6` Standard orientations (steroids, etc.). | Layout backend (CoordGen) / Graph-IR (`GR-3.5` Kekulé localization) |
| `GR-4.1`–`GR-4.3` | 350–371 | **Positioning of substituents:** `4.1` Bond angles at chain atoms (`4.1.1`–`4.1.6`), `4.2` Bond angles from rings (`4.2.1`–`4.2.7`), `4.3` Overlap avoidance (`4.3.1`–`4.3.9`). | Layout backend (CoordGen) |
| `GR-5.1` | 372–374 | **Charges associated with specific atoms:** superscript `+` / proper minus/en-dash `−` (magnitude before sign for `|q| > 1`); placed after hydrogen symbols in normal labels, and **reversed when the label is reversed** (`⁻O–`, `⁺H₃N–`, `⁺H₃¹⁵N–`). Never place charge inside the middle of a label. | In place (`Left`) + Planned (`S0c` reversed placement) |
| `GR-5.2` | 375 | **Lone pairs:** paired dots parallel to closest label side (never solid bars); Lewis structures discouraged outside education. | Deferred |
| `GR-5.3` | 375–376 | **Unpaired electrons associated with specific atoms:** superscript bullet `•` after element/hydrogens; for `> 1` unpaired electrons use numeric multiplier (`2•`) or well-separated dots—never two adjacent dots (`••` implies a lone pair per `GR-5.2`). | In place (single `•`) + `S0c` reversed placement; see §4 on `••` vs. `2•` |
| `GR-5.4` | 376–377 | **Delocalized charges and unpaired electrons:** centered inside delocalized system or outside top-right corner bracket. | In place (`molecule::aromatic_annotation`) |
| `GR-5.5` | 377 | **Radical ions:** charge symbol immediately following dot (`•+`, `(2•)+` for monocharged polyradicals). | See §4 on `+••` vs. `•+` / `(2•)+` |
| `GR-5.6`–`GR-5.7` | 377–379 | **Partial charges** (`δ+`/`δ−`, `GR-5.6`) and **Polyatomic ions** (square brackets / top-right corner, `GR-5.7`). | Deferred |
| `GR-6.1`–`GR-6.5` | 379–382 | **Aromatic rings and other types of electron delocalization:** `6.1` Uniform curve distance (`1×` bond width to `2×` double-bond gap), `6.2` Solid curve preferred, `6.3`–`6.5` Curves represent delocalization only; prefer alternating single/double bonds unless highlighting delocalization or when localized form is inadequate; avoid curves in adjacent fused rings. | In place (`umol-io` draws explicit `AromaticSystem` as dashed contour per doc 220; Kekulized rings use `S2a`) |
| `GR-7.1`–`GR-7.3` | 382–386 | **Salts and related forms:** `7.1` Space (not bond) between ions, `7.2` Component positioning, `7.3` Unspecified / bracketed salts and repeat counts. | Graph-IR / Layout backend |
| `GR-8.1`–`GR-8.3` | 387–391 | **Double bonds, dative bonds, and charge-separated forms:** `8.1` Nitrogen (charge-separated nitro/amine oxides), `8.2` Phosphates/Group 15, `8.3` Sulfoxides/sulfones/Group 16. | Graph-IR / model (`umol-io` depicts stored bonds faithfully) |
| `GR-9.1`–`GR-9.5` | 391–399 | **Variable attachment points and substituents:** `9.1`–`9.5` Markush / R-groups / variable chains and rings. | Deferred |
| `GR-10` | 399 | **Tautomers:** preferred single tautomeric form. | Graph-IR / model |
| `GR-11.1`–`GR-11.3` | 399–400 | **Annotations:** `11.1` Atom-based (`11.1.1` Asterisks), `11.2` Bond-based, `11.3` Structure-based. | In place (`reaction::index_items` for atom-map indices; others deferred) |
| `GR-12.1`–`GR-12.3` | 400–401 | **Pseudobonds:** `12.1` Biological macromolecules, `12.2` Coordination polyhedra, `12.3` Connectors. | Deferred |
| `GR-13.1`–`GR-13.5` | 402–404 | **Linear drawing style:** horizontal/vertical condensed chain diagrams (`not acceptable for general usage`). | Deferred |
| `Tables I–III` | 405–408 | **Tables:** `I` Sample publication drawing styles (all preferred despite numeric variation), `II` Structural abbreviations, `III` Common contracted atom labels. | Reference (`Table I` confirms legibility over fixed numbers; `II–III` deferred) |

## 3. Settled `umol-io` design decisions

These decisions turn the in-scope IUPAC rules and ChemDraw probe evidence into concrete contracts
for `umol-io`.

### 3.1 Directional, attachment-anchored atom labels (`GR-2.1.1`, `GR-2.1.3`, `GR-2.1.5`–`GR-2.1.7`, `GR-5.1`, `GR-5.3`)

- **Scene representation (`pub(crate)`):**
  - Replace `AtomLabel`'s pre-merged `base: String` with structured chemical parts:
    - `element: String`
    - `isotope: Option<String>`
    - `hydrogen_count: u64` (`0` = no `H`, `1` = `H`, `n > 1` = `H` + subscript `n`)
    - `charge_and_unpaired: Option<String>`
  - Add `LabelAlignment { Left, Right, Above, Below }` on `AtomItem`.
- **Orientation selection (`molecule::atom_label_alignment`):**
  - Compute `open = complementary_direction_2d(neighbor_directions)` with vertical dead-zone and
    symmetry-cancellation threshold `LABEL_VERTICAL_EPSILON = 0.05` (`~2.9°`, handling 4-decimal
    coordinate rounding on symmetric degree-3 centers and matching the `sweep_deg1_oh` empirical
    boundary: `85°` → `Right`, `89°–91°` → `Left`, `269°–271°` → `Left`, `275°` → `Right`, and
    `168/168` bonded ChemDraw probes):
    - **Isolated (`degree == 0`):** `Right` for neutral, unadorned, non-isotopic group 16–17
      hydrides (`O`, `S`, `Se`, `Te`, `F`, `Cl`, `Br`, `I` with `hydrogen_count > 0`, yielding
      `H₂O`, `H₂S`, `HCl`, `HF` per `GR-2.1.1`); `Left` otherwise (keeping doc 220's isolated
      neutral carbon as `C`).
    - **Bonded (`degree >= 1`):**
      - `open.x < -LABEL_VERTICAL_EPSILON` → `Right` (`GR-2.1.6`).
      - `degree == 2 && open.x.abs() <= LABEL_VERTICAL_EPSILON && hydrogen_count > 0`
        (`GR-2.1.7`): `open.y > LABEL_VERTICAL_EPSILON` → `Above`;
        `open.y < -LABEL_VERTICAL_EPSILON` → `Below`; otherwise `Left`.
      - Otherwise → `Left`.
      - Multi-line labels are never emitted for `degree < 2` (`GR-2.1.7`).
- **Group ordering & element anchoring (`svg::render_atom`, `svg::atom_label_box`):**
  - The horizontal center of `element` stays anchored on `atom.position.x` (`GR-2.1.5`), so
    single-element labels (`O`, `Cl`, `F`, `Mg`) keep their exact doc 230 widths and centers while
    multiatom labels anchor bonds directly on the heavy element.
  - Horizontal group order (`GR-2.1.6`, `GR-5.1`):
    - `Left`: `[isotope^] [element] [H [_count]] [charge_and_unpaired^]`
    - `Right`: `[charge_and_unpaired^] [H [_count]] [isotope^] [element]` (reproducing `HO–`,
      `H₂N–`, `⁻O–`, `⁺H₃N–`, `H₃¹³C–`, `⁺H₃¹⁵N–`, `•H₂C–`, `⁻H₃B–`, `H₃Si–`).
  - Vertical stacking (`Above` / `Below`, only when `hydrogen_count > 0`, `GR-2.1.7`):
    - Primary row anchored at `atom.position`: `[isotope^] [element] [charge_and_unpaired^]`.
    - Secondary row centered horizontally over/under `element`: `[H [_count]]`.
  - `svg::atom_label_box` computes exact asymmetric left/right/top/bottom extents around
    `atom.position` using the existing per-character advance table, preserving doc 230's
    DejaVu Sans / Liberation Sans clearance while stopping masks tight on the bond side.

### 3.2 Carbon visibility (`GR-2.1.2`)

- `molecule::atom_label` continues to display isolated carbons (`C`) and decorated carbons
  (isotope, charge, or unpaired electrons).
- In addition, any degree-2 carbon whose two incident bonds have the **same literal bond order**
  and are either both double bonds (`=C=` cumulenes, unconditionally) or collinear within
  `ST-0.1`'s `±10°` tolerance (`angle ≥ 170°`, catching collinear `C–C–C` single-bond layouts)
  displays `C` (plus any implicit `H`/decorations).
- Degree-2 carbons with unequal bond orders (alkyne `1 + 3` at `180°`, terminal `=C` with `1 + 2`)
  remain unlabeled, matching all `8/8` ChemDraw cumulene/alkyne probes.

### 3.3 Double-bond alignment and shortening (`GR-1.6`, `GR-1.10`, `GR-1.10.1`–`GR-1.10.4`)

- **Scene representation (`pub(crate)`):**
  - Add `DoubleBondSide { Left, Right }` (relative to directed segment `start -> end` via
    `Segment2D::unit_left_normal()`) and
    `DoubleBondAlignment { Centered, Offset { side: DoubleBondSide, trim_start: f64, trim_end: f64 } }`
    on `BondItem` (where `trim_start` / `trim_end` are unitless cotangent half-angle miter factors
    `>= 0.0`, `0.0` when unshortened, multiplied by `BOND_GAP` and clamped in `svg::render_bond`,
    implementing `GR-1.10`'s exact angle-bisector shortening without coupling `depict` to SVG
    stroke dimensions).
- **Placement selection (`molecule::double_bond_alignment`):**
  - `Centered` when `line_count != 2`, when either endpoint has another literal double bond
    (cumulene, `GR-1.6`), or when one endpoint has degree 1 and the other has degree ≠ 2 (`=O` in
    ketones/acids, exocyclic `=CH₂`, unsubstituted `C=C`, `GR-1.10.2`; monosubstituted terminal
    alkenes `R–CH=CH₂` follow `GR-1.10.1` and leave the unsubstituted degree-1 end unshortened per
    `GR-1.10`).
  - **Endocyclic double bonds (`GR-1.10.1`, `GR-1.10.3`, `GR-1.10.4`):** compute `RingSet` once via
    `Molecule::rings(RingModel::default(), RingConfig::default())`. Among rings containing the bond
    with non-degenerate 2D orientation (`polygon::signed_area`), rank by `GR-1.10.4`:
    1. Greatest count of other literal double bonds in the ring (descending).
    2. 6-membered ring preference (`size == 6` ahead of other sizes).
    3. Smallest ring size (ascending), then smallest absolute polygon area.
    Offset toward the chosen ring's interior side.
  - **Acyclic internal double bonds (`GR-1.10.1`, `GR-1.10.3`, `GR-1.10.4`):** classify other
    incident bonds at both endpoints as strictly `Left` or strictly `Right` via `orientation_2d`.
    If one side has strictly more incident bonds (`GR-1.10.1`), emit `Offset` toward that side. If
    both sides balance (symmetric *trans* or tetrasubstituted acyclic alkenes), emit `Centered` to
    preserve 180° rotation, reflection, and relabeling invariance.
  - **Endpoint shortening (`GR-1.10`):** at each endpoint of an `Offset` double bond, inspect
    incident bonds strictly on `side`; if one exists, set the trim factor to `1.0 / tan(theta / 2)`
    for the tightest interior angle `theta` on `side` (placing the inner-line endpoint on the angle
    bisector). If an endpoint is unsubstituted or has only *trans*-side substituents, set its trim
    factor to `0.0` (unshortened, per `GR-1.10` p. 296).
- **SVG rendering (`svg::render_bond`):**
  - `Centered`: unchanged (`±BOND_GAP / 2`, full length).
  - `Offset { side, trim_start, trim_end }`: primary line stays on `(start, end)`; secondary line
    shifts by `+BOND_GAP` (`Left`) or `-BOND_GAP` (`Right`) along `unit_left_normal` and shortens
    each end by `(trim * BOND_GAP).min(max_trim)` so short bonds never invert.

### 3.4 Tetrahedral wedge selection (`ST-0.1`–`ST-0.5`, `ST-1.1`–`ST-1.5`)

- Every emitted wedge replaces its localized single bond (`ST-1.5`), carries narrow `tip` at the
  stereocenter and wide `base` at the ligand (`ST-0.3`), and independently satisfies
  `wedge_coset == Some(coset)` (preserving `table_ir::raise` multi-wedge round-trip parity).
- **Candidate priority for single-bond neighbors (lowest tuple wins):**
  1. `is_stereo_neighbor` (`false` < `true`, `ST-0.5`); when unavoidable (`true`), prefer `Solid`
     over `Hashed` (`ST-0.5` p. 1909).
  2. **Topological role (`ST-0.2`, `ST-1.3.1`–`ST-1.3.4`, doc 225 §2):**
     - `0`: bridged-ring shortest-bridge bond at a bridgehead (`ST-1.3.3`: bond shared by a
       `RingRelation::Bridged` ring pair where the bridge path is shorter than alternative paths
       between the bridgeheads, e.g., norbornane/camphor 1-carbon bridge — beats even an angular
       methyl on the bridgehead per `ST-1.3.3`!).
     - `1`: non-ring explicit `H` (`degree == 1`, `Element::H`).
     - `2`: non-ring terminal heteroatom (`degree == 1`, `element != C`).
     - `3`: non-ring terminal carbon (`degree == 1`, `Element::C`).
     - `4`: non-ring non-terminal substituent (`!bond_in_ring`), sub-ranked by smaller neighbor
       degree / branch size so substituents beat main-chain backbone bonds (`ST-1.3.1` complex
       substituent rule).
     - `5`: non-fusion ring bond (`bond_ring_count == 1`).
     - `6`: fusion ring bond (`bond_ring_count >= 2`, shared by `RingRelation::Fused` rings).
  3. **Canonical relabeling-invariant tie-breaker:** neighbor atomic number, neighbor degree,
     angular symmetry score, and only as final fallback `bond.id()`.
- **3 explicit ligands (`ST-1.2`):**
  - Prefer `ST-1.2.1` candidates (remaining two plain bonds separated by `< 170°` and wedged bond
    opposing that angle) over `ST-1.2.4` / `ST-1.2.12` (`≥ 170°` collinear plain bonds), while
    explicitly admitting `ST-1.2.3` for bridged-ring bridgehead bonds (role `0`).
  - Emits one wedge per 3-bond stereocenter.
- **4 explicit ligands (`ST-1.1`, `ST-1.3.1`, `ST-1.3.4`):**
  - **Use 2 opposing wedges (`ST-1.1.1`)** — 1 `Solid` + 1 `Hashed` on an adjacent angular pair
    whose two remaining plain bonds are separated by `< 170°` — when:
    - the center is a ring vertex with 2 ring bonds (`< 170°` apart) and 2 simple exocyclic
      single bonds (`ST-1.3.1`, e.g., `C[C@]1(O)CCCCO1`), OR
    - the center is a spiro fusion atom (`ST-1.3.4`, choosing the two bonds of the smaller ring, or
      the non-fused ring when also participating in a regular fusion, unless adjacent to another
      stereocenter), OR
    - no valid single wedge leaves all three remaining plain bonds pairwise `< 170°` apart
      (avoiding `ST-1.1.4` on acyclic crosses / X-layouts).
  - **Use 1 wedge (`ST-1.1.2` / `ST-1.3.3`)** when a bridged-ring bridgehead bond applies
    (`ST-1.3.3`, e.g., camphor's quaternary bridgehead wedges the 1-carbon bridge and leaves the
    angular methyl plain!) or when a valid single wedge leaves all three remaining plain bonds
    pairwise `< 170°` apart (e.g., 120° Y-junction + angular methyl in fused rings or phosphonium).
  - **Bond-contention fallback:** if claiming both bonds of an `ST-1.1.1` pair conflicts with
    another stereocenter's mandatory wedge, fall back to a distinct valid 1-wedge assignment before
    returning `MoleculeDepictionError::TetrahedralGeometry`.
- **Verification synchronization:** molecule layout verification lives in `depict/molecule.rs` and
  shares candidate generation and `assign_mandatory_tetrahedral_bonds` directly with
  `molecule::depict`, keeping verification and lowering identical in a single pass.

## 4. Open / non-blocking style questions

Three minor formatting differences between current `umol-io` tests (doc 220 / doc 230) and Brecher
(2008) are intentionally preserved in S0–S4 and can be decided separately:

1. **Two-atom carbon molecules (`GR-2.1.2` p. 302):** IUPAC recommends explicit `CH₃–CH₃` /
   `H₂C=CH₂` / `HC≡CH` labels on standalone 2-atom carbon molecules so they do not read as stray
   lines; current `depict::molecule` test `skeleton_carbon` pins `{:atoms ["C" "C"] :bonds [[0 1 "1"]]}`
   to `None`.
2. **Polyradical and radical-ion script syntax (`GR-5.3` p. 376, `GR-5.5` p. 377):** IUPAC specifies
   `2•` rather than adjacent `••` (reserved for lone pairs under `GR-5.2`) and dot-before-charge
   (`•+`, `(2•)+`); current `molecule::append_charge_and_unpaired` formats `+••` (pinned by doc 220
   tests).
3. **ACS 1996 visual proportions (`GR-1.1` / `Table I`):** `svg.rs` keeps its current proportions
   (`TEXT_SIZE = 0.45`, `BOND_GAP = 0.12`, `BOND_WIDTH = 0.06`, `WEDGE_BASE_HALF_WIDTH = 0.10`) so
   doc 230's single-element mask metrics and existing SVG assertions stay stable.

## 5. Staged implementation plan (`umol-io`)

Notation: `S0`–`S4` are green stage milestones; `S0a`, `S0b`, ... are individually reviewable
subitems carrying their own `#[rstest]` tests. Every stage ends with `cargo test` and
`cargo clippy --all-targets -- -D warnings` green under both default and `depiction` features.

### Stage S0 — Scene model and SVG rendering foundation

- **S0a** *(done)* (`umol-io/src/depict.rs`) — **additive (green)** `[dep: none]`
  - Add `pub(crate)` enums `LabelAlignment`, `DoubleBondSide`, and `DoubleBondAlignment`.
  - Unit tests covering derives, equality, and defaults.
- **S0b** *(done)* (`umol-io/src/depict.rs`, `umol-io/src/depict/molecule.rs`, `umol-io/src/svg.rs`) — **breaking (red→green)** `[dep: S0a]`
  - Update `AtomLabel` to structured fields (`element`, `isotope`, `hydrogen_count`,
    `charge_and_unpaired`), add `alignment: LabelAlignment` to `AtomItem`, and add
    `double_alignment: DoubleBondAlignment` to `BondItem`.
  - Migrate all in-crate constructors and tests to `LabelAlignment::Left` and
    `DoubleBondAlignment::Centered` with unchanged rendered output.
- **S0c** *(done)* (`umol-io/src/svg.rs`) — **additive (green)** `[dep: S0b]`
  - Implement attachment-anchored `svg::render_atom` and asymmetric `svg::atom_label_box` for
    `LabelAlignment::{Left, Right, Above, Below}` (`GR-2.1.5`–`GR-2.1.7`, `GR-5.1`: element
    centered at `atom.position.x`, mirrored group order for `Right`, vertical `H` row for
    `Above`/`Below`, tight asymmetric mask/viewBox extents preserving doc 230 reference-font
    coverage).
  - Add `#[rstest]` cases for single-element anchors, `Left`/`Right` multiatom labels (`OH`/`HO`,
    `NH₂`/`H₂N`, `¹³CH₃`/`H₃¹³C`, `¹⁵NH₃⁺`/`⁺H₃¹⁵N`, `CH₂•`/`•H₂C`, `O⁻`/`⁻O`, `SiH₃`/`H₃Si`),
    vertical `Above`/`Below` stacking (`NH`, `NH₂⁺`, `¹³CH₂`), mask bounds, and viewBox inclusion.
- **S0d** *(done)* (`umol-io/src/svg.rs`) — **additive (green)** `[dep: S0b]`
  - Implement `DoubleBondAlignment::Offset { side, trim_start, trim_end }` in `svg::render_bond`
    (`GR-1.10`: primary line on `(start, end)`, secondary parallel line offset by `±BOND_GAP` along
    `unit_left_normal` with angle-bisector endpoint trimming clamped against inversion; `Centered`
    unchanged).
  - Add `#[rstest]` cases for `Centered`, `Offset` on both sides, selective start/end trimming
    (`0.0` unshortened vs. `60°`/`108°`/`120°` miter factors), and short-bond clamp safety.

### Stage S1 — Carbon visibility and directional label lowering

- **S1a** *(done)* (`umol-io/src/depict/molecule.rs`) — **additive (green)** `[dep: S0b]`
  - Update `molecule::atom_label` to take layout context and emit `C` for degree-2 carbons with two
    identical collinear literal bonds (`GR-2.1.2` + `ST-0.1` `±10°`: all `=C=` cumulenes and
    `≥ 170°` collinear `C–C–C` single bonds), keeping alkynes (`1 + 3`) and terminal `=C` (`1 + 2`)
    unlabeled.
  - Add `#[rstest]` cases covering internal/terminal allene, butatriene, ketene, isocyanate,
    carbodiimide, CO₂, alkyne, collinear single-bond carbon, and bent skeleton carbon.
- **S1b** *(done)* (`umol-io/src/depict/molecule.rs`) — **additive (green)** `[dep: S0c, S1a]`
  - Implement `molecule::atom_label_alignment` using `complementary_direction_2d` with
    `LABEL_VERTICAL_EPSILON`, degree-2 vertical `Above`/`Below` stacking (`GR-2.1.7`, never for
    `degree < 2`), and `GR-2.1.1` isolated group 16–17 hydride ordering (`H₂O`, `H₂S`, `HCl`,
    `HF`).
  - Add `#[rstest]` sweep tests covering degree-1 boundary angles (`85°`/`89°`/`90°`/`91°`/`269°`–
    `275°`), degree-2 bent orientations (`0°`..`330°`), degree-3 T-shaped and symmetric `120°`, and
    isolated species.

### Stage S2 — Double-bond placement lowering

- **S2a** *(done)* (`umol-io/src/depict/molecule.rs`) — **additive (green)** `[dep: S0d]`
  - Add shared `RingSet` preparation when double bonds or tetrahedral stereo are present, and
    implement `molecule::double_bond_alignment` using `RingSet`, `polygon::signed_area`, and
    `orientation_2d` (`Centered` for cumulenes and degree-1 endpoints per `GR-1.6` / `GR-1.10.2`;
    ring-interior `Offset` ranked by other double-bond count → 6-ring → smallest ring per
    `GR-1.10.1` / `GR-1.10.4`; acyclic asymmetric `Offset` per `GR-1.10.1`; angle-bisector trim
    factors per `GR-1.10` with `0.0` at unsubstituted/*trans*-only ends).
  - Add `#[rstest]` cases covering cyclohexene, cyclopentadiene, quinone, fused 6–7 bridge,
    exocyclic methylene, cumulenes, and *cis*/*trans*/trisubstituted/tetrasubstituted acyclic
    alkenes, plus rotation/reflection invariance checks.

### Stage S3 — IUPAC tetrahedral wedge selection

- **S3a** *(done)* (`umol-io/src/depict/molecule.rs`) — **additive (green)** `[dep: S2a]`
  - Replace `(is_stereo_neighbor, bond.index())` ranking with `ST-0.5` / `ST-1.2.1` / `ST-1.2.3` /
    `ST-1.3.1`–`ST-1.3.3` scored candidate ordering (stereo-neighbor avoidance + `Solid` preference
    when unavoidable, `±10°` non-collinear plain-bond preference, topological priority placing
    shortest bridged-ring bridge bonds and explicit `H` ahead of terminal heteroatoms, methyl,
    exocyclic chains, non-fusion ring bonds, and fusion ring bonds, plus relabeling-invariant
    tie-breaking).
  - Add `#[rstest]` tests covering acyclic chains, simple rings, adjacent stereocenters
    (`2R,3R`-dichlorobutane, pyranose, ascorbic acid), explicit-`H` vs. implicit-`H` fused ring
    junctions, bridged norbornanol/camphor (`ST-1.3.3`), and atom/bond-relabeling invariance.
- **S3b** *(done)* (`umol-io/src/depict/molecule.rs`) — **breaking (red→green)** `[dep: S3a]`
  - Extend tetrahedral wedge assignment from single-wedge-per-center to 1-wedge (`ST-1.1.2` /
    `ST-1.2.1` / `ST-1.3.3`) or 2-opposing-wedge (`ST-1.1.1` / `ST-1.3.1` / `ST-1.3.4`) assignment
    for 4-heavy-atom centers (geminal ring vertices, spiro fusions preferring the smaller/non-fused
    ring, and collinear-pair crosses, with bond-contention fallback to 1 wedge), ensuring every
    emitted wedge independently satisfies `wedge_coset == Some(coset)` and `verify_layout` stays
    synchronized.
  - Update existing 4-ligand cross fixture tests in `depict/molecule.rs` and add `#[rstest]` tests
    for 1-wedge (angular methyl on fused ring, camphor bridgehead, phosphonium) vs. 2-wedge
    (geminal ring `C[C@]1(O)CCCCO1`, spiro bicycle, 90° cross) centers, contention fallback, and
    `table_ir::raise` stereo round-trip parity.

### Stage S4 — Verification gate and offline oracle check

- **S4a** *(done)* (`umol-io`, `umol-py` read-only test check) — **verification (green)** `[dep: S1b, S2a, S3b]`
  - Run `cargo +nightly fmt --all`, `cargo test -p umol-geometric-core -p umol-io` (default,
    `depiction`, and `proptest` features), `cargo clippy --workspace --all-targets -- -D warnings`,
    and Python `pytest -q umol-py/tests/test_depiction.py` (with `umol-py/.venv` activated).
  - Re-run `scratch/chemdraw-probe/compare.py` across all 37 base motifs, 178 label-sweep probes,
    and 24 SMILES wedge fragments to confirm structural agreement against the offline oracle.

### Critical path and deferrable follow-ups

- **Critical path:** `S0a → S0b → S0d → S2a → S3a → S3b → S4a` (with `S0c → S1a → S1b` running in
  parallel after `S0b`).
- **Deferrable follow-ups (not required for S0–S4):** §4 open style items (two-atom carbon
  labeling, `2•` / `•+` radical formatting, ACS 1996 stroke/font calibration), `ST-0.4` / `ST-4.4`
  wavy bonds for undetermined stereo, `GR-1.7`–`GR-1.9` overlay bond rendering, `GR-2.2`–`GR-2.3`
  abbreviations/contracted labels, and `ST-6` enhanced stereo annotations.

## 6. Verification and closeout

All planned stages (`S0a`–`S4a`) completed and verified on 2026-12-03:

- `cargo +nightly fmt --all -- --check`: clean.
- `cargo test -p umol-geometric-core`: 181 passed.
- `cargo test -p umol-io` (default): 4198 unit + 16 integration passed.
- `cargo test -p umol-io --features "depiction proptest"`: 4531 unit + 27 layout + 28 property tests
  passed.
- `cargo clippy --workspace --all-targets -- -D warnings` and
  `cargo clippy -p umol-py --features depiction --all-targets -- -D warnings`: 0 warnings.
- `cargo test -p umol-py --features depiction --lib`: 1847 passed (2 ignored).
- Python wheel built with `maturin build` (`depiction` feature) and tested via `pytest`: 70/70
  `umol-py/tests/test_depiction.py` and 3797/3797 full `umol-py/tests` (2 skipped).
- Offline ChemDraw probe comparison (`scratch/chemdraw-probe/`):
  - **37 base motifs (245 atoms):** 0 label visibility diffs, 0 SVG label orientation diffs.
  - **178 label-sweep probes:** 177/178 matched (`168/168` bonded probes + `9/9` settled isolated
    probes; the single diff is isolated `CH₄` → `C` per doc 220 and §3.1).
  - **24 SMILES-imported wedge fragments:** 22/24 exact wedge count and role match; the 2 layout/model
    differences are `w_acyclic_3centers` (central atom is non-stereogenic `(2R,4R)`, omitted by
    exact stereogenicity) and `w_special_phosphonium` (CoordGen lays out `P+` as a `90°` cross,
    requiring 2 opposing wedges under `ST-1.1.1`, whereas ChemDraw uses a Y-junction under
    `ST-1.1.2`).
