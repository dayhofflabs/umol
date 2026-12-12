//! Format-neutral molecule and reaction depiction.
//!
//! This module is available with the `depiction` feature. [`Depict`] is implemented for graph-IR
//! molecules and reactions. Layout generation and depiction share one trait: `layout` and
//! `layout_with` generate a layout, `depict_layout` verifies a supplied layout and lowers it, and
//! `depict` and `depict_with` are the composition of the two. All depiction operations return an
//! opaque [`Depiction`], whose [`Depiction::render_svg`] and [`Depiction::render_svg_with`] methods
//! produce SVG text.

pub(crate) mod molecule;
mod reaction;

pub use molecule::MoleculeDepictionError;
pub use reaction::ReactionDepictionError;
use umol_geometric_core::{Bounds2D, Point2D};
use umol_graph_ir::ir::Entity;

#[cfg(feature = "coordgen")]
use crate::layout::MoleculeLayoutAlgorithm;
use crate::svg;

/// Operational configuration for molecule and reaction depiction.
///
/// The initial configuration selects the layout algorithm. CoordGen is currently the only
/// available variant.
#[cfg(feature = "coordgen")]
pub struct DepictConfig {
    /// Algorithm used to generate the molecular layout.
    pub layout_algorithm: MoleculeLayoutAlgorithm,
}

#[cfg(feature = "coordgen")]
impl Default for DepictConfig {
    fn default() -> Self {
        Self {
            layout_algorithm: MoleculeLayoutAlgorithm::CoordGen,
        }
    }
}

/// Lays out and depicts a value with default or explicitly configured operations.
///
/// Generated-layout depiction is `layout_with` followed by `depict_layout`; no other lowering
/// exists, so a supplied layout equal to the generated one depicts identically. `depict_layout`
/// verifies the supplied layout before lowering it and repairs nothing. Only stereogenic literal
/// tetrahedral atoms and cis/trans bonds are constrained, verified, and depicted; stereogenicity
/// is determined internally with `AutomorphismAlgorithm::TrailIr`.
///
/// Graph-IR molecules return [`MoleculeDepictionError`]. Graph-IR reactions return
/// [`ReactionDepictionError`] and are materialized into their two sides before either side is laid
/// out, verified, or depicted.
#[cfg(feature = "coordgen")]
pub trait Depict {
    /// Coordinate assignment this value is depicted in.
    type Layout;
    /// Failure produced while laying out, verifying, or depicting this value.
    type Error;

    /// Generates the layout with [`DepictConfig::default`].
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] when the default layout operation cannot produce the result.
    fn layout(&self) -> Result<Self::Layout, Self::Error> {
        self.layout_with(&DepictConfig::default())
    }

    /// Generates the layout with `config`.
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] when the configured layout operation cannot produce the result.
    fn layout_with(&self, config: &DepictConfig) -> Result<Self::Layout, Self::Error>;

    /// Constructs the depiction with [`DepictConfig::default`].
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] when the default layout or depiction operation cannot produce the
    /// result.
    fn depict(&self) -> Result<Depiction, Self::Error> {
        self.depict_with(&DepictConfig::default())
    }

    /// Constructs the depiction with `config`: [`Self::layout_with`] then [`Self::depict_layout`].
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] when the configured layout or depiction operation cannot produce
    /// the result.
    fn depict_with(&self, config: &DepictConfig) -> Result<Depiction, Self::Error> {
        self.depict_layout(&self.layout_with(config)?)
    }

    /// Checks that `layout` can depict this value without moving any coordinate.
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] naming the first entity whose supplied geometry cannot be depicted.
    fn verify_layout(&self, layout: &Self::Layout) -> Result<(), Self::Error>;

    /// Constructs the depiction in a supplied `layout`, verifying it first.
    ///
    /// # Errors
    ///
    /// Returns [`Self::Error`] when [`Self::verify_layout`] rejects `layout` or the lowering
    /// cannot produce the result.
    fn depict_layout(&self, layout: &Self::Layout) -> Result<Depiction, Self::Error>;
}

/// An opaque, format-neutral molecular drawing scene.
///
/// Item order is drawing order. Bounds cover item anchors and segment endpoints; they do
/// not include renderer-dependent glyph extents. A depiction is issued by a graph-IR lowering or
/// composition operation rather than assembled through a public aggregate constructor.
pub struct Depiction {
    items: Vec<DepictionItem>,
    bounds: Option<Bounds2D>,
}

impl Depiction {
    fn from_items(items: Vec<DepictionItem>) -> Self {
        let bounds = bounds_from_items(&items);
        Self { items, bounds }
    }

    pub(crate) fn items(&self) -> &[DepictionItem] {
        &self.items
    }

    pub(crate) fn bounds(&self) -> Option<Bounds2D> {
        self.bounds
    }

    /// Renders this depiction as a complete SVG document with [`SvgConfig::default`].
    ///
    /// Item order is preserved. Coordinates are converted from the depiction's y-up convention to
    /// SVG's y-down convention. Molecular strokes are masked beneath estimated atom-label bounds,
    /// and structured source references are encoded in `data-umol-references` attributes. The
    /// returned text can be written directly to an SVG file.
    pub fn render_svg(&self) -> String {
        self.render_svg_with(&SvgConfig::default())
    }

    /// Renders this depiction as a complete SVG document with `config`.
    pub fn render_svg_with(&self, config: &SvgConfig) -> String {
        svg::render(self, config)
    }
}

/// Rendering configuration for [`Depiction::render_svg_with`].
///
/// Rendering configuration selects properties of the emitted SVG text; the depiction's geometry
/// is fixed before rendering. The default renders exactly as [`Depiction::render_svg`].
#[derive(Clone, Debug, PartialEq)]
pub struct SvgConfig {
    /// Font size of mapping-index text, the correspondence-pair numbers drawn beside reaction
    /// atoms, in bond-length units. Defaults to `0.42` (about 60% of the atom-label size).
    pub mapping_index_text_size: f64,
    /// Identifier of the atom-label mask definition that masked strokes reference. Depictions
    /// inlined in one document need distinct identifiers.
    pub mask_id: String,
}

impl Default for SvgConfig {
    fn default() -> Self {
        Self {
            mapping_index_text_size: svg::MAPPING_INDEX_TEXT_SIZE,
            mask_id: svg::ATOM_LABEL_MASK_ID.to_owned(),
        }
    }
}

/// One format-neutral item in a depiction.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum DepictionItem {
    /// A positioned atom label.
    Atom(AtomItem),
    /// A localized bond segment.
    Bond(BondItem),
    /// A localized stereochemical wedge.
    Wedge(WedgeItem),
    /// A dashed contour through an ordered sequence of points.
    DashedContour(DashedContourItem),
    /// Free text.
    Text(TextItem),
    /// A directed arrow.
    Arrow(ArrowItem),
}

impl DepictionItem {
    pub(crate) fn references(&self) -> &[DepictionReference] {
        match self {
            Self::Atom(item) => &item.references,
            Self::Bond(item) => &item.references,
            Self::Wedge(item) => &item.references,
            Self::DashedContour(item) => &item.references,
            Self::Text(item) => &item.references,
            Self::Arrow(item) => &item.references,
        }
    }
}

/// Directional alignment of a positioned atom label relative to its attachment vertex.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub(crate) enum LabelAlignment {
    /// Attachment element at the vertex, with hydrogens and scripts extending to the right.
    #[default]
    Left,
    /// Attachment element at the vertex, with hydrogens and scripts extending to the left.
    Right,
    /// Attachment element at the vertex, with hydrogens stacked directly above it.
    Above,
    /// Attachment element at the vertex, with hydrogens stacked directly below it.
    Below,
}

/// Side of a directed bond segment (`start -> end`) receiving an offset double-bond line.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum DoubleBondSide {
    /// Left side of the directed segment `start -> end`.
    Left,
    /// Right side of the directed segment `start -> end`.
    Right,
}

/// Placement of parallel segments for a localized double bond.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum DoubleBondAlignment {
    /// Two lines straddling the bond axis symmetrically (`±BOND_GAP / 2`), with unitless endpoint
    /// trim factors (positive shortens inward, negative extends outward to join adjacent bonds at
    /// unlabeled vertices; `0.0` leaves that end flush).
    Centered {
        left_start: f64,
        left_end: f64,
        right_start: f64,
        right_end: f64,
    },
    /// Primary line on the bond axis and secondary line offset to `side`, shortened at each end by
    /// a non-negative cotangent half-angle miter factor (`0.0` leaves that end unshortened).
    Offset {
        side: DoubleBondSide,
        trim_start: f64,
        trim_end: f64,
    },
}

impl Default for DoubleBondAlignment {
    fn default() -> Self {
        Self::Centered {
            left_start: 0.0,
            left_end: 0.0,
            right_start: 0.0,
            right_end: 0.0,
        }
    }
}

/// Typographic content of an atom label.
///
/// The carrier separates element, isotope, implicit-hydrogen count, and charge/radical text so
/// renderers can orient and anchor each chemical group without reparsing strings.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct AtomLabel {
    /// Element symbol of the attachment atom.
    pub(crate) element: String,
    /// Optional isotopic mass number.
    pub(crate) isotope: Option<String>,
    /// Number of implicit hydrogens displayed with the label (`0` omits `H`).
    pub(crate) hydrogen_count: u64,
    /// Optional formatted charge and unpaired-electron annotation.
    pub(crate) charge_and_unpaired: Option<String>,
}

/// A positioned atom label.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct AtomItem {
    /// Attachment vertex of the atom label.
    pub(crate) position: Point2D,
    /// Structured display text selected by depiction construction.
    pub(crate) label: AtomLabel,
    /// Directional alignment relative to `position`.
    pub(crate) alignment: LabelAlignment,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// A localized bond drawn between two points.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct BondItem {
    /// First line endpoint.
    pub(crate) start: Point2D,
    /// Second line endpoint.
    pub(crate) end: Point2D,
    /// Number of parallel lines selected by depiction construction.
    pub(crate) line_count: u8,
    /// Double-bond line placement (`Centered` for non-double bonds).
    pub(crate) double_alignment: DoubleBondAlignment,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// A stereochemical wedge between a narrow tip and a wider base.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct WedgeItem {
    /// Narrow endpoint, located at the stereocenter in an issued depiction.
    pub(crate) tip: Point2D,
    /// Center of the wide endpoint at the ligand.
    pub(crate) base: Point2D,
    /// Far endpoint if the base is unlabeled and its only other bond is a plain single bond.
    pub(crate) continuation: Option<Point2D>,
    /// Visible wedge treatment.
    pub(crate) kind: WedgeKind,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// Visible treatments for a stereochemical wedge.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum WedgeKind {
    /// A filled triangular wedge.
    Solid,
    /// A wedge represented by transverse hash marks.
    Hashed,
}

/// A dashed contour through an ordered sequence of scene points.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct DashedContourItem {
    /// Points visited by the contour in drawing order.
    pub(crate) points: Vec<Point2D>,
    /// Whether the last point is joined back to the first.
    pub(crate) closed: bool,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// Free text placed at one scene position.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct TextItem {
    /// Center of the text anchor.
    pub(crate) position: Point2D,
    /// Exact display text.
    pub(crate) text: String,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// A directed reaction or annotation arrow.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct ArrowItem {
    /// Tail of the arrow.
    pub(crate) start: Point2D,
    /// Tip of the arrow.
    pub(crate) end: Point2D,
    /// Structured source references carried into rendered output.
    pub(crate) references: Vec<DepictionReference>,
}

/// A structured link from presentation data to its graph or reaction source.
///
/// Entity ids remain local to the named molecular frame. Correspondence-pair and delta values are
/// zero-based positions in their respective ordered sequences, not persistent identifiers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum DepictionReference {
    /// An entity in a standalone molecule depiction.
    Molecule(Entity),
    /// An entity on the lhs of a reaction depiction.
    ReactionLhs(Entity),
    /// An entity on the rhs of a reaction depiction.
    ReactionRhs(Entity),
    /// The zero-based displayed index of a correspondence pair.
    CorrespondencePair(u32),
}

fn bounds_from_items(items: &[DepictionItem]) -> Option<Bounds2D> {
    let mut bounds: Option<Bounds2D> = None;
    let mut include = |point: Point2D| {
        bounds = match bounds {
            Some(existing) => existing.include_point(point).or(Some(existing)),
            None => Bounds2D::from_point(point),
        };
    };
    for item in items {
        match item {
            DepictionItem::Atom(item) => include(item.position),
            DepictionItem::Bond(item) => {
                include(item.start);
                include(item.end);
            }
            DepictionItem::Wedge(item) => {
                include(item.tip);
                include(item.base);
            }
            DepictionItem::DashedContour(item) => {
                for &point in &item.points {
                    include(point);
                }
            }
            DepictionItem::Text(item) => include(item.position),
            DepictionItem::Arrow(item) => {
                include(item.start);
                include(item.end);
            }
        }
    }
    bounds
}

#[cfg(test)]
mod tests {
    use roxmltree::Document;
    use rstest::rstest;
    use umol_graph_ir::ir::{
        AromaticSystemId, AtomId, BondId, DativeBondId, Entity, MulticenterBondId,
        NoncovalentBondId, StereoAtomId, StereoBondId,
    };

    use super::*;
    use crate::svg::render;

    #[rstest]
    fn test_depiction_alignment_defaults() {
        assert_eq!(LabelAlignment::default(), LabelAlignment::Left);
        assert_eq!(
            DoubleBondAlignment::default(),
            DoubleBondAlignment::Centered {
                left_start: 0.0,
                left_end: 0.0,
                right_start: 0.0,
                right_end: 0.0,
            }
        );
    }

    #[rstest]
    #[case::left_right(LabelAlignment::Left, LabelAlignment::Right)]
    #[case::above_below(LabelAlignment::Above, LabelAlignment::Below)]
    #[case::left_above(LabelAlignment::Left, LabelAlignment::Above)]
    fn test_label_alignment_variants(
        #[case] first: LabelAlignment,
        #[case] second: LabelAlignment,
    ) {
        let copied = first;

        assert_eq!(copied, first);
        assert_ne!(first, second);
    }

    #[rstest]
    #[case::left(DoubleBondSide::Left, 0.5, 0.0)]
    #[case::right(DoubleBondSide::Right, 0.0, 0.75)]
    fn test_double_bond_alignment_offset(
        #[case] side: DoubleBondSide,
        #[case] trim_start: f64,
        #[case] trim_end: f64,
    ) {
        let offset = DoubleBondAlignment::Offset {
            side,
            trim_start,
            trim_end,
        };

        assert_ne!(offset, DoubleBondAlignment::default());
        assert_eq!(
            offset,
            DoubleBondAlignment::Offset {
                side,
                trim_start,
                trim_end,
            }
        );
    }

    #[rstest]
    #[case::empty(Vec::new(), None)]
    #[case::all_item_kinds(
        vec![
            DepictionItem::Atom(AtomItem {
                position: Point2D::new(2.0, 3.0),
                label: AtomLabel {
                    element: "C".to_owned(),
                    isotope: None,
                    hydrogen_count: 0,
                    charge_and_unpaired: None,
                },
                alignment: LabelAlignment::Left,
                references: vec![DepictionReference::Molecule(Entity::Atom(AtomId(0)))],
            }),
            DepictionItem::Bond(BondItem {
                start: Point2D::new(-1.0, 1.0),
                end: Point2D::new(4.0, -2.0),
                line_count: 2,
                double_alignment: DoubleBondAlignment::default(),
                references: vec![DepictionReference::Molecule(Entity::Bond(BondId(0)))],
            }),
            DepictionItem::Wedge(WedgeItem {
                tip: Point2D::new(-4.0, -5.0),
                base: Point2D::new(7.0, 2.0),
                continuation: None,
                kind: WedgeKind::Solid,
                references: vec![DepictionReference::Molecule(Entity::StereoAtom(
                    StereoAtomId(0),
                ))],
            }),
            DepictionItem::DashedContour(DashedContourItem {
                points: vec![Point2D::new(-6.0, 1.0), Point2D::new(0.0, 8.0)],
                closed: true,
                references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
                    AromaticSystemId(0),
                ))],
            }),
            DepictionItem::Text(TextItem {
                position: Point2D::new(0.0, 5.0),
                text: "0".to_owned(),
                references: vec![DepictionReference::CorrespondencePair(0)],
            }),
            DepictionItem::Arrow(ArrowItem {
                start: Point2D::new(1.0, -4.0),
                end: Point2D::new(6.0, 2.0),
                references: Vec::new(),
            }),
        ],
        Bounds2D::new(Point2D::new(-6.0, -5.0), Point2D::new(7.0, 8.0))
    )]
    fn test_depiction_from_items(
        #[case] items: Vec<DepictionItem>,
        #[case] expected_bounds: Option<Bounds2D>,
    ) {
        let depiction = Depiction::from_items(items.clone());

        assert_eq!(depiction.items, items);
        assert_eq!(depiction.bounds, expected_bounds);
    }

    #[rstest]
    #[case::empty(Vec::new())]
    #[case::ordered(vec![
        DepictionItem::Text(TextItem {
            position: Point2D::new(1.0, 2.0),
            text: "first".to_owned(),
            references: Vec::new(),
        }),
        DepictionItem::Text(TextItem {
            position: Point2D::new(3.0, 4.0),
            text: "second".to_owned(),
            references: Vec::new(),
        }),
    ])]
    fn test_depiction_items(#[case] items: Vec<DepictionItem>) {
        let depiction = Depiction::from_items(items.clone());

        assert_eq!(depiction.items(), items);
    }

    #[rstest]
    #[case::empty(Vec::new(), None)]
    #[case::present(
        vec![DepictionItem::Atom(AtomItem {
            position: Point2D::new(-1.0, 2.0),
            label: AtomLabel {
                element: "N".to_owned(),
                isotope: None,
                hydrogen_count: 0,
                charge_and_unpaired: None,
            },
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        })],
        Bounds2D::new(Point2D::new(-1.0, 2.0), Point2D::new(-1.0, 2.0))
    )]
    fn test_depiction_bounds(
        #[case] items: Vec<DepictionItem>,
        #[case] expected: Option<Bounds2D>,
    ) {
        let depiction = Depiction::from_items(items);

        assert_eq!(depiction.bounds(), expected);
    }

    #[rstest]
    #[case::atom(
        DepictionItem::Atom(AtomItem {
            position: Point2D::new(0.0, 0.0),
            label: AtomLabel {
                element: "C".to_owned(),
                isotope: None,
                hydrogen_count: 0,
                charge_and_unpaired: None,
            },
            alignment: LabelAlignment::Left,
            references: vec![DepictionReference::Molecule(Entity::Atom(AtomId(1)))],
        }),
        vec![DepictionReference::Molecule(Entity::Atom(AtomId(1)))]
    )]
    #[case::bond(
        DepictionItem::Bond(BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(1.0, 0.0),
            line_count: 1,
            double_alignment: DoubleBondAlignment::default(),
            references: vec![DepictionReference::ReactionLhs(Entity::Bond(BondId(2)))],
        }),
        vec![DepictionReference::ReactionLhs(Entity::Bond(BondId(2)))]
    )]
    #[case::wedge(
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(0.0, 0.0),
            base: Point2D::new(1.0, 0.0),
            continuation: None,
            kind: WedgeKind::Hashed,
            references: vec![
                DepictionReference::Molecule(Entity::Bond(BondId(2))),
                DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(1))),
            ],
        }),
        vec![
            DepictionReference::Molecule(Entity::Bond(BondId(2))),
            DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(1))),
        ]
    )]
    #[case::dashed_contour(
        DepictionItem::DashedContour(DashedContourItem {
            points: vec![Point2D::new(0.0, 0.0), Point2D::new(1.0, 0.0)],
            closed: false,
            references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(2),
            ))],
        }),
        vec![DepictionReference::Molecule(Entity::AromaticSystem(
            AromaticSystemId(2),
        ))]
    )]
    #[case::text(
        DepictionItem::Text(TextItem {
            position: Point2D::new(0.5, 1.0),
            text: "3".to_owned(),
            references: vec![DepictionReference::CorrespondencePair(3)],
        }),
        vec![DepictionReference::CorrespondencePair(3)]
    )]
    #[case::arrow(
        DepictionItem::Arrow(ArrowItem {
            start: Point2D::new(-1.0, 0.0),
            end: Point2D::new(1.0, 0.0),
            references: Vec::new(),
        }),
        Vec::new()
    )]
    fn test_depiction_item_references(
        #[case] item: DepictionItem,
        #[case] expected: Vec<DepictionReference>,
    ) {
        assert_eq!(item.references(), expected);
    }

    #[rstest]
    fn test_depiction_render_svg() {
        let text = "C<&>\"'";
        let depiction = Depiction::from_items(vec![
            DepictionItem::Atom(AtomItem {
                position: Point2D::new(1.0, 2.0),
                label: AtomLabel {
                    element: text.to_owned(),
                    isotope: None,
                    hydrogen_count: 0,
                    charge_and_unpaired: None,
                },
                alignment: LabelAlignment::Left,
                references: vec![
                    DepictionReference::Molecule(Entity::Atom(AtomId(0))),
                    DepictionReference::ReactionLhs(Entity::Bond(BondId(1))),
                    DepictionReference::ReactionRhs(Entity::DativeBond(DativeBondId(2))),
                    DepictionReference::Molecule(Entity::AromaticSystem(AromaticSystemId(3))),
                    DepictionReference::ReactionLhs(Entity::MulticenterBond(MulticenterBondId(4))),
                    DepictionReference::ReactionRhs(Entity::NoncovalentBond(NoncovalentBondId(5))),
                    DepictionReference::Molecule(Entity::StereoAtom(StereoAtomId(6))),
                    DepictionReference::ReactionLhs(Entity::StereoBond(StereoBondId(7))),
                    DepictionReference::CorrespondencePair(8),
                ],
            }),
            DepictionItem::Bond(BondItem {
                start: Point2D::new(-2.0, -1.0),
                end: Point2D::new(2.0, -1.0),
                line_count: 2,
                double_alignment: DoubleBondAlignment::default(),
                references: Vec::new(),
            }),
            DepictionItem::Text(TextItem {
                position: Point2D::new(0.0, 3.0),
                text: text.to_owned(),
                references: vec![DepictionReference::CorrespondencePair(8)],
            }),
            DepictionItem::Arrow(ArrowItem {
                start: Point2D::new(-3.0, -2.0),
                end: Point2D::new(3.0, -2.0),
                references: Vec::new(),
            }),
        ]);

        let svg = depiction.render_svg();

        assert_eq!(svg, render(&depiction, &SvgConfig::default()));
        assert_eq!(svg, depiction.render_svg_with(&SvgConfig::default()));

        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let groups = root
            .children()
            .filter(|child| child.has_tag_name("g"))
            .collect::<Vec<_>>();

        assert_eq!(
            root.attribute("viewBox"),
            Some("-3.5 -3.5 7.0771074218750005 6")
        );
        assert_eq!(
            groups
                .iter()
                .map(|group| group.attribute("data-umol-item").unwrap())
                .collect::<Vec<_>>(),
            ["atom", "bond", "text", "arrow"]
        );
        assert_eq!(
            groups[0].attribute("data-umol-references"),
            Some(
                "molecule/atom/0 reaction-lhs/bond/1 reaction-rhs/dative-bond/2 \
                 molecule/aromatic-system/3 reaction-lhs/multicenter-bond/4 \
                 reaction-rhs/noncovalent-bond/5 molecule/stereo-atom/6 \
                 reaction-lhs/stereo-bond/7 correspondence-pair/8"
            )
        );
        assert_eq!(
            groups[0]
                .first_element_child()
                .unwrap()
                .first_element_child()
                .unwrap()
                .text(),
            Some(text)
        );
        assert_eq!(groups[1].attribute("data-umol-references"), None);
        assert_eq!(
            groups[1].attribute("mask"),
            Some("url(#umol-atom-label-mask)")
        );
        let bond_lines: Vec<_> = groups[1]
            .children()
            .filter(|child| child.is_element())
            .collect();
        assert_eq!(bond_lines.len(), 2);
        assert_eq!(bond_lines[0].attribute("x1"), Some("-2"));
        assert_eq!(bond_lines[0].attribute("y1"), Some("1.09"));
        assert_eq!(bond_lines[0].attribute("x2"), Some("2"));
        assert_eq!(bond_lines[0].attribute("y2"), Some("1.09"));
        assert_eq!(bond_lines[1].attribute("x1"), Some("-2"));
        assert_eq!(bond_lines[1].attribute("y1"), Some("0.91"));
        assert_eq!(bond_lines[1].attribute("x2"), Some("2"));
        assert_eq!(bond_lines[1].attribute("y2"), Some("0.91"));
        assert_eq!(groups[2].first_element_child().unwrap().text(), Some(text));
        assert_eq!(
            groups[3]
                .children()
                .filter(|child| child.is_element())
                .map(|child| child.tag_name().name())
                .collect::<Vec<_>>(),
            ["line", "polygon"]
        );
        assert_eq!(groups[3].attribute("data-umol-references"), None);
        assert_eq!(svg.matches("C&lt;&amp;&gt;&quot;&apos;").count(), 2);
    }

    #[rstest]
    fn test_depiction_render_svg_aligned_atoms() {
        let depiction = Depiction::from_items(vec![
            DepictionItem::Atom(AtomItem {
                position: Point2D::new(0.0, 0.0),
                label: AtomLabel {
                    element: "N".to_owned(),
                    isotope: None,
                    hydrogen_count: 2,
                    charge_and_unpaired: None,
                },
                alignment: LabelAlignment::Right,
                references: Vec::new(),
            }),
            DepictionItem::Atom(AtomItem {
                position: Point2D::new(2.0, 0.0),
                label: AtomLabel {
                    element: "N".to_owned(),
                    isotope: None,
                    hydrogen_count: 1,
                    charge_and_unpaired: None,
                },
                alignment: LabelAlignment::Above,
                references: Vec::new(),
            }),
        ]);

        let svg = depiction.render_svg();
        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let view_box = root
            .attribute("viewBox")
            .unwrap()
            .split_whitespace()
            .map(|part| part.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let mask_boxes = root
            .descendants()
            .filter(|node| node.attribute("class") == Some("umol-atom-mask"))
            .collect::<Vec<_>>();
        let right_mask_x: f64 = mask_boxes[0].attribute("x").unwrap().parse().unwrap();
        let above_mask_x: f64 = mask_boxes[4].attribute("x").unwrap().parse().unwrap();
        let above_mask_y: f64 = mask_boxes[4].attribute("y").unwrap().parse().unwrap();
        let above_mask_w: f64 = mask_boxes[4].attribute("width").unwrap().parse().unwrap();

        assert_eq!(mask_boxes.len(), 5);
        assert!(right_mask_x < -0.75);
        assert!(above_mask_y < -0.75);
        assert!((view_box[0] - (right_mask_x - 0.5)).abs() < 1.0e-12);
        assert!((view_box[1] - (above_mask_y - 0.5)).abs() < 1.0e-12);
        assert!(
            ((view_box[0] + view_box[2]) - (above_mask_x + above_mask_w + 0.5)).abs() < 1.0e-12
        );
    }
}
