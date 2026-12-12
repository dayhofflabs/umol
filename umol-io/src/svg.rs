//! Deterministic SVG rendering of format-neutral depictions.

use std::fmt::Write;

use umol_geometric_core::{line_intersection, Bounds2D, Point2D, Segment2D, Vector2D};
use umol_graph_ir::ir::Entity;

use crate::depict::{
    ArrowItem, AtomItem, BondItem, DashedContourItem, Depiction, DepictionItem, DepictionReference,
    DoubleBondAlignment, DoubleBondSide, LabelAlignment, SvgConfig, TextItem, WedgeItem, WedgeKind,
};

const VIEW_MARGIN: f64 = 0.5;
const BOND_GAP: f64 = 0.18;
const BOND_WIDTH: f64 = 0.042;
const DOUBLE_BOND_MAX_TRIM_FRACTION: f64 = 0.4;
const MAX_CENTERED_DOUBLE_BOND_EXTENSION_FACTOR: f64 = 2.0;
const WEDGE_TIP_HALF_WIDTH: f64 = 0.021;
const WEDGE_BASE_HALF_WIDTH: f64 = 0.104;
const MAX_WEDGE_MITER: f64 = 2.5;
const WEDGE_JOIN_EPSILON: f64 = 1.0e-9;
const WEDGE_HASH_SPACING: f64 = 0.174;
const WEDGE_MIN_HASH_COUNT: usize = 3;
const DASHED_CONTOUR_WIDTH: f64 = 0.03;
const DASHED_CONTOUR_PATTERN: &str = "0.12 0.1";
const TEXT_SIZE: f64 = 0.694;
pub(crate) const MAPPING_INDEX_TEXT_SIZE: f64 = 0.42;
const SCRIPT_TEXT_SIZE: f64 = 0.52;
pub(crate) const ATOM_LABEL_MASK_ID: &str = "umol-atom-label-mask";
const ATOM_LABEL_FONT_UNITS_PER_EM: f64 = 2048.0;
const ATOM_LABEL_WIDEST_CHARACTER_ADVANCE: u32 = 2025;
const ATOM_LABEL_HORIZONTAL_CLEARANCE: f64 = 0.111;
const ATOM_LABEL_VERTICAL_CLEARANCE: f64 = 0.111;
const ATOM_LABEL_MASK_CORNER_RADIUS: f64 = 0.22;
const ATOM_LABEL_BASE_ASCENT: f64 = 847.0 / ATOM_LABEL_FONT_UNITS_PER_EM * TEXT_SIZE;
const ATOM_LABEL_BASE_DEPTH: f64 = 750.0 / ATOM_LABEL_FONT_UNITS_PER_EM * TEXT_SIZE;
const ATOM_LABEL_BASE_DESCENDER_DEPTH: f64 = 1160.0 / ATOM_LABEL_FONT_UNITS_PER_EM * TEXT_SIZE;
const ATOM_LABEL_SCRIPT_ASCENT: f64 = 811.0 / ATOM_LABEL_FONT_UNITS_PER_EM * SCRIPT_TEXT_SIZE;
const ATOM_LABEL_SCRIPT_DEPTH: f64 = 750.0 / ATOM_LABEL_FONT_UNITS_PER_EM * SCRIPT_TEXT_SIZE;
const ATOM_LABEL_SCRIPT_SHIFT: f64 =
    2384.0 / (2.0 * ATOM_LABEL_FONT_UNITS_PER_EM) * SCRIPT_TEXT_SIZE;
const ATOM_LABEL_STACK_OFFSET: f64 = 0.77;
const ATOM_LABEL_STACK_ROW_GAP: f64 = 0.06;
const ARROW_HEAD_LENGTH: f64 = 0.24;
const ARROW_HEAD_HALF_WIDTH: f64 = 0.11;

/// Renders a [`Depiction`] as a complete SVG document fragment with `config`.
///
/// Depiction item order is preserved among item groups. When atom labels are present, one leading
/// definition, identified by the configured mask id, masks molecular strokes beneath continuous
/// conservative rounded label rectangles without painting a page-background color. Mapping-index
/// text uses the configured size; all other text uses fixed sizes. Coordinates are converted from
/// the depiction's y-up convention to SVG's y-down convention. The view box covers both depiction
/// anchors and estimated atom-label extents, then adds half a nominal bond length on each side; an
/// empty depiction uses a centered one-by-one view box. Structured
/// references are encoded in the `data-umol-references` attribute as ordered, space-separated path
/// tokens: molecular entity references use `molecule`, `reaction-lhs`, or `reaction-rhs` followed
/// by entity kind and id; `correspondence-pair` and `delta` references use their kind followed by
/// their zero-based position.
pub(crate) fn render(depiction: &Depiction, config: &SvgConfig) -> String {
    let mut output = String::new();
    let view_box = SvgViewBox::from_depiction(depiction);

    output.push_str(r#"<svg xmlns="http://www.w3.org/2000/svg" class="umol-depiction" viewBox=""#);
    write_number(&mut output, view_box.x);
    output.push(' ');
    write_number(&mut output, view_box.y);
    output.push(' ');
    write_number(&mut output, view_box.width);
    output.push(' ');
    write_number(&mut output, view_box.height);
    output.push_str("\">\n");

    let has_atom_mask = depiction
        .items()
        .iter()
        .any(|item| matches!(item, DepictionItem::Atom(_)));
    if has_atom_mask {
        render_atom_mask(&mut output, depiction, view_box, &config.mask_id);
    }

    let solid_wedge_joins = solid_wedge_join_polygons(depiction.items());

    for (index, item) in depiction.items().iter().enumerate() {
        render_item(
            &mut output,
            item,
            config,
            has_atom_mask && item_uses_atom_mask(item),
            solid_wedge_joins[index].as_deref(),
        );
    }

    output.push_str("</svg>");
    output
}

#[derive(Clone, Copy)]
struct SvgViewBox {
    x: f64,
    y: f64,
    width: f64,
    height: f64,
}

impl SvgViewBox {
    fn from_depiction(depiction: &Depiction) -> Self {
        let mut extents = depiction.bounds().and_then(|bounds| {
            Bounds2D::new(
                Point2D::new(bounds.min().x, -bounds.max().y),
                Point2D::new(bounds.max().x, -bounds.min().y),
            )
        });
        for item in depiction.items() {
            if let DepictionItem::Atom(atom) = item {
                for label_box in atom_label_mask_boxes(atom) {
                    if let Some(label_bounds) = label_box.to_bounds() {
                        extents = Some(match extents {
                            Some(existing) => existing.union(label_bounds),
                            None => label_bounds,
                        });
                    }
                }
            }
        }

        match extents.and_then(|bounds| bounds.expand(VIEW_MARGIN)) {
            Some(expanded) => Self {
                x: expanded.min().x,
                y: expanded.min().y,
                width: expanded.width(),
                height: expanded.height(),
            },
            None => Self {
                x: -VIEW_MARGIN,
                y: -VIEW_MARGIN,
                width: 2.0 * VIEW_MARGIN,
                height: 2.0 * VIEW_MARGIN,
            },
        }
    }
}

#[derive(Clone, Copy)]
struct SvgBox {
    x: f64,
    y: f64,
    width: f64,
    height: f64,
}

impl SvgBox {
    fn to_bounds(self) -> Option<Bounds2D> {
        Bounds2D::new(
            Point2D::new(self.x, self.y),
            Point2D::new(self.x + self.width, self.y + self.height),
        )
    }
}

#[derive(Clone, Copy)]
struct AtomLabelRun {
    x_offset: f64,
    width: f64,
    top: f64,
    bottom: f64,
}

impl AtomLabelRun {
    fn base(x_offset: f64, width: f64, depth: f64) -> Self {
        Self {
            x_offset,
            width,
            top: ATOM_LABEL_BASE_ASCENT,
            bottom: depth,
        }
    }

    fn superscript(x_offset: f64, width: f64) -> Self {
        Self {
            x_offset,
            width,
            top: ATOM_LABEL_SCRIPT_SHIFT + ATOM_LABEL_SCRIPT_ASCENT,
            bottom: -(ATOM_LABEL_SCRIPT_SHIFT - ATOM_LABEL_SCRIPT_DEPTH),
        }
    }

    fn subscript(x_offset: f64, width: f64) -> Self {
        Self {
            x_offset,
            width,
            top: -(ATOM_LABEL_SCRIPT_SHIFT - ATOM_LABEL_SCRIPT_ASCENT),
            bottom: ATOM_LABEL_SCRIPT_SHIFT + ATOM_LABEL_SCRIPT_DEPTH,
        }
    }

    fn to_mask_box(self, cx: f64, row_y: f64) -> SvgBox {
        let top = self.top + ATOM_LABEL_VERTICAL_CLEARANCE;
        let bottom = self.bottom + ATOM_LABEL_VERTICAL_CLEARANCE;
        SvgBox {
            x: cx + (self.x_offset - ATOM_LABEL_HORIZONTAL_CLEARANCE),
            y: row_y - top,
            width: self.width + 2.0 * ATOM_LABEL_HORIZONTAL_CLEARANCE,
            height: top + bottom,
        }
    }
}

struct AtomLabelMetrics {
    element_width: f64,
    isotope_width: f64,
    hydrogen_char_width: f64,
    hydrogen_subscript: Option<String>,
    hydrogen_subscript_width: f64,
    charge_width: f64,
    stacked: bool,
    reversed: bool,
}

impl AtomLabelMetrics {
    fn from_atom(atom: &AtomItem) -> Self {
        let label = &atom.label;
        let element_width = atom_label_advance(&label.element, TEXT_SIZE);
        let isotope_width = label
            .isotope
            .as_deref()
            .map_or(0.0, |text| atom_label_advance(text, SCRIPT_TEXT_SIZE));
        let hydrogen_char_width = if label.hydrogen_count > 0 {
            atom_label_advance("H", TEXT_SIZE)
        } else {
            0.0
        };
        let hydrogen_subscript =
            (label.hydrogen_count > 1).then(|| label.hydrogen_count.to_string());
        let hydrogen_subscript_width = hydrogen_subscript
            .as_deref()
            .map_or(0.0, |text| atom_label_advance(text, SCRIPT_TEXT_SIZE));
        let charge_width = label
            .charge_and_unpaired
            .as_deref()
            .map_or(0.0, |text| atom_label_advance(text, SCRIPT_TEXT_SIZE));
        let stacked = matches!(
            atom.alignment,
            LabelAlignment::Above | LabelAlignment::Below
        ) && label.hydrogen_count > 0;
        let plain_element = label.isotope.is_none()
            && label.hydrogen_count == 0
            && label.charge_and_unpaired.is_none();
        let isotopic_ion_without_hydrogen = label.hydrogen_count == 0
            && label.isotope.is_some()
            && label.charge_and_unpaired.is_some();
        let reversed = atom.alignment == LabelAlignment::Right
            && !plain_element
            && !isotopic_ion_without_hydrogen;
        Self {
            element_width,
            isotope_width,
            hydrogen_char_width,
            hydrogen_subscript,
            hydrogen_subscript_width,
            charge_width,
            stacked,
            reversed,
        }
    }
}

fn stacked_atom_rows(
    atom: &AtomItem,
    metrics: &AtomLabelMetrics,
) -> (Vec<AtomLabelRun>, Vec<AtomLabelRun>, f64) {
    let label = &atom.label;
    let half_element = metrics.element_width / 2.0;
    let half_hydrogen = metrics.hydrogen_char_width / 2.0;
    let base_depth = element_base_depth(&label.element);

    let mut primary_runs = Vec::with_capacity(3);
    if label.isotope.is_some() {
        primary_runs.push(AtomLabelRun::superscript(
            -half_element - metrics.isotope_width,
            metrics.isotope_width,
        ));
    }
    primary_runs.push(AtomLabelRun::base(
        -half_element,
        metrics.element_width,
        base_depth,
    ));
    if label.charge_and_unpaired.is_some() {
        primary_runs.push(AtomLabelRun::superscript(
            half_element,
            metrics.charge_width,
        ));
    }

    let mut stacked_runs = Vec::with_capacity(2);
    stacked_runs.push(AtomLabelRun::base(
        -half_hydrogen,
        metrics.hydrogen_char_width,
        ATOM_LABEL_BASE_DEPTH,
    ));
    if metrics.hydrogen_subscript.is_some() {
        stacked_runs.push(AtomLabelRun::subscript(
            half_hydrogen,
            metrics.hydrogen_subscript_width,
        ));
    }

    let mut offset = ATOM_LABEL_STACK_OFFSET;
    for primary in &primary_runs {
        for stacked in &stacked_runs {
            if primary.x_offset < stacked.x_offset + stacked.width
                && stacked.x_offset < primary.x_offset + primary.width
            {
                let required = match atom.alignment {
                    LabelAlignment::Above => stacked.bottom + primary.top,
                    LabelAlignment::Below => primary.bottom + stacked.top,
                    LabelAlignment::Left | LabelAlignment::Right => {
                        unreachable!("stacked layout only applies to Above and Below alignments")
                    }
                } + ATOM_LABEL_STACK_ROW_GAP;
                offset = offset.max(required);
            }
        }
    }

    (primary_runs, stacked_runs, offset)
}

fn atom_label_mask_boxes(atom: &AtomItem) -> Vec<SvgBox> {
    let label = &atom.label;
    let metrics = AtomLabelMetrics::from_atom(atom);
    let cx = atom.position.x;
    let row_y = -atom.position.y;

    if metrics.stacked {
        let (primary_runs, stacked_runs, stack_offset) = stacked_atom_rows(atom, &metrics);
        let stack_y = match atom.alignment {
            LabelAlignment::Above => row_y - stack_offset,
            LabelAlignment::Below => row_y + stack_offset,
            LabelAlignment::Left | LabelAlignment::Right => {
                unreachable!("stacked layout only applies to Above and Below alignments")
            }
        };
        let mut boxes = Vec::with_capacity(primary_runs.len() + stacked_runs.len());
        boxes.extend(
            primary_runs
                .into_iter()
                .map(|run| run.to_mask_box(cx, row_y)),
        );
        boxes.extend(
            stacked_runs
                .into_iter()
                .map(|run| run.to_mask_box(cx, stack_y)),
        );
        return boxes;
    }

    let half_element = metrics.element_width / 2.0;
    let base_depth = element_base_depth(&label.element);

    if metrics.reversed {
        let mut runs = Vec::with_capacity(5);
        let mut cursor = -half_element;
        if label.hydrogen_count == 1 && label.isotope.is_none() {
            cursor -= metrics.hydrogen_char_width;
            runs.push(AtomLabelRun::base(
                cursor,
                metrics.hydrogen_char_width + metrics.element_width,
                base_depth,
            ));
        } else {
            runs.push(AtomLabelRun::base(
                cursor,
                metrics.element_width,
                base_depth,
            ));
            if label.isotope.is_some() {
                cursor -= metrics.isotope_width;
                runs.push(AtomLabelRun::superscript(cursor, metrics.isotope_width));
            }
            if label.hydrogen_count > 0 {
                if metrics.hydrogen_subscript.is_some() {
                    cursor -= metrics.hydrogen_subscript_width;
                    runs.push(AtomLabelRun::subscript(
                        cursor,
                        metrics.hydrogen_subscript_width,
                    ));
                }
                cursor -= metrics.hydrogen_char_width;
                runs.push(AtomLabelRun::base(
                    cursor,
                    metrics.hydrogen_char_width,
                    ATOM_LABEL_BASE_DEPTH,
                ));
            }
        }
        if label.charge_and_unpaired.is_some() {
            cursor -= metrics.charge_width;
            runs.push(AtomLabelRun::superscript(cursor, metrics.charge_width));
        }
        runs.reverse();
        return runs
            .into_iter()
            .map(|run| run.to_mask_box(cx, row_y))
            .collect();
    }

    let mut runs = Vec::with_capacity(4);
    if label.isotope.is_some() {
        runs.push(AtomLabelRun::superscript(
            -half_element - metrics.isotope_width,
            metrics.isotope_width,
        ));
    }
    let base_width = metrics.element_width + metrics.hydrogen_char_width;
    runs.push(AtomLabelRun::base(-half_element, base_width, base_depth));
    let mut cursor = half_element + metrics.hydrogen_char_width;
    if metrics.hydrogen_subscript.is_some() {
        runs.push(AtomLabelRun::subscript(
            cursor,
            metrics.hydrogen_subscript_width,
        ));
        cursor += metrics.hydrogen_subscript_width;
    }
    if label.charge_and_unpaired.is_some() {
        runs.push(AtomLabelRun::superscript(cursor, metrics.charge_width));
    }
    runs.into_iter()
        .map(|run| run.to_mask_box(cx, row_y))
        .collect()
}

fn element_base_depth(element: &str) -> f64 {
    if element.chars().any(has_descender) {
        ATOM_LABEL_BASE_DESCENDER_DEPTH
    } else {
        ATOM_LABEL_BASE_DEPTH
    }
}

fn atom_label_advance(text: &str, text_size: f64) -> f64 {
    let units = text.chars().map(character_advance).sum::<u32>();
    f64::from(units) / ATOM_LABEL_FONT_UNITS_PER_EM * text_size
}

/// Returns the larger of the DejaVu Sans and Liberation Sans advances, in font units.
fn character_advance(character: char) -> u32 {
    match character {
        'A' | 'V' => 1401,
        'B' => 1405,
        'C' | 'R' => 1479,
        'D' => 1577,
        'E' | 'K' | 'P' | 'S' | 'Y' => 1366,
        'F' | 'T' => 1251,
        'G' => 1593,
        'H' => 1540,
        'I' => 604,
        'J' => 1024,
        'L' => 1141,
        'M' => 1767,
        'N' => 1532,
        'O' | 'Q' => 1612,
        'U' => 1499,
        'W' => 2025,
        'X' | 'Z' => 1403,
        'a' => 1255,
        'b' | 'd' | 'g' | 'p' | 'q' => 1300,
        'c' => 1126,
        'e' => 1260,
        'f' => 721,
        'h' | 'n' | 'u' => 1298,
        'i' | 'j' | 'l' => 569,
        'k' => 1186,
        'm' => 1995,
        'o' => 1253,
        'r' => 842,
        's' => 1067,
        't' => 803,
        'v' | 'x' | 'y' => 1212,
        'w' => 1675,
        'z' => 1075,
        '0'..='9' => 1303,
        '+' | '−' => 1716,
        '•' => 1208,
        '(' | ')' => 799,
        _ => ATOM_LABEL_WIDEST_CHARACTER_ADVANCE,
    }
}

fn has_descender(character: char) -> bool {
    matches!(character, 'J' | 'Q' | 'g' | 'j' | 'p' | 'q' | 'y')
}

fn render_atom_mask(
    output: &mut String,
    depiction: &Depiction,
    view_box: SvgViewBox,
    mask_id: &str,
) {
    output.push_str(r#"<defs><mask id=""#);
    write_escaped_text(output, mask_id);
    output.push_str(
        r#"" maskUnits="userSpaceOnUse" maskContentUnits="userSpaceOnUse" mask-type="luminance" x=""#,
    );
    write_number(output, view_box.x);
    output.push_str(r#"" y=""#);
    write_number(output, view_box.y);
    output.push_str(r#"" width=""#);
    write_number(output, view_box.width);
    output.push_str(r#"" height=""#);
    write_number(output, view_box.height);
    output.push_str(r#""><rect x=""#);
    write_number(output, view_box.x);
    output.push_str(r#"" y=""#);
    write_number(output, view_box.y);
    output.push_str(r#"" width=""#);
    write_number(output, view_box.width);
    output.push_str(r#"" height=""#);
    write_number(output, view_box.height);
    output.push_str(r#"" fill="white"/>"#);
    for item in depiction.items() {
        if let DepictionItem::Atom(atom) = item {
            for label_box in atom_label_mask_boxes(atom) {
                output.push_str(r#"<rect class="umol-atom-mask" x=""#);
                write_number(output, label_box.x);
                output.push_str(r#"" y=""#);
                write_number(output, label_box.y);
                output.push_str(r#"" width=""#);
                write_number(output, label_box.width);
                output.push_str(r#"" height=""#);
                write_number(output, label_box.height);
                output.push_str(r#"" rx=""#);
                write_number(output, ATOM_LABEL_MASK_CORNER_RADIUS);
                output.push_str(r#"" ry=""#);
                write_number(output, ATOM_LABEL_MASK_CORNER_RADIUS);
                output.push_str(r#"" fill="black"/>"#);
            }
        }
    }
    output.push_str("</mask></defs>\n");
}

fn render_item(
    output: &mut String,
    item: &DepictionItem,
    config: &SvgConfig,
    atom_mask: bool,
    solid_wedge_join: Option<&[Point2D]>,
) {
    output.push_str("<g data-umol-item=\"");
    output.push_str(item_kind(item));
    output.push('"');
    write_references(output, item.references());
    if atom_mask {
        output.push_str(r##" mask="url(#"##);
        write_escaped_text(output, &config.mask_id);
        output.push_str(r#")""#);
    }
    output.push('>');

    match item {
        DepictionItem::Atom(atom) => render_atom(output, atom),
        DepictionItem::Bond(bond) => render_bond(output, bond),
        DepictionItem::Wedge(wedge) => render_wedge(output, wedge, solid_wedge_join),
        DepictionItem::DashedContour(contour) => render_dashed_contour(output, contour),
        DepictionItem::Text(text) => render_text(output, text, config.mapping_index_text_size),
        DepictionItem::Arrow(arrow) => render_arrow(output, arrow),
    }

    output.push_str("</g>\n");
}

fn item_uses_atom_mask(item: &DepictionItem) -> bool {
    matches!(
        item,
        DepictionItem::Bond(_) | DepictionItem::Wedge(_) | DepictionItem::DashedContour(_)
    )
}

fn item_kind(item: &DepictionItem) -> &'static str {
    match item {
        DepictionItem::Atom(_) => "atom",
        DepictionItem::Bond(_) => "bond",
        DepictionItem::Wedge(_) => "wedge",
        DepictionItem::DashedContour(_) => "dashed-contour",
        DepictionItem::Text(_) => "text",
        DepictionItem::Arrow(_) => "arrow",
    }
}

fn render_atom(output: &mut String, atom: &AtomItem) {
    let label = &atom.label;
    let metrics = AtomLabelMetrics::from_atom(atom);
    let half_element = metrics.element_width / 2.0;

    if metrics.stacked {
        let (_, _, stack_offset) = stacked_atom_rows(atom, &metrics);
        let (primary_x, primary_anchor) =
            if label.isotope.is_some() || label.charge_and_unpaired.is_some() {
                (
                    atom.position.x - half_element - metrics.isotope_width,
                    "start",
                )
            } else {
                (atom.position.x, "middle")
            };
        write_atom_text_open(output, primary_x, -atom.position.y, primary_anchor);
        if let Some(text) = &label.isotope {
            render_atom_script(output, "umol-atom-left-superscript", "super", text);
        }
        render_atom_base(output, &label.element);
        if let Some(text) = &label.charge_and_unpaired {
            render_atom_script(output, "umol-atom-right-superscript", "super", text);
        }
        output.push_str("</text>");

        let stack_y = match atom.alignment {
            LabelAlignment::Above => -atom.position.y - stack_offset,
            LabelAlignment::Below => -atom.position.y + stack_offset,
            LabelAlignment::Left | LabelAlignment::Right => {
                unreachable!("stacked layout only applies to Above and Below alignments")
            }
        };
        let (hydrogen_x, hydrogen_anchor) = if metrics.hydrogen_subscript.is_some() {
            (atom.position.x - metrics.hydrogen_char_width / 2.0, "start")
        } else {
            (atom.position.x, "middle")
        };
        write_atom_text_open(output, hydrogen_x, stack_y, hydrogen_anchor);
        render_atom_base(output, "H");
        if let Some(count) = &metrics.hydrogen_subscript {
            render_atom_script(output, "umol-atom-right-subscript", "sub", count);
        }
        output.push_str("</text>");
        return;
    }

    let plain_element =
        label.isotope.is_none() && label.hydrogen_count == 0 && label.charge_and_unpaired.is_none();
    if metrics.reversed {
        write_atom_text_open(
            output,
            atom.position.x + half_element,
            -atom.position.y,
            "end",
        );
        if let Some(text) = &label.charge_and_unpaired {
            render_atom_script(output, "umol-atom-left-superscript", "super", text);
        }
        if label.hydrogen_count > 0 {
            render_atom_base(output, "H");
            if let Some(count) = &metrics.hydrogen_subscript {
                render_atom_script(output, "umol-atom-right-subscript", "sub", count);
            }
        }
        if let Some(text) = &label.isotope {
            render_atom_script(output, "umol-atom-left-superscript", "super", text);
        }
        render_atom_base(output, &label.element);
        output.push_str("</text>");
    } else {
        let (x, text_anchor) = if plain_element {
            (atom.position.x, "middle")
        } else {
            (
                atom.position.x - half_element - metrics.isotope_width,
                "start",
            )
        };
        write_atom_text_open(output, x, -atom.position.y, text_anchor);
        if let Some(text) = &label.isotope {
            render_atom_script(output, "umol-atom-left-superscript", "super", text);
        }
        output.push_str(r#"<tspan class="umol-atom-base">"#);
        write_escaped_text(output, &label.element);
        if label.hydrogen_count > 0 {
            output.push('H');
        }
        output.push_str("</tspan>");
        if let Some(count) = &metrics.hydrogen_subscript {
            render_atom_script(output, "umol-atom-right-subscript", "sub", count);
        }
        if let Some(text) = &label.charge_and_unpaired {
            render_atom_script(output, "umol-atom-right-superscript", "super", text);
        }
        output.push_str("</text>");
    }
}

fn write_atom_text_open(output: &mut String, x: f64, y: f64, text_anchor: &str) {
    output.push_str(r#"<text class="umol-atom""#);
    write_coordinate_attribute(output, "x", x);
    write_coordinate_attribute(output, "y", y);
    write!(
        output,
        r#" text-anchor="{text_anchor}" dominant-baseline="central" font-family="sans-serif" font-size="{TEXT_SIZE}" fill="currentColor">"#
    )
    .expect("writing to a String cannot fail");
}

fn render_atom_base(output: &mut String, text: &str) {
    output.push_str(r#"<tspan class="umol-atom-base">"#);
    write_escaped_text(output, text);
    output.push_str("</tspan>");
}

fn render_atom_script(output: &mut String, class: &str, baseline_shift: &str, text: &str) {
    write!(
        output,
        r#"<tspan class="{class}" font-size="{SCRIPT_TEXT_SIZE}" baseline-shift="{baseline_shift}">"#
    )
    .expect("writing to a String cannot fail");
    write_escaped_text(output, text);
    output.push_str("</tspan>");
}

fn render_bond(output: &mut String, bond: &BondItem) {
    let segment = Segment2D::new(bond.start, bond.end);
    if bond.line_count == 2 {
        match bond.double_alignment {
            DoubleBondAlignment::Centered {
                left_start,
                left_end,
                right_start,
                right_end,
            } => {
                let half_gap = BOND_GAP / 2.0;
                for (distance, start_factor, end_factor) in [
                    (-half_gap, right_start, right_end),
                    (half_gap, left_start, left_end),
                ] {
                    let line = adjust_centered_double_bond_line(
                        segment.offset(distance).unwrap_or(segment),
                        start_factor,
                        end_factor,
                    );
                    render_line(output, "umol-bond", line.start, line.end);
                }
                return;
            }
            DoubleBondAlignment::Offset {
                side,
                trim_start,
                trim_end,
            } => {
                render_line(output, "umol-bond", segment.start, segment.end);
                let distance = match side {
                    DoubleBondSide::Left => BOND_GAP,
                    DoubleBondSide::Right => -BOND_GAP,
                };
                let shifted = segment.offset(distance).unwrap_or(segment);
                let max_trim = shifted.length() * DOUBLE_BOND_MAX_TRIM_FRACTION;
                let start_trim = (trim_start.max(0.0) * BOND_GAP).min(max_trim);
                let end_trim = (trim_end.max(0.0) * BOND_GAP).min(max_trim);
                let secondary = shifted.trim(start_trim, end_trim).unwrap_or(shifted);
                render_line(output, "umol-bond", secondary.start, secondary.end);
                return;
            }
        }
    }

    let center = (f64::from(bond.line_count) - 1.0) / 2.0;

    for index in 0..bond.line_count {
        let distance = (f64::from(index) - center) * BOND_GAP;
        let line = segment.offset(distance).unwrap_or(segment);
        render_line(output, "umol-bond", line.start, line.end);
    }
}

fn adjust_centered_double_bond_line(
    line: Segment2D,
    start_factor: f64,
    end_factor: f64,
) -> Segment2D {
    let Some(direction) = line.direction() else {
        return line;
    };
    let half_gap = BOND_GAP / 2.0;
    let max_trim = line.length() * DOUBLE_BOND_MAX_TRIM_FRACTION;
    let max_extension = MAX_CENTERED_DOUBLE_BOND_EXTENSION_FACTOR * half_gap;
    let clamp_shift = |factor: f64| {
        if factor.is_nan() {
            0.0
        } else {
            (factor * half_gap).clamp(-max_extension, max_trim)
        }
    };
    let start_shift = clamp_shift(start_factor);
    let end_shift = clamp_shift(end_factor);
    let adjusted = Segment2D::new(
        line.start + direction * start_shift,
        line.end - direction * end_shift,
    );
    if adjusted.start.is_finite() && adjusted.end.is_finite() {
        adjusted
    } else {
        line
    }
}

enum WedgeSideJoin {
    Point(Point2D),
    Bevel {
        own_corner: Point2D,
        midpoint: Point2D,
    },
}

fn solid_wedge_join_polygons(items: &[DepictionItem]) -> Vec<Option<Vec<Point2D>>> {
    let mut polygons = vec![None; items.len()];
    let mut solid_indices = Vec::new();
    for (index, item) in items.iter().enumerate() {
        let DepictionItem::Wedge(wedge) = item else {
            continue;
        };
        if wedge.kind == WedgeKind::Solid {
            if let Some(end) = wedge.continuation {
                polygons[index] = solid_wedge_bond_polygon(wedge.tip, wedge.base, end);
            } else {
                solid_indices.push((index, wedge));
            }
        }
    }
    if solid_indices.len() < 2 {
        return polygons;
    }

    let eps_sq = WEDGE_JOIN_EPSILON * WEDGE_JOIN_EPSILON;
    for &(index, wedge) in &solid_indices {
        let mut partner: Option<&WedgeItem> = None;
        let mut multiple = false;
        for &(other_index, other) in &solid_indices {
            if other_index == index {
                continue;
            }
            if wedge.base.distance_squared(other.base) <= eps_sq {
                if partner.is_some() {
                    multiple = true;
                    break;
                }
                partner = Some(other);
            }
        }
        if !multiple {
            if let Some(other) = partner {
                polygons[index] = joined_solid_wedge_polygon(wedge, other);
            }
        }
    }

    polygons
}

fn solid_wedge_bond_polygon(tip: Point2D, base: Point2D, end: Point2D) -> Option<Vec<Point2D>> {
    let incoming = Segment2D::new(tip, base).direction()?;
    let bond = Segment2D::new(base, end);
    let outgoing = bond.direction()?;
    let turn = incoming.cross(outgoing);
    if turn.abs() <= WEDGE_JOIN_EPSILON {
        return None;
    }

    let corner = |side: f64| {
        let normal = incoming.left_normal() * side;
        let side_tip = tip + normal * WEDGE_TIP_HALF_WIDTH;
        let side_base = base + normal * WEDGE_BASE_HALF_WIDTH;
        let edge = bond.offset(side * BOND_WIDTH / 2.0)?;
        let mut point = line_intersection(
            side_base,
            (side_base - side_tip).normalize()?,
            edge.start,
            outgoing,
            WEDGE_JOIN_EPSILON,
        )?;
        if (point - side_tip).dot(incoming) <= 0.0 {
            return None;
        }
        let offset = point - base;
        let along = offset.dot(outgoing);
        let beyond_limit = offset.length() > MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH;
        if side * turn > 0.0 {
            if along <= 0.0 || along >= bond.length() || beyond_limit {
                return None;
            }
        } else if along >= 0.0 {
            return None;
        } else if beyond_limit {
            point = side_base;
        }
        Some((side_tip, point, edge.start))
    };
    let (left_tip, left, left_start) = corner(1.0)?;
    let (right_tip, right, right_start) = corner(-1.0)?;
    // The outer intersection lies behind the start of the stroke.
    let outer_start = if turn > 0.0 { right_start } else { left_start };
    Some(vec![left_tip, left, outer_start, right, right_tip])
}

fn joined_solid_wedge_polygon(wedge: &WedgeItem, partner: &WedgeItem) -> Option<Vec<Point2D>> {
    let eps_sq = WEDGE_JOIN_EPSILON * WEDGE_JOIN_EPSILON;
    if wedge.tip.distance_squared(partner.tip) <= eps_sq {
        return None;
    }
    let seg_a = Segment2D::new(wedge.tip, wedge.base);
    let seg_b = Segment2D::new(partner.tip, partner.base);
    let unit_a = seg_a.direction()?;
    let unit_b = seg_b.direction()?;
    let perp_a = seg_a.unit_left_normal()?;
    let perp_b = seg_b.unit_left_normal()?;
    let apex = wedge.base;

    let a_tip_left = wedge.tip + perp_a * WEDGE_TIP_HALF_WIDTH;
    let a_base_left = apex + perp_a * WEDGE_BASE_HALF_WIDTH;
    let a_base_right = apex - perp_a * WEDGE_BASE_HALF_WIDTH;
    let a_tip_right = wedge.tip - perp_a * WEDGE_TIP_HALF_WIDTH;

    let b_tip_left = partner.tip + perp_b * WEDGE_TIP_HALF_WIDTH;
    let b_base_left = apex + perp_b * WEDGE_BASE_HALF_WIDTH;
    let b_base_right = apex - perp_b * WEDGE_BASE_HALF_WIDTH;
    let b_tip_right = partner.tip - perp_b * WEDGE_TIP_HALF_WIDTH;

    let left_join = join_wedge_sides(
        apex,
        unit_a,
        Segment2D::new(a_tip_left, a_base_left),
        unit_b,
        Segment2D::new(b_tip_right, b_base_right),
    );
    let right_join = join_wedge_sides(
        apex,
        unit_a,
        Segment2D::new(a_tip_right, a_base_right),
        unit_b,
        Segment2D::new(b_tip_left, b_base_left),
    );

    let mut points = Vec::with_capacity(6);
    points.push(a_tip_left);
    match left_join {
        WedgeSideJoin::Point(point) => points.push(point),
        WedgeSideJoin::Bevel {
            own_corner,
            midpoint,
        } => {
            points.push(own_corner);
            points.push(midpoint);
        }
    }
    match right_join {
        WedgeSideJoin::Point(point) => points.push(point),
        WedgeSideJoin::Bevel {
            own_corner,
            midpoint,
        } => {
            points.push(midpoint);
            points.push(own_corner);
        }
    }
    points.push(a_tip_right);
    Some(points)
}

fn join_wedge_sides(
    apex: Point2D,
    unit_a: Vector2D,
    edge_a: Segment2D,
    unit_b: Vector2D,
    edge_b: Segment2D,
) -> WedgeSideJoin {
    let dir_a = edge_a.end - edge_a.start;
    let dir_b = edge_b.end - edge_b.start;
    let miter_limit = MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH;
    let denom = dir_a.cross(dir_b);

    if denom.abs() > WEDGE_JOIN_EPSILON {
        let delta = edge_b.start - edge_a.start;
        let t_a = delta.cross(dir_b) / denom;
        let t_b = delta.cross(dir_a) / denom;
        if t_a > 0.0 && t_b > 0.0 {
            let intersection = edge_a.start + dir_a * t_a;
            let inward = t_a <= 1.0 && t_b <= 1.0;
            if intersection.is_finite() && (inward || (intersection - apex).length() <= miter_limit)
            {
                return WedgeSideJoin::Point(intersection);
            }
        }
    }

    let Some(bisector) = ((edge_a.end - apex) + (edge_b.end - apex)).normalize() else {
        return WedgeSideJoin::Point(Point2D::new(
            (edge_a.end.x + edge_b.end.x) * 0.5,
            (edge_a.end.y + edge_b.end.y) * 0.5,
        ));
    };
    let outer_bevel =
        unit_a.dot(bisector) > WEDGE_JOIN_EPSILON && unit_b.dot(bisector) > WEDGE_JOIN_EPSILON;
    let a_bevel = if outer_bevel {
        bevel_side_point(apex, edge_a.end, dir_a, bisector, miter_limit)
    } else {
        edge_a.end
    };
    let b_bevel = if outer_bevel {
        bevel_side_point(apex, edge_b.end, dir_b, bisector, miter_limit)
    } else {
        edge_b.end
    };
    WedgeSideJoin::Bevel {
        own_corner: a_bevel,
        midpoint: Point2D::new((a_bevel.x + b_bevel.x) * 0.5, (a_bevel.y + b_bevel.y) * 0.5),
    }
}

fn bevel_side_point(
    apex: Point2D,
    base: Point2D,
    dir: Vector2D,
    bisector: Vector2D,
    miter_limit: f64,
) -> Point2D {
    let along = dir.dot(bisector);
    if along <= WEDGE_JOIN_EPSILON {
        return base;
    }
    let current = (base - apex).dot(bisector);
    let step = (miter_limit - current) / along;
    if step.is_finite() && step > 0.0 {
        base + dir * step
    } else {
        base
    }
}

fn hashed_wedge_segment(segment: Segment2D, end: Point2D) -> Segment2D {
    let Some(axis) = segment.direction() else {
        return segment;
    };
    let length = segment.length();
    let intervals = (WEDGE_MIN_HASH_COUNT - 1) as f64;
    // On short wedges share the available space equally between bars and the final gap.
    let inset = |overlap: f64, scale: f64| {
        let spacing = (length - overlap) / (intervals + scale);
        // Two round caps plus one stroke width of clear space.
        overlap + scale * spacing.min(2.0 * BOND_WIDTH)
    };
    let bond = end - segment.end;
    let back = (-bond.dot(axis)).max(0.0);
    let across = bond.cross(axis).abs();
    let half_bar = WEDGE_BASE_HALF_WIDTH - BOND_WIDTH / 2.0;
    let mut trim = inset(back, 1.0);
    if back > 0.0 && across > half_bar {
        // Project the clearance from the sloping bond edge onto the wedge axis.
        trim = trim.min(inset(half_bar * back / across, bond.length() / across));
    }
    if length - trim <= intervals * BOND_WIDTH {
        return segment;
    }
    segment.trim(0.0, trim).unwrap_or(segment)
}

fn render_wedge(output: &mut String, wedge: &WedgeItem, solid_wedge_join: Option<&[Point2D]>) {
    let segment = Segment2D::new(wedge.tip, wedge.base);
    let perpendicular = segment.unit_left_normal().unwrap_or(Vector2D::zero());

    match wedge.kind {
        WedgeKind::Solid => {
            output.push_str(r#"<polygon class="umol-wedge-solid" points=""#);
            if let Some(points) = solid_wedge_join {
                for (index, &point) in points.iter().enumerate() {
                    if index != 0 {
                        output.push(' ');
                    }
                    write_svg_point(output, point);
                }
            } else {
                let tip_first = wedge.tip + perpendicular * WEDGE_TIP_HALF_WIDTH;
                let base_first = wedge.base + perpendicular * WEDGE_BASE_HALF_WIDTH;
                let base_second = wedge.base - perpendicular * WEDGE_BASE_HALF_WIDTH;
                let tip_second = wedge.tip - perpendicular * WEDGE_TIP_HALF_WIDTH;
                write_svg_point(output, tip_first);
                output.push(' ');
                write_svg_point(output, base_first);
                output.push(' ');
                write_svg_point(output, base_second);
                output.push(' ');
                write_svg_point(output, tip_second);
            }
            output.push_str(r#"" fill="currentColor"/>"#);
        }
        WedgeKind::Hashed => {
            let segment = match wedge.continuation {
                Some(end) => hashed_wedge_segment(segment, end),
                None => segment,
            };
            let length = segment.length();
            let intervals = if length.is_finite() {
                (length / WEDGE_HASH_SPACING).round().clamp(0.0, 1024.0) as usize
            } else {
                0
            };
            let count = (intervals + 1).max(WEDGE_MIN_HASH_COUNT);
            let denominator = (count - 1) as f64;
            let cap_radius = BOND_WIDTH / 2.0;
            for index in 0..count {
                let fraction = index as f64 / denominator;
                let center = segment.point_at(fraction);
                let outer_half_width = WEDGE_TIP_HALF_WIDTH
                    + (WEDGE_BASE_HALF_WIDTH - WEDGE_TIP_HALF_WIDTH) * fraction;
                let stroke_half_width = (outer_half_width - cap_radius).max(0.0);
                let offset = perpendicular * stroke_half_width;
                render_line(output, "umol-wedge-hash", center + offset, center - offset);
            }
        }
    }
}

fn render_dashed_contour(output: &mut String, contour: &DashedContourItem) {
    output.push_str(r#"<path class="umol-dashed-contour" d=""#);
    if let Some((first, rest)) = contour.points.split_first() {
        output.push('M');
        write_svg_point(output, *first);
        for &point in rest {
            output.push_str(" L");
            write_svg_point(output, point);
        }
        if contour.closed {
            output.push_str(" Z");
        }
    }
    write!(
        output,
        r#"" fill="none" stroke="currentColor" stroke-width="{DASHED_CONTOUR_WIDTH}" stroke-dasharray="{DASHED_CONTOUR_PATTERN}" stroke-linecap="round" stroke-linejoin="round"/>"#
    )
    .expect("writing to a String cannot fail");
}

fn render_text(output: &mut String, text: &TextItem, mapping_index_text_size: f64) {
    let text_size = if text
        .references
        .iter()
        .any(|reference| matches!(reference, DepictionReference::CorrespondencePair(_)))
    {
        mapping_index_text_size
    } else {
        SCRIPT_TEXT_SIZE
    };
    output.push_str(r#"<text class="umol-text""#);
    write_point_attributes(output, text.position);
    write!(
        output,
        r#" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="{text_size}" fill="currentColor">"#
    )
    .expect("writing to a String cannot fail");
    write_escaped_text(output, &text.text);
    output.push_str("</text>");
}

fn render_arrow(output: &mut String, arrow: &ArrowItem) {
    let segment = Segment2D::new(arrow.start, arrow.end);
    let Some(along) = segment.direction() else {
        render_line(output, "umol-arrow-shaft", arrow.start, arrow.end);
        return;
    };
    let perpendicular = along.left_normal();
    let base = arrow.end - along * ARROW_HEAD_LENGTH;
    render_line(output, "umol-arrow-shaft", arrow.start, base);
    let half_head = perpendicular * ARROW_HEAD_HALF_WIDTH;
    let first = base + half_head;
    let second = base - half_head;

    output.push_str(r#"<polygon class="umol-arrow-head" points=""#);
    write_svg_point(output, arrow.end);
    output.push(' ');
    write_svg_point(output, first);
    output.push(' ');
    write_svg_point(output, second);
    output.push_str(r#"" fill="currentColor"/>"#);
}

fn render_line(output: &mut String, class: &str, start: Point2D, end: Point2D) {
    output.push_str("<line class=\"");
    output.push_str(class);
    output.push('"');
    write_coordinate_attribute(output, "x1", start.x);
    write_coordinate_attribute(output, "y1", -start.y);
    write_coordinate_attribute(output, "x2", end.x);
    write_coordinate_attribute(output, "y2", -end.y);
    write!(
        output,
        r#" fill="none" stroke="currentColor" stroke-width="{BOND_WIDTH}" stroke-linecap="round""#
    )
    .expect("writing to a String cannot fail");
    output.push_str("/>");
}

fn write_point_attributes(output: &mut String, point: Point2D) {
    write_point_attributes_with_names(output, point, "x", "y");
}

fn write_point_attributes_with_names(
    output: &mut String,
    point: Point2D,
    x_name: &str,
    y_name: &str,
) {
    write_coordinate_attribute(output, x_name, point.x);
    write_coordinate_attribute(output, y_name, -point.y);
}

fn write_coordinate_attribute(output: &mut String, name: &str, value: f64) {
    output.push(' ');
    output.push_str(name);
    output.push_str("=\"");
    write_number(output, value);
    output.push('"');
}

fn write_svg_point(output: &mut String, point: Point2D) {
    write_number(output, point.x);
    output.push(',');
    write_number(output, -point.y);
}

fn write_number(output: &mut String, value: f64) {
    if value == 0.0 {
        output.push('0');
    } else {
        write!(output, "{value}").expect("writing to a String cannot fail");
    }
}

fn write_escaped_text(output: &mut String, text: &str) {
    for character in text.chars() {
        match character {
            '&' => output.push_str("&amp;"),
            '<' => output.push_str("&lt;"),
            '>' => output.push_str("&gt;"),
            '"' => output.push_str("&quot;"),
            '\'' => output.push_str("&apos;"),
            character => output.push(character),
        }
    }
}

fn write_references(output: &mut String, references: &[DepictionReference]) {
    if references.is_empty() {
        return;
    }
    output.push_str(" data-umol-references=\"");
    for (index, reference) in references.iter().enumerate() {
        if index != 0 {
            output.push(' ');
        }
        write_reference(output, *reference);
    }
    output.push('"');
}

fn write_reference(output: &mut String, reference: DepictionReference) {
    match reference {
        DepictionReference::Molecule(entity) => write_entity_reference(output, "molecule", entity),
        DepictionReference::ReactionLhs(entity) => {
            write_entity_reference(output, "reaction-lhs", entity);
        }
        DepictionReference::ReactionRhs(entity) => {
            write_entity_reference(output, "reaction-rhs", entity);
        }
        DepictionReference::CorrespondencePair(index) => {
            write!(output, "correspondence-pair/{index}").expect("writing to a String cannot fail");
        }
    }
}

fn write_entity_reference(output: &mut String, frame: &str, entity: Entity) {
    output.push_str(frame);
    output.push('/');
    match entity {
        Entity::Atom(id) => write!(output, "atom/{}", id.index()),
        Entity::Bond(id) => write!(output, "bond/{}", id.index()),
        Entity::DativeBond(id) => write!(output, "dative-bond/{}", id.index()),
        Entity::AromaticSystem(id) => write!(output, "aromatic-system/{}", id.index()),
        Entity::MulticenterBond(id) => write!(output, "multicenter-bond/{}", id.index()),
        Entity::NoncovalentBond(id) => write!(output, "noncovalent-bond/{}", id.index()),
        Entity::StereoAtom(id) => write!(output, "stereo-atom/{}", id.index()),
        Entity::StereoBond(id) => write!(output, "stereo-bond/{}", id.index()),
    }
    .expect("writing to a String cannot fail");
}

#[cfg(test)]
mod tests {
    use float_cmp::approx_eq;
    use roxmltree::Document;
    use rstest::rstest;
    use umol_geometric_core::polygon;
    use umol_graph_ir::ir::{AromaticSystemId, AtomId, BondId, Entity, Molecule};
    #[cfg(feature = "coordgen")]
    use umol_graph_ir::ir::{Deltas, Reaction};
    use umol_graph_ir::mol_dsl;

    use super::*;
    use crate::depict::molecule::depict;
    #[cfg(feature = "coordgen")]
    use crate::depict::Depict;
    use crate::depict::{AtomLabel, LabelAlignment};
    use crate::layout::MoleculeLayout;
    #[cfg(feature = "coordgen")]
    use crate::layout::ReactionLayout;

    fn union_svg_boxes(boxes: &[SvgBox]) -> SvgBox {
        if let [single] = boxes {
            return *single;
        }
        let mut bounds: Option<Bounds2D> = None;
        for &svg_box in boxes {
            let next = svg_box.to_bounds().unwrap();
            bounds = Some(match bounds {
                Some(existing) => existing.union(next),
                None => next,
            });
        }
        let bounds = bounds.unwrap();
        SvgBox {
            x: bounds.min().x,
            y: bounds.min().y,
            width: bounds.width(),
            height: bounds.height(),
        }
    }

    #[rstest]
    #[case::oxygen(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        1,
        [0.615873046875, 1.6019794921875, 0.76825390625, 0.7631708984375]
    )]
    #[case::amine_left(
        AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 2, charge_and_unpaired: None },
        LabelAlignment::Left,
        2,
        [0.629427734375, 1.6019794921875, 1.59383984375, 1.0021064453125]
    )]
    #[case::amine_right(
        AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 2, charge_and_unpaired: None },
        LabelAlignment::Right,
        3,
        [-0.223267578125, 1.6019794921875, 1.59383984375, 1.0021064453125]
    )]
    #[case::hydroxyl_right(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 1, charge_and_unpaired: None },
        LabelAlignment::Right,
        1,
        [0.094017578125, 1.6019794921875, 1.290109375, 0.7631708984375]
    )]
    #[case::chlorine(
        AtomLabel { element: "Cl".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        1,
        [0.542, 1.6019794921875, 0.916, 0.7631708984375]
    )]
    #[case::fluorine(
        AtomLabel { element: "F".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        1,
        [0.67703857421875, 1.6019794921875, 0.6459228515625, 0.7631708984375]
    )]
    #[case::descender(
        AtomLabel { element: "Mg".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        1,
        [0.36934716796875, 1.6019794921875, 1.2613056640625, 0.9021064453125]
    )]
    #[case::isotope_left(
        AtomLabel { element: "C".to_owned(), isotope: Some("13".to_owned()), hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        2,
        [-0.02327197265625, 1.38042578125, 1.3848642578125, 0.984724609375]
    )]
    #[case::ammonium_left(
        AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 4, charge_and_unpaired: Some("+".to_owned()) },
        LabelAlignment::Left,
        3,
        [0.629427734375, 1.38042578125, 2.02954296875, 1.22366015625]
    )]
    #[case::anion_left(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: Some("−".to_owned()) },
        LabelAlignment::Left,
        2,
        [0.615873046875, 1.38042578125, 1.20395703125, 0.984724609375]
    )]
    #[case::anion_right(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: Some("−".to_owned()) },
        LabelAlignment::Right,
        2,
        [0.180169921875, 1.38042578125, 1.20395703125, 0.984724609375]
    )]
    #[case::outside_alphabet_as_widest(
        AtomLabel { element: "&".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        LabelAlignment::Left,
        1,
        [0.54589697265625, 1.6019794921875, 0.9082060546875, 0.7631708984375]
    )]
    fn test_atom_label_mask_boxes(
        #[case] label: AtomLabel,
        #[case] alignment: LabelAlignment,
        #[case] expected_count: usize,
        #[case] expected_union: [f64; 4],
    ) {
        let atom = AtomItem {
            position: Point2D::new(1.0, -2.0),
            label,
            alignment,
            references: Vec::new(),
        };

        let boxes = atom_label_mask_boxes(&atom);
        let union = union_svg_boxes(&boxes);

        assert_eq!(boxes.len(), expected_count);
        for (actual, expected) in [union.x, union.y, union.width, union.height]
            .into_iter()
            .zip(expected_union)
        {
            assert!((actual - expected).abs() < 1.0e-12);
        }
    }

    #[rstest]
    fn test_atom_label_mask_boxes_script_clearance() {
        let position = Point2D::new(0.0, 0.0);
        let base_bottom = ATOM_LABEL_BASE_DEPTH + ATOM_LABEL_VERTICAL_CLEARANCE;

        let anion_boxes = atom_label_mask_boxes(&AtomItem {
            position,
            label: AtomLabel {
                element: "O".to_owned(),
                isotope: None,
                hydrogen_count: 0,
                charge_and_unpaired: Some("−".to_owned()),
            },
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        });
        assert_eq!(anion_boxes.len(), 2);
        let charge_bottom = anion_boxes[1].y + anion_boxes[1].height;
        assert!(charge_bottom < base_bottom - 0.15);

        let amine_boxes = atom_label_mask_boxes(&AtomItem {
            position,
            label: AtomLabel {
                element: "N".to_owned(),
                isotope: None,
                hydrogen_count: 2,
                charge_and_unpaired: None,
            },
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        });
        assert_eq!(amine_boxes.len(), 2);
        let base_box_bottom = amine_boxes[0].y + amine_boxes[0].height;
        let sub_box_bottom = amine_boxes[1].y + amine_boxes[1].height;
        assert!((base_box_bottom - base_bottom).abs() < 1.0e-12);
        assert!(sub_box_bottom > base_box_bottom + 0.1);

        let stacked_boxes = atom_label_mask_boxes(&AtomItem {
            position,
            label: AtomLabel {
                element: "N".to_owned(),
                isotope: Some("15".to_owned()),
                hydrogen_count: 2,
                charge_and_unpaired: Some("+".to_owned()),
            },
            alignment: LabelAlignment::Above,
            references: Vec::new(),
        });
        assert_eq!(stacked_boxes.len(), 5);
        assert!(stacked_boxes[0].y + stacked_boxes[0].height < base_bottom - 0.15);
        assert!(stacked_boxes[2].y + stacked_boxes[2].height < base_bottom - 0.15);
    }

    #[rstest]
    #[case::hydroxyl(AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 1, charge_and_unpaired: None })]
    #[case::amine(AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 2, charge_and_unpaired: None })]
    #[case::isotopic_methyl(AtomLabel { element: "C".to_owned(), isotope: Some("13".to_owned()), hydrogen_count: 3, charge_and_unpaired: None })]
    #[case::isotopic_ammonium(AtomLabel { element: "N".to_owned(), isotope: Some("15".to_owned()), hydrogen_count: 3, charge_and_unpaired: Some("+".to_owned()) })]
    #[case::anion(AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: Some("−".to_owned()) })]
    fn test_atom_label_box_horizontal_anchor(#[case] label: AtomLabel) {
        let position = Point2D::new(3.0, -1.0);
        let left_box = union_svg_boxes(&atom_label_mask_boxes(&AtomItem {
            position,
            label: label.clone(),
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        }));
        let right_box = union_svg_boxes(&atom_label_mask_boxes(&AtomItem {
            position,
            label: label.clone(),
            alignment: LabelAlignment::Right,
            references: Vec::new(),
        }));
        let bare_half =
            atom_label_advance(&label.element, TEXT_SIZE) / 2.0 + ATOM_LABEL_HORIZONTAL_CLEARANCE;

        assert!((left_box.width - right_box.width).abs() < 1.0e-12);
        assert!((left_box.height - right_box.height).abs() < 1.0e-12);
        assert!((left_box.y - right_box.y).abs() < 1.0e-12);
        assert!(((right_box.x + right_box.width - position.x) - bare_half).abs() < 1.0e-12);
        if label.isotope.is_none() {
            assert!(((position.x - left_box.x) - bare_half).abs() < 1.0e-12);
            assert!(
                ((position.x - left_box.x) - (right_box.x + right_box.width - position.x)).abs()
                    < 1.0e-12
            );
        }
    }

    #[rstest]
    #[case::nh(AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 1, charge_and_unpaired: None })]
    #[case::nh2_plus(AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 2, charge_and_unpaired: Some("+".to_owned()) })]
    #[case::isotopic_ch2(AtomLabel { element: "C".to_owned(), isotope: Some("13".to_owned()), hydrogen_count: 2, charge_and_unpaired: None })]
    #[case::isotopic_nh2_plus(AtomLabel { element: "N".to_owned(), isotope: Some("15".to_owned()), hydrogen_count: 2, charge_and_unpaired: Some("+".to_owned()) })]
    fn test_atom_label_box_vertical_stack(#[case] label: AtomLabel) {
        let position = Point2D::new(2.0, -3.0);
        let svg_y = -position.y;
        let above_atom = AtomItem {
            position,
            label: label.clone(),
            alignment: LabelAlignment::Above,
            references: Vec::new(),
        };
        let below_atom = AtomItem {
            position,
            label,
            alignment: LabelAlignment::Below,
            references: Vec::new(),
        };
        let above = union_svg_boxes(&atom_label_mask_boxes(&above_atom));
        let below = union_svg_boxes(&atom_label_mask_boxes(&below_atom));

        assert!((above.x - below.x).abs() < 1.0e-12);
        assert!((above.width - below.width).abs() < 1.0e-12);
        let above_up = svg_y - above.y;
        let above_down = above.y + above.height - svg_y;
        let below_up = svg_y - below.y;
        let below_down = below.y + below.height - svg_y;
        assert!(above_up > above_down + 0.35);
        assert!(below_down > below_up + 0.35);
        assert!(
            (above_down - (ATOM_LABEL_BASE_DEPTH + ATOM_LABEL_VERTICAL_CLEARANCE)).abs() < 1.0e-12
        );

        let above_metrics = AtomLabelMetrics::from_atom(&above_atom);
        let (primary_runs, stacked_runs, offset) = stacked_atom_rows(&above_atom, &above_metrics);
        for primary in &primary_runs {
            for stacked in &stacked_runs {
                if primary.x_offset < stacked.x_offset + stacked.width
                    && stacked.x_offset < primary.x_offset + primary.width
                {
                    let stacked_bottom = -offset + stacked.bottom;
                    assert!(stacked_bottom + ATOM_LABEL_STACK_ROW_GAP <= -primary.top + 1.0e-12);
                }
            }
        }
    }

    #[rstest]
    fn test_atom_label_box_vertical_without_hydrogens_matches_left() {
        let label = AtomLabel {
            element: "O".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: Some("−".to_owned()),
        };
        let position = Point2D::new(1.0, -2.0);
        let left = atom_label_mask_boxes(&AtomItem {
            position,
            label: label.clone(),
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        });
        let above = atom_label_mask_boxes(&AtomItem {
            position,
            label: label.clone(),
            alignment: LabelAlignment::Above,
            references: Vec::new(),
        });
        let below = atom_label_mask_boxes(&AtomItem {
            position,
            label,
            alignment: LabelAlignment::Below,
            references: Vec::new(),
        });

        let to_arrays = |boxes: &[SvgBox]| {
            boxes
                .iter()
                .map(|b| [b.x, b.y, b.width, b.height])
                .collect::<Vec<_>>()
        };
        assert_eq!(to_arrays(&above), to_arrays(&left));
        assert_eq!(to_arrays(&below), to_arrays(&left));
    }

    #[rstest]
    #[case::oxygen(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        (1612, 0), (1593, 0), false
    )]
    #[case::amine(
        AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 2, charge_and_unpaired: None },
        (3072, 1303), (2958, 1139), true
    )]
    #[case::chlorine(
        AtomLabel { element: "Cl".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        (1999, 0), (1934, 0), true
    )]
    #[case::fluorine(
        AtomLabel { element: "F".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        (1178, 0), (1251, 0), true
    )]
    #[case::descender(
        AtomLabel { element: "Mg".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        (3067, 0), (2845, 0), true
    )]
    #[case::isotope(
        AtomLabel { element: "C".to_owned(), isotope: Some("13".to_owned()), hydrogen_count: 0, charge_and_unpaired: None },
        (1430, 2606), (1479, 2278), true
    )]
    #[case::ammonium(
        AtomLabel { element: "N".to_owned(), isotope: None, hydrogen_count: 4, charge_and_unpaired: Some("+".to_owned()) },
        (3072, 3019), (2958, 2335), true
    )]
    #[case::anion(
        AtomLabel { element: "O".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: Some("−".to_owned()) },
        (1612, 1716), (1593, 1196), false
    )]
    #[case::diradical_cation(
        AtomLabel { element: "C".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: Some("(2•)+".to_owned()) },
        (1430, 5825), (1479, 4416), true
    )]
    #[case::widest_character(
        AtomLabel { element: "W".to_owned(), isotope: None, hydrogen_count: 0, charge_and_unpaired: None },
        (2025, 0), (1933, 0), false
    )]
    fn test_atom_label_box_reference_fonts(
        #[case] label: AtomLabel,
        #[case] dejavu_sans_units: (u32, u32),
        #[case] liberation_sans_units: (u32, u32),
        #[case] narrower_than_uniform: bool,
    ) {
        let base_chars = label.element.chars().count() + usize::from(label.hydrogen_count > 0);
        let script_chars = label.isotope.as_deref().map_or(0, |s| s.chars().count())
            + if label.hydrogen_count > 1 {
                label.hydrogen_count.to_string().chars().count()
            } else {
                0
            }
            + label
                .charge_and_unpaired
                .as_deref()
                .map_or(0, |s| s.chars().count());
        let atom = AtomItem {
            position: Point2D::new(0.0, 0.0),
            label,
            alignment: LabelAlignment::Left,
            references: Vec::new(),
        };
        let advance = |(base, script): (u32, u32)| {
            (f64::from(base) * TEXT_SIZE + f64::from(script) * SCRIPT_TEXT_SIZE)
                / ATOM_LABEL_FONT_UNITS_PER_EM
        };

        let width = union_svg_boxes(&atom_label_mask_boxes(&atom)).width;
        let max_reference = advance(dejavu_sans_units).max(advance(liberation_sans_units));
        let uniform_width = 0.8 * TEXT_SIZE * base_chars as f64
            + 0.8 * SCRIPT_TEXT_SIZE * script_chars as f64
            + 2.0 * ATOM_LABEL_HORIZONTAL_CLEARANCE;

        assert!(width + 1.0e-12 >= max_reference + 2.0 * ATOM_LABEL_HORIZONTAL_CLEARANCE);
        if narrower_than_uniform {
            assert!(width < uniform_width);
        }
    }

    #[rstest]
    fn test_render_atom_mask() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "N"] :bonds [[0 1 "1"]]}"#);
        let layout =
            MoleculeLayout::try_new(vec![Point2D::new(0.0, 0.0), Point2D::new(2.0, 0.0)]).unwrap();
        let depiction = depict(&molecule, &layout).unwrap();

        let svg = render(&depiction, &SvgConfig::default());
        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let mask = root
            .descendants()
            .find(|node| node.has_tag_name("mask"))
            .unwrap();
        let mask_children = mask
            .children()
            .filter(|node| node.is_element())
            .collect::<Vec<_>>();
        let groups = root
            .children()
            .filter(|node| node.has_tag_name("g"))
            .collect::<Vec<_>>();

        assert_eq!(mask.attribute("id"), Some(ATOM_LABEL_MASK_ID));
        assert_eq!(mask.attribute("maskUnits"), Some("userSpaceOnUse"));
        assert_eq!(mask.attribute("maskContentUnits"), Some("userSpaceOnUse"));
        assert_eq!(mask.attribute("mask-type"), Some("luminance"));
        assert_eq!(
            mask_children
                .iter()
                .map(|node| node.tag_name().name())
                .collect::<Vec<_>>(),
            ["rect", "rect", "rect"]
        );
        assert_eq!(mask_children[0].attribute("fill"), Some("white"));
        assert_eq!(mask_children[1].attribute("class"), Some("umol-atom-mask"));
        assert_eq!(
            mask_children[1].attribute("x"),
            Some("-0.36159228515624997")
        );
        assert_eq!(mask_children[1].attribute("y"), Some("-0.3980205078125"));
        assert_eq!(
            mask_children[1].attribute("width"),
            Some("0.7231845703124999")
        );
        assert_eq!(
            mask_children[1].attribute("height"),
            Some("0.7631708984375")
        );
        assert_eq!(mask_children[1].attribute("rx"), Some("0.22"));
        assert_eq!(mask_children[1].attribute("ry"), Some("0.22"));
        assert_eq!(mask_children[1].attribute("fill"), Some("black"));
        assert_eq!(mask_children[2].attribute("class"), Some("umol-atom-mask"));
        assert_eq!(mask_children[2].attribute("x"), Some("1.629427734375"));
        assert_eq!(mask_children[2].attribute("y"), Some("-0.3980205078125"));
        assert_eq!(
            mask_children[2].attribute("width"),
            Some("0.7411445312499999")
        );
        assert_eq!(
            mask_children[2].attribute("height"),
            Some("0.7631708984375")
        );
        assert_eq!(mask_children[2].attribute("rx"), Some("0.22"));
        assert_eq!(mask_children[2].attribute("ry"), Some("0.22"));
        assert_eq!(mask_children[2].attribute("fill"), Some("black"));
        assert_eq!(
            groups
                .iter()
                .map(|group| group.attribute("mask"))
                .collect::<Vec<_>>(),
            [Some("url(#umol-atom-label-mask)"), None, None]
        );
        assert_eq!(
            groups[0].attribute("data-umol-references"),
            Some("molecule/bond/0")
        );
        assert_eq!(
            groups[1].attribute("data-umol-references"),
            Some("molecule/atom/0")
        );
        assert_eq!(
            groups[2].attribute("data-umol-references"),
            Some("molecule/atom/1")
        );
        assert_eq!(
            groups[0].first_element_child().unwrap().attribute("stroke"),
            Some("currentColor")
        );
        assert_eq!(
            groups[1].first_element_child().unwrap().attribute("fill"),
            Some("currentColor")
        );
        assert_eq!(
            groups[2].first_element_child().unwrap().attribute("fill"),
            Some("currentColor")
        );
        assert_eq!(
            root.children()
                .filter(|node| node.has_tag_name("rect"))
                .collect::<Vec<_>>(),
            []
        );
    }

    #[rstest]
    #[case::single_element(
        r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0], [1.5, 0.866]],
        1
    )]
    #[case::amine(
        r#"{:atoms ["C" "C" "N#h2"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[0.0, 0.0], [1.0, 0.0], [1.5, 0.866]],
        2
    )]
    #[case::stacked_isotopic_ammonium(
        r#"{:atoms ["C" "N#i15#c+#h2" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#,
        &[[-0.866, -0.5], [0.0, 0.0], [0.866, -0.5]],
        5
    )]
    fn test_render_atom_mask_per_run(
        #[case] input: &str,
        #[case] positions: &[[f64; 2]],
        #[case] expected_rects: usize,
    ) {
        let molecule = mol_dsl!(input);
        let layout =
            MoleculeLayout::try_new(positions.iter().map(|&[x, y]| Point2D::new(x, y)).collect())
                .unwrap();
        let depiction = depict(&molecule, &layout).unwrap();

        let svg = render(&depiction, &SvgConfig::default());
        let document = Document::parse(&svg).unwrap();
        let mask_rects = document
            .root_element()
            .descendants()
            .filter(|node| node.attribute("class") == Some("umol-atom-mask"))
            .count();

        assert_eq!(mask_rects, expected_rects);
    }

    #[rstest]
    #[case::base(
        AtomLabel {
            element: "<&>\"'".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: None,
        },
        LabelAlignment::Left,
        r#"<text class="umol-atom" x="1" y="2" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor"><tspan class="umol-atom-base">&lt;&amp;&gt;&quot;&apos;</tspan></text>"#
    )]
    #[case::left_structured(
        AtomLabel {
            element: "C".to_owned(),
            isotope: Some("13".to_owned()),
            hydrogen_count: 2,
            charge_and_unpaired: Some("(2•)+".to_owned()),
        },
        LabelAlignment::Left,
        concat!(
            r#"<text class="umol-atom" x="0.08772802734374996" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">13</tspan>"#,
            r#"<tspan class="umol-atom-base">CH</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">(2•)+</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_hydroxyl(
        AtomLabel {
            element: "O".to_owned(),
            isotope: None,
            hydrogen_count: 1,
            charge_and_unpaired: None,
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.273126953125" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-base">O</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_isotopic_methyl(
        AtomLabel {
            element: "C".to_owned(),
            isotope: Some("13".to_owned()),
            hydrogen_count: 3,
            charge_and_unpaired: None,
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.2505922851562499" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">3</tspan>"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">13</tspan>"#,
            r#"<tspan class="umol-atom-base">C</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_isotopic_ammonium(
        AtomLabel {
            element: "N".to_owned(),
            isotope: Some("15".to_owned()),
            hydrogen_count: 3,
            charge_and_unpaired: Some("+".to_owned()),
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.259572265625" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">+</tspan>"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">3</tspan>"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">15</tspan>"#,
            r#"<tspan class="umol-atom-base">N</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_radical_methylene(
        AtomLabel {
            element: "C".to_owned(),
            isotope: None,
            hydrogen_count: 2,
            charge_and_unpaired: Some("•".to_owned()),
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.2505922851562499" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">•</tspan>"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            r#"<tspan class="umol-atom-base">C</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_anion(
        AtomLabel {
            element: "O".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: Some("−".to_owned()),
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.273126953125" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">−</tspan>"#,
            r#"<tspan class="umol-atom-base">O</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_silyl(
        AtomLabel {
            element: "Si".to_owned(),
            isotope: None,
            hydrogen_count: 3,
            charge_and_unpaired: None,
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="1.3278540039062499" y="2" text-anchor="end" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">3</tspan>"#,
            r#"<tspan class="umol-atom-base">Si</tspan>"#,
            "</text>",
        )
    )]
    #[case::right_plain_element(
        AtomLabel {
            element: "Cl".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: None,
        },
        LabelAlignment::Right,
        r#"<text class="umol-atom" x="1" y="2" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor"><tspan class="umol-atom-base">Cl</tspan></text>"#
    )]
    #[case::right_isotopic_anion(
        AtomLabel {
            element: "O".to_owned(),
            isotope: Some("18".to_owned()),
            hydrogen_count: 0,
            charge_and_unpaired: Some("−".to_owned()),
        },
        LabelAlignment::Right,
        concat!(
            r#"<text class="umol-atom" x="0.06519335937499993" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">18</tspan>"#,
            r#"<tspan class="umol-atom-base">O</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">−</tspan>"#,
            "</text>",
        )
    )]
    #[case::above_nh(
        AtomLabel {
            element: "N".to_owned(),
            isotope: None,
            hydrogen_count: 1,
            charge_and_unpaired: None,
        },
        LabelAlignment::Above,
        concat!(
            r#"<text class="umol-atom" x="1" y="2" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor"><tspan class="umol-atom-base">N</tspan></text>"#,
            r#"<text class="umol-atom" x="1" y="1.23" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor"><tspan class="umol-atom-base">H</tspan></text>"#,
        )
    )]
    #[case::above_nh2_plus(
        AtomLabel {
            element: "N".to_owned(),
            isotope: None,
            hydrogen_count: 2,
            charge_and_unpaired: Some("+".to_owned()),
        },
        LabelAlignment::Above,
        concat!(
            r#"<text class="umol-atom" x="0.7404277343750001" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">N</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">+</tspan>"#,
            "</text>",
            r#"<text class="umol-atom" x="0.739072265625" y="0.9383398437499999" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            "</text>",
        )
    )]
    #[case::above_isotopic_ch2(
        AtomLabel {
            element: "C".to_owned(),
            isotope: Some("13".to_owned()),
            hydrogen_count: 2,
            charge_and_unpaired: None,
        },
        LabelAlignment::Above,
        concat!(
            r#"<text class="umol-atom" x="0.08772802734374996" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">13</tspan>"#,
            r#"<tspan class="umol-atom-base">C</tspan>"#,
            "</text>",
            r#"<text class="umol-atom" x="0.739072265625" y="1.177275390625" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            "</text>",
        )
    )]
    #[case::above_isotopic_nh2_plus(
        AtomLabel {
            element: "N".to_owned(),
            isotope: Some("15".to_owned()),
            hydrogen_count: 2,
            charge_and_unpaired: Some("+".to_owned()),
        },
        LabelAlignment::Above,
        concat!(
            r#"<text class="umol-atom" x="0.07874804687500003" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-left-superscript" font-size="0.52" baseline-shift="super">15</tspan>"#,
            r#"<tspan class="umol-atom-base">N</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">+</tspan>"#,
            "</text>",
            r#"<text class="umol-atom" x="0.739072265625" y="0.9383398437499999" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            "</text>",
        )
    )]
    #[case::below_nh2_plus(
        AtomLabel {
            element: "N".to_owned(),
            isotope: None,
            hydrogen_count: 2,
            charge_and_unpaired: Some("+".to_owned()),
        },
        LabelAlignment::Below,
        concat!(
            r#"<text class="umol-atom" x="0.7404277343750001" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">N</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">+</tspan>"#,
            "</text>",
            r#"<text class="umol-atom" x="0.739072265625" y="2.77" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">H</tspan>"#,
            r#"<tspan class="umol-atom-right-subscript" font-size="0.52" baseline-shift="sub">2</tspan>"#,
            "</text>",
        )
    )]
    #[case::above_without_hydrogens(
        AtomLabel {
            element: "O".to_owned(),
            isotope: None,
            hydrogen_count: 0,
            charge_and_unpaired: Some("−".to_owned()),
        },
        LabelAlignment::Above,
        concat!(
            r#"<text class="umol-atom" x="0.726873046875" y="2" text-anchor="start" dominant-baseline="central" font-family="sans-serif" font-size="0.694" fill="currentColor">"#,
            r#"<tspan class="umol-atom-base">O</tspan>"#,
            r#"<tspan class="umol-atom-right-superscript" font-size="0.52" baseline-shift="super">−</tspan>"#,
            "</text>",
        )
    )]
    fn test_render_atom(
        #[case] label: AtomLabel,
        #[case] alignment: LabelAlignment,
        #[case] expected: &str,
    ) {
        let atom = AtomItem {
            position: Point2D::new(1.0, -2.0),
            label,
            alignment,
            references: Vec::new(),
        };
        let mut output = String::new();

        render_atom(&mut output, &atom);

        assert_eq!(output, expected);
    }

    #[rstest]
    #[case::single(
        1,
        DoubleBondAlignment::default(),
        r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#
    )]
    #[case::double_centered(
        2,
        DoubleBondAlignment::default(),
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0.09" x2="1" y2="0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="-0.09" x2="1" y2="-0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_centered_extended_start(
        2,
        DoubleBondAlignment::Centered {
            left_start: -1.0,
            left_end: 0.0,
            right_start: -1.0,
            right_end: 0.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="-0.09" y1="0.09" x2="1" y2="0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="-0.09" y1="-0.09" x2="1" y2="-0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_centered_trimmed_end(
        2,
        DoubleBondAlignment::Centered {
            left_start: 0.0,
            left_end: 1.0,
            right_start: 0.0,
            right_end: 0.5,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0.09" x2="0.955" y2="0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="-0.09" x2="0.91" y2="-0.09" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_offset_left_untrimmed(
        2,
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 0.0,
            trim_end: 0.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="-0.18" x2="1" y2="-0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_offset_right_untrimmed(
        2,
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Right,
            trim_start: 0.0,
            trim_end: 0.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="0.18" x2="1" y2="0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_offset_left_start_trim(
        2,
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0,
            trim_end: 0.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0.18" y1="-0.18" x2="1" y2="-0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::double_offset_right_end_trim(
        2,
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Right,
            trim_start: 0.0,
            trim_end: 1.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="0.18" x2="0.8200000000000001" y2="0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    #[case::triple_ignores_offset(
        3,
        DoubleBondAlignment::Offset {
            side: DoubleBondSide::Left,
            trim_start: 1.0,
            trim_end: 1.0,
        },
        concat!(
            r#"<line class="umol-bond" x1="0" y1="0.18" x2="1" y2="0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="0" x2="1" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-bond" x1="0" y1="-0.18" x2="1" y2="-0.18" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    fn test_render_bond(
        #[case] line_count: u8,
        #[case] double_alignment: DoubleBondAlignment,
        #[case] expected: &str,
    ) {
        let bond = BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(1.0, 0.0),
            line_count,
            double_alignment,
            references: Vec::new(),
        };
        let mut output = String::new();

        render_bond(&mut output, &bond);

        assert_eq!(output, expected);
    }

    fn parse_rendered_bond_lines(bond: &BondItem) -> Vec<(f64, f64, f64, f64)> {
        let mut output = String::from("<g>");
        render_bond(&mut output, bond);
        output.push_str("</g>");
        let document = Document::parse(&output).unwrap();
        document
            .root_element()
            .children()
            .filter(|node| node.has_tag_name("line"))
            .map(|line| {
                (
                    line.attribute("x1").unwrap().parse::<f64>().unwrap(),
                    line.attribute("y1").unwrap().parse::<f64>().unwrap(),
                    line.attribute("x2").unwrap().parse::<f64>().unwrap(),
                    line.attribute("y2").unwrap().parse::<f64>().unwrap(),
                )
            })
            .collect()
    }

    #[rstest]
    #[case::angle_60(60.0_f64, DoubleBondSide::Left)]
    #[case::angle_108(108.0_f64, DoubleBondSide::Left)]
    #[case::angle_120(120.0_f64, DoubleBondSide::Right)]
    fn test_render_bond_offset_miter_angle(
        #[case] angle_degrees: f64,
        #[case] side: DoubleBondSide,
    ) {
        let trim = 1.0 / (angle_degrees.to_radians() / 2.0).tan();
        let bond = BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(1.0, 0.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Offset {
                side,
                trim_start: trim,
                trim_end: trim,
            },
            references: Vec::new(),
        };

        let lines = parse_rendered_bond_lines(&bond);
        let expected_y = match side {
            DoubleBondSide::Left => -BOND_GAP,
            DoubleBondSide::Right => BOND_GAP,
        };
        let expected_trim = trim * BOND_GAP;

        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], (0.0, 0.0, 1.0, 0.0));
        assert!((lines[1].0 - expected_trim).abs() < 1.0e-12);
        assert!((lines[1].1 - expected_y).abs() < 1.0e-12);
        assert!((lines[1].2 - (1.0 - expected_trim)).abs() < 1.0e-12);
        assert!((lines[1].3 - expected_y).abs() < 1.0e-12);

        let start_bisector = lines[1].1.abs().atan2(lines[1].0).to_degrees();
        let end_bisector = lines[1].3.abs().atan2(1.0 - lines[1].2).to_degrees();
        assert!((start_bisector - angle_degrees / 2.0).abs() < 1.0e-11);
        assert!((end_bisector - angle_degrees / 2.0).abs() < 1.0e-11);
    }

    #[rstest]
    #[case::short_bond_acute_miter(0.3, 1.0 / 30.0_f64.to_radians().tan(), 1.0 / 30.0_f64.to_radians().tan(), 0.12, 0.18)]
    #[case::infinite_miter(1.0, f64::INFINITY, f64::INFINITY, 0.4, 0.6)]
    #[case::negative_and_nan_miter(1.0, -2.0, f64::NAN, 0.0, 1.0)]
    fn test_render_bond_offset_trim_clamp(
        #[case] length: f64,
        #[case] trim_start: f64,
        #[case] trim_end: f64,
        #[case] expected_x1: f64,
        #[case] expected_x2: f64,
    ) {
        let bond = BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(length, 0.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start,
                trim_end,
            },
            references: Vec::new(),
        };

        let lines = parse_rendered_bond_lines(&bond);

        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], (0.0, 0.0, length, 0.0));
        assert!((lines[1].0 - expected_x1).abs() < 1.0e-12);
        assert!((lines[1].1 - (-BOND_GAP)).abs() < 1.0e-12);
        assert!((lines[1].2 - expected_x2).abs() < 1.0e-12);
        assert!((lines[1].3 - (-BOND_GAP)).abs() < 1.0e-12);
        assert!(lines[1].2 > lines[1].0);
    }

    #[rstest]
    fn test_render_bond_offset_zero_length() {
        let bond = BondItem {
            start: Point2D::new(1.5, -2.5),
            end: Point2D::new(1.5, -2.5),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start: 1.0,
                trim_end: 1.0,
            },
            references: Vec::new(),
        };

        let lines = parse_rendered_bond_lines(&bond);

        assert_eq!(lines, vec![(1.5, 2.5, 1.5, 2.5), (1.5, 2.5, 1.5, 2.5)]);
    }

    #[rstest]
    fn test_render_bond_offset_reversal() {
        let forward = BondItem {
            start: Point2D::new(1.0, 2.0),
            end: Point2D::new(4.0, 6.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Offset {
                side: DoubleBondSide::Left,
                trim_start: 0.6,
                trim_end: 0.0,
            },
            references: Vec::new(),
        };
        let reversed = BondItem {
            start: forward.end,
            end: forward.start,
            line_count: 2,
            double_alignment: DoubleBondAlignment::Offset {
                side: DoubleBondSide::Right,
                trim_start: 0.0,
                trim_end: 0.6,
            },
            references: Vec::new(),
        };

        let forward_lines = parse_rendered_bond_lines(&forward);
        let reversed_lines = parse_rendered_bond_lines(&reversed);

        assert_eq!(forward_lines.len(), 2);
        assert_eq!(reversed_lines.len(), 2);
        for (fwd, rev) in forward_lines.iter().zip(reversed_lines.iter()) {
            assert!((fwd.0 - rev.2).abs() < 1.0e-12);
            assert!((fwd.1 - rev.3).abs() < 1.0e-12);
            assert!((fwd.2 - rev.0).abs() < 1.0e-12);
            assert!((fwd.3 - rev.1).abs() < 1.0e-12);
        }
    }

    #[rstest]
    #[case::ketone_120(120.0_f64)]
    #[case::five_ring_135(135.0_f64)]
    #[case::cyclopropanone_150(150.0_f64)]
    #[case::acute_60(60.0_f64)]
    fn test_render_bond_centered_join_angle(#[case] angle_degrees: f64) {
        let radians = angle_degrees.to_radians();
        let cot = radians.cos() / radians.sin();
        let bond = BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(1.0, 0.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Centered {
                left_start: cot,
                left_end: 0.0,
                right_start: cot,
                right_end: 0.0,
            },
            references: Vec::new(),
        };

        let lines = parse_rendered_bond_lines(&bond);
        let half_gap = BOND_GAP / 2.0;

        assert_eq!(lines.len(), 2);
        for (x1, y1, x2, y2) in lines {
            assert!((x2 - 1.0).abs() < 1.0e-12);
            assert!((y2.abs() - half_gap).abs() < 1.0e-12);
            let actual_angle = y1.abs().atan2(x1).to_degrees();
            assert!((actual_angle - angle_degrees).abs() < 1.0e-11);
        }
    }

    #[rstest]
    #[case::extreme_extension(1.0, -5.0, -5.0, -0.18, 1.18)]
    #[case::infinite_extension_and_trim(1.0, f64::NEG_INFINITY, f64::INFINITY, -0.18, 0.6)]
    #[case::nan_factors(1.0, f64::NAN, f64::NAN, 0.0, 1.0)]
    fn test_render_bond_centered_clamp(
        #[case] length: f64,
        #[case] start_factor: f64,
        #[case] end_factor: f64,
        #[case] expected_x1: f64,
        #[case] expected_x2: f64,
    ) {
        let bond = BondItem {
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(length, 0.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Centered {
                left_start: start_factor,
                left_end: end_factor,
                right_start: start_factor,
                right_end: end_factor,
            },
            references: Vec::new(),
        };

        let lines = parse_rendered_bond_lines(&bond);

        assert_eq!(lines.len(), 2);
        for (x1, _, x2, _) in lines {
            assert!((x1 - expected_x1).abs() < 1.0e-12);
            assert!((x2 - expected_x2).abs() < 1.0e-12);
            assert!(x2 > x1);
        }
    }

    #[rstest]
    fn test_render_bond_centered_reversal() {
        let forward = BondItem {
            start: Point2D::new(1.0, 2.0),
            end: Point2D::new(4.0, 6.0),
            line_count: 2,
            double_alignment: DoubleBondAlignment::Centered {
                left_start: -1.0,
                left_end: 0.4,
                right_start: -0.5,
                right_end: 0.0,
            },
            references: Vec::new(),
        };
        let reversed = BondItem {
            start: forward.end,
            end: forward.start,
            line_count: 2,
            double_alignment: DoubleBondAlignment::Centered {
                left_start: 0.0,
                left_end: -0.5,
                right_start: 0.4,
                right_end: -1.0,
            },
            references: Vec::new(),
        };

        let forward_lines = parse_rendered_bond_lines(&forward);
        let reversed_lines = parse_rendered_bond_lines(&reversed);

        assert_eq!(forward_lines.len(), 2);
        assert_eq!(reversed_lines.len(), 2);
        assert!((forward_lines[0].0 - reversed_lines[1].2).abs() < 1.0e-12);
        assert!((forward_lines[0].1 - reversed_lines[1].3).abs() < 1.0e-12);
        assert!((forward_lines[0].2 - reversed_lines[1].0).abs() < 1.0e-12);
        assert!((forward_lines[0].3 - reversed_lines[1].1).abs() < 1.0e-12);
        assert!((forward_lines[1].0 - reversed_lines[0].2).abs() < 1.0e-12);
        assert!((forward_lines[1].1 - reversed_lines[0].3).abs() < 1.0e-12);
        assert!((forward_lines[1].2 - reversed_lines[0].0).abs() < 1.0e-12);
        assert!((forward_lines[1].3 - reversed_lines[0].1).abs() < 1.0e-12);
    }

    #[rstest]
    #[case::unit(1.0, 1.0)]
    #[case::short_wedge(0.4, 1.0)]
    #[case::short_bond(1.0, 0.1)]
    fn test_hashed_wedge_segment_clearance(#[case] length: f64, #[case] bond_length: f64) {
        let axis = Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(0.0, length));
        for degrees in -150..=150 {
            let direction = Vector2D::from_angle(f64::from(degrees).to_radians()).left_normal();
            let bond = Segment2D::new(axis.end, axis.end + direction * bond_length);
            let span = hashed_wedge_segment(axis, bond.end);
            let half_bar = Vector2D::new(0.083, 0.0);
            let last = Segment2D::new(span.end - half_bar, span.end + half_bar);

            assert_eq!(span.start, axis.start);
            assert!(axis.contains_point(span.end, 1.0e-12));
            assert!(span.length() > 2.0 * 0.042);
            let separation = (span.length() / 2.0).min(0.084);
            assert!(!last.intersects(bond, separation - 1.0e-12), "{degrees}°");
        }
    }

    #[rstest]
    #[case::zero_length(0.0, Point2D::new(0.5, 0.866))]
    #[case::crowded(0.1, Point2D::new(0.6, 0.866))]
    #[case::folded(1.0, Point2D::new(0.0, 0.0))]
    fn test_hashed_wedge_segment_degenerate(#[case] length: f64, #[case] end: Point2D) {
        let axis = Segment2D::new(Point2D::new(0.0, 0.0), Point2D::new(length, 0.0));

        assert_eq!(hashed_wedge_segment(axis, end), axis);
    }

    #[rstest]
    #[case::solid(
        WedgeKind::Solid,
        r#"<polygon class="umol-wedge-solid" points="0,-0.021 1,-0.104 1,0.104 0,0.021" fill="currentColor"/>"#
    )]
    #[case::hashed(
        WedgeKind::Hashed,
        concat!(
            r#"<line class="umol-wedge-hash" x1="0" y1="0" x2="0" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="0.16666666666666666" y1="-0.013833333333333333" x2="0.16666666666666666" y2="0.013833333333333333" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="0.3333333333333333" y1="-0.027666666666666662" x2="0.3333333333333333" y2="0.027666666666666662" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="0.5" y1="-0.041499999999999995" x2="0.5" y2="0.041499999999999995" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="0.6666666666666666" y1="-0.05533333333333332" x2="0.6666666666666666" y2="0.05533333333333332" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="0.8333333333333334" y1="-0.06916666666666667" x2="0.8333333333333334" y2="0.06916666666666667" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<line class="umol-wedge-hash" x1="1" y1="-0.08299999999999999" x2="1" y2="0.08299999999999999" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
        )
    )]
    fn test_render_wedge(#[case] kind: WedgeKind, #[case] expected_glyph: &str) {
        let item = DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(0.0, 0.0),
            base: Point2D::new(1.0, 0.0),
            continuation: None,
            kind,
            references: vec![DepictionReference::Molecule(Entity::Bond(BondId(3)))],
        });
        let mut output = String::new();

        render_item(&mut output, &item, &SvgConfig::default(), true, None);

        assert_eq!(
            output,
            format!(
                r#"<g data-umol-item="wedge" data-umol-references="molecule/bond/3" mask="url(#umol-atom-label-mask)">{expected_glyph}</g>
"#
            )
        );
    }

    #[rstest]
    #[case::zero_length(0.0, None, 3, 0.0)]
    #[case::short_bridged(0.4, None, 3, 0.4)]
    #[case::unit(1.0, None, 7, 1.0)]
    #[case::elongated(2.0, None, 12, 2.0)]
    #[case::unit_bend(1.0, Some(Point2D::new(1.5, 0.866)), 6, 0.916)]
    #[case::long_bend(2.0, Some(Point2D::new(2.5, -0.866)), 12, 1.916)]
    #[case::short_bend(0.18, Some(Point2D::new(0.68, 0.866)), 3, 0.12)]
    #[case::short_acute(0.3, Some(Point2D::new(-0.4, 0.7)), 3, 0.12711565696503835)]
    #[case::acute_left(1.0, Some(Point2D::new(0.4, 0.8)), 6, 0.83275)]
    #[case::acute_right(1.0, Some(Point2D::new(0.4, -0.8)), 6, 0.83275)]
    #[case::short_continuation(1.0, Some(Point2D::new(0.97, 0.04)), 6, 0.886)]
    fn test_render_wedge_hashed_spacing(
        #[case] length: f64,
        #[case] continuation: Option<Point2D>,
        #[case] expected_count: usize,
        #[case] last_center: f64,
    ) {
        let wedge = WedgeItem {
            tip: Point2D::new(0.0, 0.0),
            base: Point2D::new(length, 0.0),
            continuation,
            kind: WedgeKind::Hashed,
            references: Vec::new(),
        };
        let mut output = String::from("<g>");
        render_wedge(&mut output, &wedge, None);
        output.push_str("</g>");
        let document = Document::parse(&output).unwrap();
        let bars = document
            .root_element()
            .children()
            .filter(|node| node.has_tag_name("line"))
            .map(|line| {
                assert_eq!(line.attribute("stroke-linecap"), Some("round"));
                assert_eq!(line.attribute("stroke-width"), Some("0.042"));
                let coordinate = |name: &str| line.attribute(name).unwrap().parse::<f64>().unwrap();
                Segment2D::new(
                    Point2D::new(coordinate("x1"), -coordinate("y1")),
                    Point2D::new(coordinate("x2"), -coordinate("y2")),
                )
            })
            .collect::<Vec<_>>();

        assert_eq!(bars.len(), expected_count);
        for (index, bar) in bars.iter().enumerate() {
            let fraction = index as f64 / (expected_count - 1) as f64;
            let x = last_center * fraction;
            let half = if length == 0.0 { 0.0 } else { 0.083 * fraction };
            assert!(approx_eq!(f64, bar.start.x, x, epsilon = 1e-12));
            assert!(approx_eq!(f64, bar.start.y, half, epsilon = 1e-12));
            assert!(approx_eq!(f64, bar.end.x, x, epsilon = 1e-12));
            assert!(approx_eq!(f64, bar.end.y, -half, epsilon = 1e-12));
        }
        if let Some(end) = continuation {
            let bond = Segment2D::new(wedge.base, end);
            let last = bars.last().unwrap();
            let bar_spacing = last_center / (expected_count - 1) as f64;
            assert!(!last.intersects(bond, 0.042));
            let separation = last
                .distance_squared_to_point(bond.start)
                .min(last.distance_squared_to_point(bond.end))
                .min(bond.distance_squared_to_point(last.start))
                .min(bond.distance_squared_to_point(last.end))
                .sqrt();
            assert!(approx_eq!(
                f64,
                separation,
                bar_spacing.min(0.084),
                epsilon = 1e-12
            ));
        }
    }

    fn parse_svg_polygon_points(points: &str) -> Vec<Point2D> {
        points
            .split_whitespace()
            .map(|pair| {
                let (x, y) = pair.split_once(',').unwrap();
                Point2D::new(x.parse::<f64>().unwrap(), -y.parse::<f64>().unwrap())
            })
            .collect()
    }

    #[rstest]
    #[case::forward(
        r#"{:atoms ["C#h" "C#h2" "O" "C#h2" "C#h3"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#
    )]
    #[case::reversed(
        r#"{:atoms ["C#h" "C#h2" "O" "C#h2" "C#h3"]
            :bonds [[4 3 "1"] [0 1 "1"] [1 2 "1"] [2 0 "1"] [3 0 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 [:h 0]] :attrs "Th0"}]}"#
    )]
    fn test_render_solid_wedge_continuation(#[case] input: &str, #[values(-1.0, 1.0)] turn: f64) {
        let molecule = mol_dsl!(input);
        let base = Point2D::new(0.0, 1.0);
        let outgoing = Vector2D::new(-turn * 3.0_f64.sqrt() / 2.0, 0.5);
        let layout = MoleculeLayout::try_new(vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(-0.5, -0.866),
            Point2D::new(0.5, -0.866),
            base,
            base + outgoing,
        ])
        .unwrap();
        let svg = depict(&molecule, &layout).unwrap().render_svg();
        let document = Document::parse(&svg).unwrap();
        let wedge = document
            .descendants()
            .find(|node| node.attribute("class") == Some("umol-wedge-solid"))
            .unwrap();
        let points = parse_svg_polygon_points(wedge.attribute("points").unwrap());
        let [tip_left, left, overlap, right, tip_right] = points.as_slice() else {
            panic!("expected two tapered sides joined across the stroke, got {points:?}");
        };

        for (sign, tip, corner) in [(1.0, tip_left, left), (-1.0, tip_right, right)] {
            assert!(approx_eq!(f64, tip.x, -sign * 0.021, epsilon = 1e-12));
            assert!(approx_eq!(f64, tip.y, 0.0, epsilon = 1e-12));
            let side_x = -sign * (0.021 + 0.083 * corner.y);
            let offset = outgoing.cross(*corner - base);
            assert!(approx_eq!(f64, corner.x, side_x, epsilon = 1e-12));
            assert!(approx_eq!(f64, offset, sign * 0.021, epsilon = 1e-12));
        }
        let outer_start = base - outgoing.left_normal() * (turn * 0.021);
        assert!(approx_eq!(f64, overlap.x, outer_start.x, epsilon = 1e-12));
        assert!(approx_eq!(f64, overlap.y, outer_start.y, epsilon = 1e-12));
    }

    #[rstest]
    #[case::zero_wedge(0.0, Point2D::new(0.5, 0.866))]
    #[case::zero_bond(1.0, Point2D::new(0.0, 0.0))]
    #[case::straight(1.0, Point2D::new(1.0, 0.0))]
    #[case::folded(1.0, Point2D::new(-1.0, 0.0))]
    #[case::parallel_side(1.0, Point2D::new(1.0, 0.083))]
    #[case::shallow_turn(1.0, Point2D::new(1.0, 0.2))]
    #[case::past_bond_end(1.0, Point2D::new(0.0, 0.05))]
    #[case::past_wedge_tip(0.015, Point2D::new(0.0, 1.0))]
    fn test_solid_wedge_join_polygons_degenerate(#[case] length: f64, #[case] end: Point2D) {
        let items = [DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(-length, 0.0),
            base: Point2D::new(0.0, 0.0),
            continuation: Some(end),
            kind: WedgeKind::Solid,
            references: Vec::new(),
        })];

        assert_eq!(solid_wedge_join_polygons(&items), [None]);
    }

    #[rstest]
    fn test_solid_wedge_bond_polygon_bevel() {
        let base = Point2D::new(0.0, 0.0);
        let end = Point2D::new(-3.0_f64.sqrt() / 2.0, 0.5);

        let points = solid_wedge_bond_polygon(Point2D::new(-1.0, 0.0), base, end).unwrap();

        assert!(approx_eq!(f64, points[3].x, 0.0, epsilon = 1e-12));
        assert!(approx_eq!(f64, points[3].y, -0.104, epsilon = 1e-12));
        let outer_start = Point2D::new(0.0105, 0.021 * 3.0_f64.sqrt() / 2.0);
        assert!(approx_eq!(f64, points[2].x, outer_start.x, epsilon = 1e-12));
        assert!(approx_eq!(f64, points[2].y, outer_start.y, epsilon = 1e-12));
        let offset = (end - base).cross(points[1] - base);
        assert!(approx_eq!(f64, offset, 0.021, epsilon = 1e-12));
    }

    #[rstest]
    #[case::unit(1.0, 1.0)]
    #[case::short_wedge(0.35, 1.0)]
    #[case::short_bond(1.0, 0.2)]
    fn test_solid_wedge_join_polygons_bends(#[case] length: f64, #[case] bond_length: f64) {
        let base = Point2D::new(0.0, 0.0);
        for degrees in 1..180 {
            let direction = Vector2D::from_angle(f64::from(degrees).to_radians());
            let items = [DepictionItem::Wedge(WedgeItem {
                tip: Point2D::new(-length, 0.0),
                base,
                continuation: Some(base + direction * bond_length),
                kind: WedgeKind::Solid,
                references: Vec::new(),
            })];
            let polygons = solid_wedge_join_polygons(&items);
            let Some(points) = &polygons[0] else {
                assert!(!(45..=135).contains(&degrees), "{degrees}°");
                continue;
            };
            assert!(!polygon::self_intersects(points, 1.0e-12), "{degrees}°");
            assert!(polygon::contains_point(points, base, 1.0e-12), "{degrees}°");
            for point in &points[1..points.len() - 1] {
                assert!(point.x > -length);
                assert!((*point - base).dot(direction) < bond_length);
                assert!((*point - base).length() <= MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH);
            }
        }
    }

    #[rstest]
    #[case::norbornanol_obtuse_apex(
        Point2D::new(-1.0, 0.0),
        Point2D::new(1.0, 0.0),
        Point2D::new(0.0, 0.25)
    )]
    #[case::right_angle_apex(
        Point2D::new(-1.0, 0.0),
        Point2D::new(1.0, 0.0),
        Point2D::new(0.0, 1.0)
    )]
    #[case::acute_60_apex(
        Point2D::new(-0.5, 0.0),
        Point2D::new(0.5, 0.0),
        Point2D::new(0.0, 0.866)
    )]
    #[case::collinear_180_apex(
        Point2D::new(-1.0, 0.0),
        Point2D::new(1.0, 0.0),
        Point2D::new(0.0, 0.0)
    )]
    fn test_render_solid_wedge_shared_base_join(
        #[case] first_tip: Point2D,
        #[case] second_tip: Point2D,
        #[case] apex: Point2D,
    ) {
        let items = vec![
            DepictionItem::Wedge(WedgeItem {
                tip: first_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: vec![DepictionReference::Molecule(Entity::Bond(BondId(0)))],
            }),
            DepictionItem::Wedge(WedgeItem {
                tip: second_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: vec![DepictionReference::Molecule(Entity::Bond(BondId(1)))],
            }),
        ];
        let polygons = solid_wedge_join_polygons(&items);
        let first = polygons[0].as_deref().unwrap();
        let second = polygons[1].as_deref().unwrap();

        assert_eq!(first.len(), 4);
        assert_eq!(second.len(), 4);
        assert!(first[1].distance_squared(second[2]) < 1.0e-22);
        assert!(first[2].distance_squared(second[1]) < 1.0e-22);
        assert!((first[1] - apex).length() <= MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH + 1.0e-12);
        assert!((first[2] - apex).length() <= MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH + 1.0e-12);

        let mut svg_first = String::new();
        let mut svg_second = String::new();
        render_item(
            &mut svg_first,
            &items[0],
            &SvgConfig::default(),
            false,
            Some(first),
        );
        render_item(
            &mut svg_second,
            &items[1],
            &SvgConfig::default(),
            false,
            Some(second),
        );
        let doc_first = Document::parse(&svg_first).unwrap();
        let doc_second = Document::parse(&svg_second).unwrap();
        assert_eq!(
            doc_first.root_element().attribute("data-umol-references"),
            Some("molecule/bond/0")
        );
        assert_eq!(
            doc_second.root_element().attribute("data-umol-references"),
            Some("molecule/bond/1")
        );
        let rendered_first = parse_svg_polygon_points(
            doc_first
                .root_element()
                .first_element_child()
                .unwrap()
                .attribute("points")
                .unwrap(),
        );
        let rendered_second = parse_svg_polygon_points(
            doc_second
                .root_element()
                .first_element_child()
                .unwrap()
                .attribute("points")
                .unwrap(),
        );
        assert!(rendered_first[1].distance_squared(rendered_second[2]) < 1.0e-22);
        assert!(rendered_first[2].distance_squared(rendered_second[1]) < 1.0e-22);
    }

    #[rstest]
    fn test_render_solid_wedge_ultra_acute_bevel() {
        let half_angle = 10.0_f64.to_radians();
        let apex = Point2D::new(0.0, 0.0);
        let first_tip = Point2D::new(-half_angle.sin(), -half_angle.cos());
        let second_tip = Point2D::new(half_angle.sin(), -half_angle.cos());
        let items = vec![
            DepictionItem::Wedge(WedgeItem {
                tip: first_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: Vec::new(),
            }),
            DepictionItem::Wedge(WedgeItem {
                tip: second_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: Vec::new(),
            }),
        ];

        let polygons = solid_wedge_join_polygons(&items);
        let first = polygons[0].as_deref().unwrap();
        let second = polygons[1].as_deref().unwrap();
        let miter_limit = MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH;

        assert_eq!(first.len(), 5);
        assert_eq!(second.len(), 5);
        assert!(first[2].distance_squared(second[2]) < 1.0e-22);
        assert!(first[3].distance_squared(second[1]) < 1.0e-22);
        assert!((first[1].y - miter_limit).abs() < 1.0e-12);
        assert!((first[2].y - miter_limit).abs() < 1.0e-12);
        assert!((second[3].y - miter_limit).abs() < 1.0e-12);
    }

    #[rstest]
    fn test_render_solid_wedge_unequal_antiparallel_inner_join() {
        let taper_a = (WEDGE_BASE_HALF_WIDTH - WEDGE_TIP_HALF_WIDTH).atan2(1.0);
        let taper_b = (WEDGE_BASE_HALF_WIDTH - WEDGE_TIP_HALF_WIDTH).atan2(0.5);
        let bend = taper_a + taper_b;
        let apex = Point2D::new(0.0, 0.0);
        let first_tip = Point2D::new(-1.0, 0.0);
        let second_tip = Point2D::new(0.5 * bend.cos(), -0.5 * bend.sin());
        let items = vec![
            DepictionItem::Wedge(WedgeItem {
                tip: first_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: Vec::new(),
            }),
            DepictionItem::Wedge(WedgeItem {
                tip: second_tip,
                base: apex,
                continuation: None,
                kind: WedgeKind::Solid,
                references: Vec::new(),
            }),
        ];

        let polygons = solid_wedge_join_polygons(&items);
        let first = polygons[0].as_deref().unwrap();
        let second = polygons[1].as_deref().unwrap();
        let miter_limit = MAX_WEDGE_MITER * WEDGE_BASE_HALF_WIDTH;

        assert_eq!(first.len(), 5);
        assert_eq!(second.len(), 5);
        assert!(first[1].distance_squared(second[3]) < 1.0e-22);
        assert!(first[2].distance_squared(second[2]) < 1.0e-22);
        for &vertex in &first[1..first.len() - 1] {
            assert!((vertex - apex).length() <= miter_limit + 1.0e-12);
        }
        for &vertex in &second[1..second.len() - 1] {
            assert!((vertex - apex).length() <= miter_limit + 1.0e-12);
        }
    }

    #[rstest]
    #[case::isolated(vec![
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(-1.0, 0.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Solid,
            references: Vec::new(),
        }),
    ])]
    #[case::solid_and_hashed(vec![
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(-1.0, 0.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Solid,
            references: Vec::new(),
        }),
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(1.0, 0.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Hashed,
            references: Vec::new(),
        }),
    ])]
    #[case::three_solid_at_one_base(vec![
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(-1.0, 0.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Solid,
            references: Vec::new(),
        }),
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(1.0, 0.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Solid,
            references: Vec::new(),
        }),
        DepictionItem::Wedge(WedgeItem {
            tip: Point2D::new(0.0, -1.0),
            base: Point2D::new(0.0, 0.5),
            continuation: None,
            kind: WedgeKind::Solid,
            references: Vec::new(),
        }),
    ])]
    fn test_solid_wedge_join_polygons_unjoined(#[case] items: Vec<DepictionItem>) {
        let polygons = solid_wedge_join_polygons(&items);

        assert!(polygons.iter().all(Option::is_none));
    }

    #[rstest]
    #[case::open(
        false,
        r#"<g data-umol-item="dashed-contour" data-umol-references="molecule/aromatic-system/2" mask="url(#umol-atom-label-mask)"><path class="umol-dashed-contour" d="M-1,-2 L0,1 L3,0" fill="none" stroke="currentColor" stroke-width="0.03" stroke-dasharray="0.12 0.1" stroke-linecap="round" stroke-linejoin="round"/></g>
"#
    )]
    #[case::closed(
        true,
        r#"<g data-umol-item="dashed-contour" data-umol-references="molecule/aromatic-system/2" mask="url(#umol-atom-label-mask)"><path class="umol-dashed-contour" d="M-1,-2 L0,1 L3,0 Z" fill="none" stroke="currentColor" stroke-width="0.03" stroke-dasharray="0.12 0.1" stroke-linecap="round" stroke-linejoin="round"/></g>
"#
    )]
    fn test_render_dashed_contour(#[case] closed: bool, #[case] expected: &str) {
        let item = DepictionItem::DashedContour(DashedContourItem {
            points: vec![
                Point2D::new(-1.0, 2.0),
                Point2D::new(0.0, -1.0),
                Point2D::new(3.0, 0.0),
            ],
            closed,
            references: vec![DepictionReference::Molecule(Entity::AromaticSystem(
                AromaticSystemId(2),
            ))],
        });
        let mut output = String::new();

        render_item(&mut output, &item, &SvgConfig::default(), true, None);

        assert_eq!(output, expected);
    }

    #[rstest]
    #[case::annotation(
        Vec::new(),
        r#"<text class="umol-text" x="1" y="2" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.52" fill="currentColor">&lt;&amp;</text>"#
    )]
    #[case::mapping_index(
        vec![
            DepictionReference::ReactionLhs(Entity::Atom(AtomId(0))),
            DepictionReference::CorrespondencePair(3),
        ],
        r#"<text class="umol-text" x="1" y="2" text-anchor="middle" dominant-baseline="central" font-family="sans-serif" font-size="0.42" fill="currentColor">&lt;&amp;</text>"#
    )]
    fn test_render_text(#[case] references: Vec<DepictionReference>, #[case] expected: &str) {
        let text = TextItem {
            position: Point2D::new(1.0, -2.0),
            text: "<&".to_owned(),
            references,
        };
        let mut output = String::new();

        render_text(&mut output, &text, MAPPING_INDEX_TEXT_SIZE);

        assert_eq!(output, expected);
    }

    #[rstest]
    #[case::horizontal(
        ArrowItem {
            start: Point2D::new(-0.75, 0.0),
            end: Point2D::new(0.75, 0.0),
            references: Vec::new(),
        },
        concat!(
            r#"<line class="umol-arrow-shaft" x1="-0.75" y1="0" x2="0.51" y2="0" fill="none" stroke="currentColor" stroke-width="0.042" stroke-linecap="round"/>"#,
            r#"<polygon class="umol-arrow-head" points="0.75,0 0.51,-0.11 0.51,0.11" fill="currentColor"/>"#,
        )
    )]
    fn test_render_arrow(#[case] arrow: ArrowItem, #[case] expected: &str) {
        let mut output = String::new();

        render_arrow(&mut output, &arrow);

        assert_eq!(output, expected);
    }

    #[rstest]
    fn test_render_empty_depiction() {
        let molecule = Molecule::new();
        let layout = MoleculeLayout::try_new(Vec::new()).unwrap();
        let depiction = depict(&molecule, &layout).unwrap();

        assert_eq!(
            render(&depiction, &SvgConfig::default()),
            r#"<svg xmlns="http://www.w3.org/2000/svg" class="umol-depiction" viewBox="-0.5 -0.5 1 1">
</svg>"#
        );
    }

    #[rstest]
    fn test_render_molecule() {
        let molecule = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let layout =
            MoleculeLayout::try_new(vec![Point2D::new(-1.0, 2.0), Point2D::new(3.0, -4.0)])
                .unwrap();
        let depiction = depict(&molecule, &layout).unwrap();

        let svg = render(&depiction, &SvgConfig::default());
        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let children = root
            .children()
            .filter(|child| child.is_element())
            .collect::<Vec<_>>();
        let groups = children
            .iter()
            .copied()
            .filter(|child| child.has_tag_name("g"))
            .collect::<Vec<_>>();

        assert_eq!(
            root.attribute("viewBox"),
            Some("-1.86159228515625 -2.8980205078125 5.74571923828125 7.763170898437499")
        );
        assert_eq!(
            children
                .iter()
                .map(|child| child.tag_name().name())
                .collect::<Vec<_>>(),
            ["defs", "g", "g", "g"]
        );
        assert_eq!(
            groups
                .iter()
                .map(|group| group.attribute("data-umol-item").unwrap())
                .collect::<Vec<_>>(),
            ["bond", "atom", "atom"]
        );
        assert_eq!(
            groups[0].attribute("data-umol-references"),
            Some("molecule/bond/0")
        );
        assert_eq!(
            groups[1].attribute("data-umol-references"),
            Some("molecule/atom/0")
        );
        assert_eq!(
            groups[2].attribute("data-umol-references"),
            Some("molecule/atom/1")
        );
        assert_eq!(
            groups[0].attribute("mask"),
            Some("url(#umol-atom-label-mask)")
        );

        let line = groups[0].first_element_child().unwrap();
        assert_eq!(line.tag_name().name(), "line");
        assert_eq!(line.attribute("x1"), Some("-1"));
        assert_eq!(line.attribute("y1"), Some("-2"));
        assert_eq!(line.attribute("x2"), Some("3"));
        assert_eq!(line.attribute("y2"), Some("4"));

        let carbon = groups[1].first_element_child().unwrap();
        assert_eq!(carbon.attribute("x"), Some("-1"));
        assert_eq!(carbon.attribute("y"), Some("-2"));
        let carbon_base = carbon.first_element_child().unwrap();
        assert_eq!(carbon_base.attribute("class"), Some("umol-atom-base"));
        assert_eq!(carbon_base.text(), Some("C"));

        let oxygen = groups[2].first_element_child().unwrap();
        assert_eq!(oxygen.attribute("x"), Some("3"));
        assert_eq!(oxygen.attribute("y"), Some("4"));
        let oxygen_base = oxygen.first_element_child().unwrap();
        assert_eq!(oxygen_base.attribute("class"), Some("umol-atom-base"));
        assert_eq!(oxygen_base.text(), Some("O"));
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_render_reaction() {
        let lhs = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let depiction = Reaction::new(lhs, Deltas::new()).depict().unwrap();

        let svg = render(&depiction, &SvgConfig::default());
        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let mask_boxes = root
            .descendants()
            .filter(|node| node.attribute("class") == Some("umol-atom-mask"))
            .collect::<Vec<_>>();
        let bond_groups = root
            .children()
            .filter(|node| node.attribute("data-umol-item") == Some("bond"))
            .collect::<Vec<_>>();
        let arrow = root
            .children()
            .find(|node| node.attribute("data-umol-item") == Some("arrow"))
            .unwrap();

        assert_eq!(
            mask_boxes
                .iter()
                .map(|node| node.attribute("width"))
                .collect::<Vec<_>>(),
            [
                Some("0.7231845703124999"),
                Some("0.7682539062499999"),
                Some("0.7231845703124999"),
                Some("0.7682539062499999"),
            ]
        );
        assert_eq!(
            bond_groups
                .iter()
                .map(|group| group.attribute("data-umol-references"))
                .collect::<Vec<_>>(),
            [Some("reaction-lhs/bond/0"), Some("reaction-rhs/bond/0")]
        );
        assert_eq!(
            bond_groups
                .iter()
                .map(|group| group.attribute("mask"))
                .collect::<Vec<_>>(),
            [
                Some("url(#umol-atom-label-mask)"),
                Some("url(#umol-atom-label-mask)"),
            ]
        );
        assert_eq!(arrow.attribute("mask"), None);
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    #[case::solid("Th0", WedgeKind::Solid)]
    #[case::hashed("Th1", WedgeKind::Hashed)]
    fn test_render_wedge_continuation(#[case] attributes: &str, #[case] kind: WedgeKind) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C#h" "C#h2" "O" "C#h2" "C#h3"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "1"] [3 4 "1"]]
                :stereo-atoms [{{:site 0 :ligands [1 2 3 [:h 0]] :attrs "{attributes}"}}]}}"#
        ));
        let layout = MoleculeLayout::try_new(vec![
            Point2D::new(0.0, 0.0),
            Point2D::new(-0.5, -0.866),
            Point2D::new(0.5, -0.866),
            Point2D::new(0.0, 1.0),
            Point2D::new(0.866, 1.5),
        ])
        .unwrap();
        let molecule_svg = molecule.depict_layout(&layout).unwrap().render_svg();
        let reaction = Reaction::new(molecule, Deltas::new());
        let layout = ReactionLayout::arrange(layout.clone(), layout).unwrap();
        let reaction_svg = reaction.depict_layout(&layout).unwrap().render_svg();

        for (svg, sides) in [
            (molecule_svg, &["molecule"][..]),
            (reaction_svg, &["reaction-lhs", "reaction-rhs"][..]),
        ] {
            let document = Document::parse(&svg).unwrap();
            let root = document.root_element();
            let mask = root
                .descendants()
                .find(|node| node.has_tag_name("mask"))
                .unwrap();
            assert_eq!(mask.attribute("id"), Some("umol-atom-label-mask"));
            let labels = mask
                .children()
                .filter(|node| node.attribute("class") == Some("umol-atom-mask"));
            assert_eq!(labels.count(), sides.len());
            let groups = root
                .children()
                .filter(|node| matches!(node.attribute("data-umol-item"), Some("bond" | "wedge")))
                .collect::<Vec<_>>();
            assert_eq!(groups.len(), 5 * sides.len());
            for (side, groups) in sides.iter().zip(groups.chunks_exact(5)) {
                let wedge = groups[3];
                let bond = groups[4];
                assert_eq!(wedge.attribute("data-umol-item"), Some("wedge"));
                assert_eq!(bond.attribute("data-umol-item"), Some("bond"));
                assert_eq!(
                    wedge.attribute("data-umol-references").unwrap(),
                    format!("{side}/bond/3 {side}/stereo-atom/0")
                );
                assert_eq!(
                    bond.attribute("data-umol-references").unwrap(),
                    format!("{side}/bond/4")
                );
                for group in [wedge, bond] {
                    assert!(group.has_tag_name("g"));
                    assert_eq!(group.attribute("mask"), Some("url(#umol-atom-label-mask)"));
                }
                let line = bond.first_element_child().unwrap();
                assert_eq!(line.attribute("class"), Some("umol-bond"));
                assert_eq!(line.next_sibling_element(), None);
                let base = Point2D::new(
                    line.attribute("x1").unwrap().parse().unwrap(),
                    -line.attribute("y1").unwrap().parse::<f64>().unwrap(),
                );
                let glyphs = wedge
                    .children()
                    .filter(|node| node.is_element())
                    .collect::<Vec<_>>();
                match kind {
                    WedgeKind::Solid => {
                        assert_eq!(glyphs.len(), 1);
                        assert_eq!(glyphs[0].attribute("class"), Some("umol-wedge-solid"));
                        let points =
                            parse_svg_polygon_points(glyphs[0].attribute("points").unwrap());
                        assert_eq!(points.len(), 5);
                        let offset = (points[2] - base).length();
                        assert!(approx_eq!(f64, offset, 0.021, epsilon = 1e-12));
                    }
                    WedgeKind::Hashed => {
                        assert_eq!(glyphs.len(), 6);
                        for bar in &glyphs {
                            assert_eq!(bar.attribute("class"), Some("umol-wedge-hash"));
                        }
                        let last_y = -glyphs[5].attribute("y1").unwrap().parse::<f64>().unwrap();
                        assert!(approx_eq!(f64, base.y - last_y, 0.084, epsilon = 1e-12));
                    }
                }
            }
        }
    }

    #[cfg(feature = "coordgen")]
    #[rstest]
    fn test_render_reaction_with_config() {
        let lhs = mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#);
        let depiction = Reaction::new(lhs, Deltas::new()).depict().unwrap();
        let config = SvgConfig {
            mapping_index_text_size: 0.25,
            mask_id: "lhs-\"mask\"".to_owned(),
        };

        let svg = render(&depiction, &config);
        let document = Document::parse(&svg).unwrap();
        let root = document.root_element();
        let mask = root
            .descendants()
            .find(|node| node.has_tag_name("mask"))
            .unwrap();
        let masked_groups = root
            .children()
            .filter_map(|node| node.attribute("mask"))
            .collect::<Vec<_>>();
        let text_sizes = |class: &str| {
            root.descendants()
                .filter(|node| node.has_tag_name("text") && node.attribute("class") == Some(class))
                .map(|node| node.attribute("font-size"))
                .collect::<Vec<_>>()
        };

        assert_eq!(
            render(&depiction, &SvgConfig::default()),
            depiction.render_svg()
        );
        assert!(svg.contains(r#"<mask id="lhs-&quot;mask&quot;""#));
        assert_eq!(mask.attribute("id"), Some("lhs-\"mask\""));
        assert_eq!(masked_groups, ["url(#lhs-\"mask\")"; 2]);
        assert_eq!(text_sizes("umol-text"), [Some("0.25"); 4]);
        assert_eq!(text_sizes("umol-atom"), [Some("0.694"); 4]);
    }
}
