//! SVG rendering benchmarks over already constructed opaque depictions.

use std::hint::black_box;

use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};
use umol_chem::element::Element;
use umol_geometric_core::Point2D;
use umol_graph_ir::ir::{
    AtomForm, AtomId, BondDelta, BondFieldChange, BondForm, BondId, Delta, Deltas, Molecule,
    MoleculeEntries, NumForm, Reaction,
};
use umol_graph_ir::mol_dsl;
use umol_io::depict::{Depict, Depiction};
use umol_io::layout::MoleculeLayout;

struct SvgCase {
    name: &'static str,
    depiction: Depiction,
}

impl SvgCase {
    fn new(name: &'static str, depiction: Depiction) -> Self {
        Self { name, depiction }
    }
}

fn molecule_depiction(molecule: &Molecule) -> Depiction {
    molecule
        .depict()
        .expect("benchmark molecule must be depictable")
}

fn chain_depiction(atom_count: usize) -> Depiction {
    let atoms = vec![AtomForm::from_element(Element::C); atom_count];
    let bonds = (1..atom_count)
        .map(|index| {
            (
                AtomId::from(index - 1),
                AtomId::from(index),
                BondForm::from_order(if index % 3 == 0 { 2 } else { 1 }),
            )
        })
        .collect();
    let molecule = Molecule::from_entries(MoleculeEntries {
        atoms,
        bonds,
        ..Default::default()
    });
    molecule_depiction(&molecule)
}

fn svg_cases() -> Vec<SvgCase> {
    let labeled = mol_dsl!(r#"{:atoms ["C#i13#c+#h2" "O#c-"] :bonds [[0 1 "2"]]}"#);
    let tetrahedral = mol_dsl!(
        r#"{:atoms ["C" "F" "Cl" "Br" "I"]
            :bonds [[0 1 "1"] [0 2 "1"] [0 3 "1"] [0 4 "1"]]
            :stereo-atoms [{:site 0 :ligands [1 2 3 4] :attrs "Th1"}]}"#
    );
    let fused_aromatic = mol_dsl!(
        r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"]
                    [5 0 "1"] [2 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"]
                    [9 3 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5 6 7 8 9] :attrs "*"}]}"#
    );
    let reaction = Reaction::new(
        mol_dsl!(
            r#"{:atoms ["C" "O" "N" "Cl"]
                :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"]]}"#
        ),
        Deltas::from_iter([Delta::Bond(BondDelta::ModifyField {
            id: BondId(0),
            change: BondFieldChange::Order {
                old: NumForm::Lit(1),
                new: NumForm::Lit(2),
            },
        })]),
    );

    let mut cases = vec![
        SvgCase::new("labeled_atoms", molecule_depiction(&labeled)),
        SvgCase::new("tetrahedral_stereo", molecule_depiction(&tetrahedral)),
        SvgCase::new("fused_aromatic", molecule_depiction(&fused_aromatic)),
        SvgCase::new(
            "mapped_reaction",
            reaction
                .depict()
                .expect("benchmark reaction must be depictable"),
        ),
    ];

    let bend = MoleculeLayout::try_new(vec![
        Point2D::new(-3.464, 0.0),
        Point2D::new(-2.598, -0.5),
        Point2D::new(-1.732, 0.0),
        Point2D::new(-0.866, -0.5),
        Point2D::new(0.0, 0.0),
        Point2D::new(0.0, 1.0),
        Point2D::new(0.866, 1.5),
        Point2D::new(0.866, -0.5),
        Point2D::new(1.732, 0.0),
        Point2D::new(2.598, -0.5),
    ])
    .unwrap();
    for (name, attributes) in [("hashed_wedge_bend", "Th0"), ("solid_wedge_bend", "Th1")] {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C#h3" "C#h2" "C#h2" "C#h2" "C#h" "C#h2" "C#h3" "C#h2" "C#h2" "C#h3"]
                :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                        [4 7 "1"] [7 8 "1"] [8 9 "1"] [4 5 "1"] [5 6 "1"]]
                :stereo-atoms [{{:site 4 :ligands [3 5 7 [:h 4]] :attrs "{attributes}"}}]}}"#
        ));
        cases.push(SvgCase::new(name, molecule.depict_layout(&bend).unwrap()));
    }
    cases
}

fn bench_svg_render(c: &mut Criterion) {
    let mut group = c.benchmark_group("svg/render");
    for atom_count in [8, 128] {
        let depiction = chain_depiction(atom_count);
        group.throughput(Throughput::Elements(atom_count as u64));
        group.bench_with_input(
            BenchmarkId::from_parameter(atom_count),
            &depiction,
            |b, depiction| {
                b.iter(|| black_box(black_box(depiction).render_svg()));
            },
        );
    }
    group.finish();

    let mut group = c.benchmark_group("svg/render/representative");
    for case in svg_cases() {
        group.bench_with_input(case.name, &case.depiction, |b, depiction| {
            b.iter(|| black_box(black_box(depiction).render_svg()));
        });
    }
    group.finish();
}

criterion_group!(svg, bench_svg_render);
criterion_main!(svg);
