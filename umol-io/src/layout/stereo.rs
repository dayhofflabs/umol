//! Selection of stereogenic definite cis/trans sites and their displayed ligands.

use umol_graph_core::AutomorphismAlgorithm;
use umol_graph_ir::ir::{
    AtomId, BondId, CisTransConfiguration, GraphSymmetry, GraphSymmetryConfig, Molecule,
    StereoBondId, StereoCoset, StereoKind, StereoLigand, StereoLigandKind, Stereogenicity,
};

/// Computes whole-molecule graph symmetry for stereo depiction using [`AutomorphismAlgorithm::TrailIr`].
pub(crate) fn graph_symmetry(molecule: &Molecule) -> GraphSymmetry {
    molecule
        .graph_symmetry(&GraphSymmetryConfig {
            automorphism_algorithm: AutomorphismAlgorithm::TrailIr,
            ..GraphSymmetryConfig::default()
        })
        .into_graph_symmetry()
}

/// A stereogenic stereo bond with a literal cis/trans coset, read over one actual ligand per site atom.
///
/// `ligands[i]` is bonded to `site[i]`. `configuration` is the stored coset in the frame
/// `[ligands[0], other_0, ligands[1], other_1]`: `Z` places the two selected ligands on the same
/// side of the site axis, `E` on opposite sides.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct CisTransSite {
    pub(crate) bond: BondId,
    pub(crate) site: [AtomId; 2],
    pub(crate) ligands: [AtomId; 2],
    pub(crate) configuration: CisTransConfiguration,
}

pub(crate) fn cis_trans_site(
    molecule: &Molecule,
    stereo_id: StereoBondId,
    symmetry: &GraphSymmetry,
) -> Option<CisTransSite> {
    let stereo = molecule.stereo_bond(stereo_id);
    if stereo.attributes().configuration.kind() != Some(StereoKind::CisTrans) {
        return None;
    }
    if stereo.with_symmetry(symmetry).stereogenicity() != Stereogenicity::Stereogenic {
        return None;
    }
    let ligands = stereo
        .ligands()
        .map(|ligand| StereoLigand::new(ligand.atom_id(), ligand.kind()))
        .collect::<Vec<_>>();
    let [first_0, first_1, second_0, second_1] = ligands.as_slice() else {
        return None;
    };
    let [site_0, site_1] = stereo.site().atom_ids();
    let (first_pair, second_pair) = if [first_0, first_1]
        .into_iter()
        .all(|ligand| ligand_matches_endpoint(molecule, *ligand, site_0, site_1))
    {
        ([*first_0, *first_1], [*second_0, *second_1])
    } else {
        ([*second_0, *second_1], [*first_0, *first_1])
    };
    let (first_ligand, first_other) = select_actual_ligand(first_pair)?;
    let (second_ligand, second_other) = select_actual_ligand(second_pair)?;
    let requested = [first_ligand, first_other, second_ligand, second_other];
    let StereoCoset::Lit(coset) = stereo.coset_for(requested)? else {
        return None;
    };
    let configuration = match coset {
        0 => CisTransConfiguration::Z,
        1 => CisTransConfiguration::E,
        _ => return None,
    };

    Some(CisTransSite {
        bond: stereo.site_id(),
        site: [site_0, site_1],
        ligands: [first_ligand.atom_id, second_ligand.atom_id],
        configuration,
    })
}

fn ligand_matches_endpoint(
    molecule: &Molecule,
    ligand: StereoLigand,
    endpoint: AtomId,
    other_endpoint: AtomId,
) -> bool {
    match ligand.kind {
        StereoLigandKind::Atom => {
            ligand.atom_id != other_endpoint
                && molecule
                    .neighbors(endpoint)
                    .any(|neighbor| neighbor.atom_id() == ligand.atom_id)
        }
        StereoLigandKind::ImplicitHydrogen
        | StereoLigandKind::LonePair
        | StereoLigandKind::Virtual => ligand.atom_id == endpoint,
    }
}

fn select_actual_ligand(pair: [StereoLigand; 2]) -> Option<(StereoLigand, StereoLigand)> {
    match pair {
        [first, second] if first.kind == StereoLigandKind::Atom => Some((first, second)),
        [first, second] if second.kind == StereoLigandKind::Atom => Some((second, first)),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_graph_ir::ir::StereoBondId;
    use umol_graph_ir::mol_dsl;

    use super::*;

    #[rstest]
    #[case::site_order("[2 [:virt 0] 3 [:virt 1]]", "Ct1")]
    #[case::exchanged_blocks("[3 [:virt 1] 2 [:virt 0]]", "Ct1")]
    #[case::swapped_ligands("[[:virt 0] 2 3 [:virt 1]]", "Ct0")]
    fn test_cis_trans_site_virtual_ligand(#[case] ligands: &str, #[case] attributes: &str) {
        let molecule = mol_dsl!(&format!(
            r#"{{:atoms ["C" "C" "F" "Cl"] :bonds [[0 1 "2"] [0 2 "1"] [1 3 "1"]] :stereo-bonds [{{:site 0 :ligands {ligands} :attrs "{attributes}"}}]}}"#
        ));
        let symmetry = graph_symmetry(&molecule);
        assert_eq!(
            cis_trans_site(&molecule, StereoBondId(0), &symmetry),
            Some(CisTransSite {
                bond: BondId(0),
                site: [AtomId(0), AtomId(1)],
                ligands: [AtomId(2), AtomId(3)],
                configuration: CisTransConfiguration::E,
            })
        );
    }

    #[rstest]
    #[case::prostereogenic(
        r#"{:atoms ["C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [2 4 "1"]]
            :stereo-bonds [{:site 1 :ligands [0 [:h 1] 3 4] :attrs "Ct0"}]}"#
    )]
    #[case::nonstereogenic(
        r#"{:atoms ["C" "C" "F" "F" "F" "F"]
            :bonds [[0 1 "2"] [0 2 "1"] [0 3 "1"] [1 4 "1"] [1 5 "1"]]
            :stereo-bonds [{:site 0 :ligands [2 3 4 5] :attrs "Ct0"}]}"#
    )]
    fn test_cis_trans_site_omits_nonstereogenic_bonds(#[case] input: &str) {
        let molecule = mol_dsl!(input);
        let symmetry = graph_symmetry(&molecule);
        assert_eq!(cis_trans_site(&molecule, StereoBondId(0), &symmetry), None);
    }
}
