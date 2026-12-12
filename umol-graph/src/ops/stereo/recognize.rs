//! Recognition and classification of stereo sites.

use std::collections::BTreeSet;

use thiserror::Error;
use umol_chem::element::Element;
use umol_graph_core::AutomorphismAlgorithm;
use umol_graph_ir::ir::{
    AsLit, AtomConstraintKey, AtomForm, AtomId, BondConstraintKey, BondId, CisTransStereoForm,
    Entity, GraphSymmetry, GraphSymmetryConfig, Molecule, Normalize, NumForm, RingConfig,
    StereoCoset, StereoKind, StereogenicSiteKind, TetrahedralStereoForm,
};

use super::{StereoDerivation, StereoInconsistency, StereoPerceiver, StereoSelection, StereoSite};
use crate::ops::model::StereoKindModel;

/// A stereo query cannot interpret the selected input or requested processing.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum StereoPerceiveError {
    #[error("stereo selection references unavailable site {site:?}")]
    InvalidSite { site: StereoSite },
    #[error("site {site:?} has no stereo entity to classify")]
    MissingStereoEntity { site: StereoSite },
    #[error("stereo processing does not support kind {kind:?}")]
    UnsupportedKind { kind: StereoKind },
    #[error("stereo configuration at {site:?} is not supported")]
    UnsupportedConfiguration { site: StereoSite },
    #[error("stereo recognition requires literal fields at atom {atom:?}: {attributes}")]
    UnderdeterminedAtomField {
        atom: AtomId,
        attributes: Box<AtomForm>,
    },
    #[error("stereo recognition requires a literal order at bond {bond:?}")]
    UnderdeterminedBondOrder { bond: BondId },
    #[error(transparent)]
    Inconsistency(#[from] StereoInconsistency),
}

impl StereoPerceiver {
    /// Recognize selected missing tetrahedral atoms and cis/trans bonds.
    ///
    /// Positive source evidence requests the kind; new cosets are undetermined.
    /// Negative evidence excludes a site. Unasserted sites are screened by
    /// steric number and the model's element and lone-pair scopes; asserted
    /// sites use the structural rules of derive_stereo_atom and derive_stereo_bond.
    /// Existing entities are retained and checked for conflicting site evidence.
    /// Missing stereo bonds on double bonds follow the model's minimum ring size.
    /// Existing entities and source assertions are preserved.
    ///
    /// Stereogenic-site-kind filtering classifies all eligible prospective entities
    /// together with existing records in a temporary molecule, then applies the output
    /// selectors. Required recognition fields outside the selected output sites must
    /// therefore also be literal. With no site-kind filter, recognition processes only
    /// the selected sites and geometries. Empty sets select nothing. Supplied site ids
    /// are checked before processing.
    ///
    /// # Errors
    ///
    /// Reports unavailable selected sites, unsupported requested kinds,
    /// required non-literal input, and unsupported configurations
    /// when classification is requested. Evidence failures use the returned
    /// StereoDerivation's existing StereoInconsistency diagnostics.
    ///
    /// # Semantic properties
    ///
    /// The input is unchanged. Returned additions refer to its topology ids and
    /// have undetermined cosets in the recognized ligand order. Existing stereo
    /// entities are never returned as additions. Site, geometry and site-kind filters
    /// intersect, while classification retains the rest of the molecular context.
    pub fn recognize(
        &self,
        molecule: &Molecule,
        selection: &StereoSelection,
        automorphism_algorithm: AutomorphismAlgorithm,
        ring_config: RingConfig,
        max_classification_trials: u32,
    ) -> Result<StereoDerivation, StereoPerceiveError> {
        if let Some(sites) = &selection.sites {
            for &site in sites {
                check_site(molecule, site)?;
            }
        }
        if selection.sites.as_ref().is_some_and(BTreeSet::is_empty)
            || selection.kinds.as_ref().is_some_and(BTreeSet::is_empty)
            || selection
                .stereogenic_site_kinds
                .as_ref()
                .is_some_and(BTreeSet::is_empty)
        {
            return Ok(StereoDerivation::default());
        }
        for kind in [
            StereoKind::Tetrahedral,
            StereoKind::CisTrans,
            StereoKind::Axial,
            StereoKind::SquarePlanar,
            StereoKind::TrigonalBipyramidal,
            StereoKind::Octahedral,
        ] {
            let requested = match &selection.kinds {
                Some(kinds) => kinds.contains(&kind),
                None => self.model.kind_model(kind).is_some(),
            };
            if requested {
                check_kind(kind)?;
            }
        }

        let mut result = StereoDerivation::default();
        let mut bond_rings = None;
        if let Some(kind_model) = self.model.kind_model(StereoKind::Tetrahedral) {
            if selection.stereogenic_site_kinds.is_some()
                || selection
                    .kinds
                    .as_ref()
                    .is_none_or(|kinds| kinds.contains(&StereoKind::Tetrahedral))
            {
                for atom in molecule.atoms().iter() {
                    let site = StereoSite::Atom(atom.id());
                    if selection.stereogenic_site_kinds.is_none()
                        && selection
                            .sites
                            .as_ref()
                            .is_some_and(|sites| !sites.contains(&site))
                    {
                        continue;
                    }
                    if let Some(existing) = molecule.stereo_atoms().at(atom.id()) {
                        if atom
                            .constraints()
                            .evidenced(AtomConstraintKey::TetrahedralStereo)
                            .is_none()
                        {
                            result.inconsistencies.push(
                                StereoInconsistency::TetrahedralStereoMismatch {
                                    atom: atom.id(),
                                    stereo_atom: existing.id(),
                                },
                            );
                        }
                        continue;
                    }
                    match atom.constraints().tetrahedral_stereo() {
                        TetrahedralStereoForm::NotStereo => continue,
                        TetrahedralStereoForm::Stereo => {
                            require_frame_fields(molecule, atom.id())?;
                            let candidate = self
                                .derive_stereo_atom(molecule, atom.id(), &StereoCoset::Undetermined)
                                .filter(|(_, form)| form.configuration.clone().normalize().is_ok());
                            if let Some((ligands, form)) = candidate {
                                result.stereo_atoms.push((atom.id(), ligands, form));
                            } else {
                                result.inconsistencies.push(
                                    StereoInconsistency::TetrahedralStereoFailure {
                                        atom: atom.id(),
                                    },
                                );
                            }
                        }
                        TetrahedralStereoForm::Undetermined => {
                            if !(2..=4).contains(&atom.neighbors().len())
                                || atom.is_in_aromatic_system()
                            {
                                continue;
                            }
                            let element = atom
                                .element()
                                .as_lit()
                                .ok_or_else(|| underdetermined_atom_field(molecule, atom.id()))?;
                            if kind_model.element_scope.contains(element)
                                && steric_eligible(molecule, atom.id(), element, kind_model, 4)?
                            {
                                if let Some((ligands, form)) = self
                                    .derive_stereo_atom(
                                        molecule,
                                        atom.id(),
                                        &StereoCoset::Undetermined,
                                    )
                                    .filter(|(_, form)| {
                                        form.configuration.clone().normalize().is_ok()
                                    })
                                {
                                    result.stereo_atoms.push((atom.id(), ligands, form));
                                }
                            }
                        }
                    }
                }
            }
        }
        if let Some(kind_model) = self.model.kind_model(StereoKind::CisTrans) {
            if selection.stereogenic_site_kinds.is_some()
                || selection
                    .kinds
                    .as_ref()
                    .is_none_or(|kinds| kinds.contains(&StereoKind::CisTrans))
            {
                for bond in molecule.bonds().iter() {
                    let site = StereoSite::Bond(bond.id());
                    if selection.stereogenic_site_kinds.is_none()
                        && selection
                            .sites
                            .as_ref()
                            .is_some_and(|sites| !sites.contains(&site))
                    {
                        continue;
                    }
                    if let Some(existing) = molecule.stereo_bonds().at(bond.id()) {
                        if bond
                            .constraints()
                            .evidenced(BondConstraintKey::CisTransStereo)
                            .is_none()
                        {
                            result.inconsistencies.push(
                                StereoInconsistency::CisTransStereoMismatch {
                                    bond: bond.id(),
                                    stereo_bond: existing.id(),
                                },
                            );
                        }
                        continue;
                    }
                    match bond.constraints().cis_trans_stereo() {
                        CisTransStereoForm::NotStereo => continue,
                        CisTransStereoForm::Stereo => {
                            if !self.stereo_bond_ring_eligible(
                                molecule,
                                bond.id(),
                                ring_config,
                                &mut bond_rings,
                            ) {
                                continue;
                            }
                            let [first, second] = bond.atom_ids();
                            require_frame_fields(molecule, first)?;
                            require_frame_fields(molecule, second)?;
                            let candidate = self
                                .derive_stereo_bond(molecule, bond.id(), &StereoCoset::Undetermined)
                                .filter(|(_, form)| form.configuration.clone().normalize().is_ok());
                            if let Some((ligands, form)) = candidate {
                                result.stereo_bonds.push((bond.id(), ligands, form));
                            } else {
                                result.inconsistencies.push(
                                    StereoInconsistency::CisTransStereoFailure { bond: bond.id() },
                                );
                            }
                        }
                        CisTransStereoForm::Undetermined => {
                            let order = bond.order().as_lit().ok_or(
                                StereoPerceiveError::UnderdeterminedBondOrder { bond: bond.id() },
                            )?;
                            if order != 2
                                || !self.stereo_bond_ring_eligible(
                                    molecule,
                                    bond.id(),
                                    ring_config,
                                    &mut bond_rings,
                                )
                            {
                                continue;
                            }
                            let [first, second] = bond.atom_ids();
                            let first_element = molecule
                                .atom(first)
                                .element()
                                .as_lit()
                                .ok_or_else(|| underdetermined_atom_field(molecule, first))?;
                            let second_element = molecule
                                .atom(second)
                                .element()
                                .as_lit()
                                .ok_or_else(|| underdetermined_atom_field(molecule, second))?;
                            if !kind_model.element_scope.contains(first_element)
                                || !kind_model.element_scope.contains(second_element)
                            {
                                continue;
                            }
                            let first_eligible =
                                steric_eligible(molecule, first, first_element, kind_model, 3)?;
                            let second_eligible =
                                steric_eligible(molecule, second, second_element, kind_model, 3)?;
                            if first_eligible && second_eligible {
                                if let Some((ligands, form)) = self
                                    .derive_stereo_bond(
                                        molecule,
                                        bond.id(),
                                        &StereoCoset::Undetermined,
                                    )
                                    .filter(|(_, form)| {
                                        form.configuration.clone().normalize().is_ok()
                                    })
                                {
                                    result.stereo_bonds.push((bond.id(), ligands, form));
                                }
                            }
                        }
                    }
                }
            }
        }
        if let Some(classes) = &selection.stereogenic_site_kinds {
            let sites: Vec<_> = result
                .stereo_atoms
                .iter()
                .map(|(site, _, _)| StereoSite::Atom(*site))
                .chain(
                    result
                        .stereo_bonds
                        .iter()
                        .map(|(site, _, _)| StereoSite::Bond(*site)),
                )
                .collect();
            if !sites.is_empty() {
                let mut editor = molecule.clone().edit();
                for (site, ligands, form) in &result.stereo_atoms {
                    editor.add_stereo_atom(*site, ligands, form.clone());
                }
                for (site, ligands, form) in &result.stereo_bonds {
                    editor.add_stereo_bond(*site, ligands, form.clone());
                }
                let prospective = editor
                    .finish()
                    .expect("recognized stereo additions preserve molecule integrity");
                let symmetry = prospective
                    .graph_symmetry(&GraphSymmetryConfig {
                        automorphism_algorithm,
                        max_classification_trials,
                        ..Default::default()
                    })
                    .into_graph_symmetry();
                let classifications = self.classify(&prospective, &sites, &symmetry)?;
                result.stereo_atoms.retain(|(site, _, _)| {
                    let index = classifications
                        .binary_search_by_key(&StereoSite::Atom(*site), |&(site, _)| site)
                        .expect("recognized site was classified");
                    classes.contains(&classifications[index].1)
                });
                result.stereo_bonds.retain(|(site, _, _)| {
                    let index = classifications
                        .binary_search_by_key(&StereoSite::Bond(*site), |&(site, _)| site)
                        .expect("recognized site was classified");
                    classes.contains(&classifications[index].1)
                });
            }
        }
        result.stereo_atoms.retain(|(site, _, form)| {
            selection
                .sites
                .as_ref()
                .is_none_or(|sites| sites.contains(&StereoSite::Atom(*site)))
                && selection.kinds.as_ref().is_none_or(|kinds| {
                    form.configuration
                        .kind()
                        .is_some_and(|kind| kinds.contains(&kind))
                })
        });
        result.stereo_bonds.retain(|(site, _, form)| {
            selection
                .sites
                .as_ref()
                .is_none_or(|sites| sites.contains(&StereoSite::Bond(*site)))
                && selection.kinds.as_ref().is_none_or(|kinds| {
                    form.configuration
                        .kind()
                        .is_some_and(|kind| kinds.contains(&kind))
                })
        });
        Ok(result)
    }

    /// Classify requested topology sites using the supplied graph-symmetry data.
    ///
    /// Input order is unrestricted and duplicate requests are coalesced. The result is sorted
    /// by atom site IDs followed by bond site IDs. Classification uses one complete kind batch,
    /// independently of the model's recognition scopes and stored coset values.
    /// An empty request returns an empty vector. The supplied data must describe this molecule.
    ///
    /// # Errors
    ///
    /// Reports unavailable topology sites, missing stereo records, unknown or misplaced kinds,
    /// and ligand frames whose degree differs from their kind. Stored cosets are not interpreted.
    ///
    /// # Semantic properties
    ///
    /// There is one entry per distinct requested site. The molecule and its exact representation
    /// are preserved. Valid stored coset assignments do not change the result.
    /// Relabeling topology sites transports the result keys without changing their kinds.
    /// Compatible ligand-frame actions preserve the kinds at the same sites.
    pub fn classify(
        &self,
        molecule: &Molecule,
        sites: &[StereoSite],
        symmetry: &GraphSymmetry,
    ) -> Result<Vec<(StereoSite, StereogenicSiteKind)>, StereoPerceiveError> {
        let mut sites = sites.to_vec();
        sites.sort_unstable();
        sites.dedup();
        let mut records = Vec::with_capacity(sites.len());
        for &site in &sites {
            check_site(molecule, site)?;
            let (entity, configuration, degree, failure) = match site {
                StereoSite::Atom(atom) => {
                    let stereo = molecule
                        .stereo_atoms()
                        .at(atom)
                        .ok_or(StereoPerceiveError::MissingStereoEntity { site })?;
                    (
                        Entity::StereoAtom(stereo.id()),
                        &stereo.attributes().configuration,
                        stereo.ligand_count(),
                        StereoInconsistency::StereoAtomFailure {
                            stereo_atom: stereo.id(),
                        },
                    )
                }
                StereoSite::Bond(bond) => {
                    let stereo = molecule
                        .stereo_bonds()
                        .at(bond)
                        .ok_or(StereoPerceiveError::MissingStereoEntity { site })?;
                    (
                        Entity::StereoBond(stereo.id()),
                        &stereo.attributes().configuration,
                        stereo.ligand_count(),
                        StereoInconsistency::StereoBondFailure {
                            stereo_bond: stereo.id(),
                        },
                    )
                }
            };
            let Some(kind) = configuration.kind() else {
                return Err(StereoPerceiveError::UnsupportedConfiguration { site });
            };
            if match site {
                StereoSite::Atom(_) => kind == StereoKind::CisTrans,
                StereoSite::Bond(_) => kind != StereoKind::CisTrans,
            } {
                return Err(StereoPerceiveError::UnsupportedConfiguration { site });
            }
            if degree != kind.degree() {
                return Err(failure.into());
            }
            records.push(entity);
        }
        if sites.is_empty() {
            return Ok(Vec::new());
        }
        let kinds = molecule.stereogenic_site_kinds(symmetry);
        Ok(sites
            .into_iter()
            .zip(records)
            .map(|(site, entity)| {
                let index = kinds
                    .binary_search_by_key(&entity, |&(entity, _)| entity)
                    .expect("the kinded requested record is included in the batch");
                (site, kinds[index].1)
            })
            .collect())
    }
}

fn steric_eligible(
    molecule: &Molecule,
    atom: AtomId,
    element: Element,
    kind_model: &StereoKindModel,
    steric_number: i64,
) -> Result<bool, StereoPerceiveError> {
    let view = molecule.atom(atom);
    let hydrogens = view
        .implicit_hydrogens()
        .as_lit()
        .ok_or_else(|| underdetermined_atom_field(molecule, atom))?;
    let lone_pairs = view
        .lone_pairs()
        .as_lit()
        .ok_or_else(|| underdetermined_atom_field(molecule, atom))?;
    let unpaired = view
        .unpaired_electrons()
        .count
        .as_lit()
        .ok_or_else(|| underdetermined_atom_field(molecule, atom))?;
    Ok(unpaired == 0
        && (0..=1).contains(&hydrogens)
        && (0..=1).contains(&lone_pairs)
        && view.steric_number() == Some(NumForm::Lit(steric_number))
        && (lone_pairs == 0 || kind_model.lone_pair_scope.contains(element)))
}

fn check_site(molecule: &Molecule, site: StereoSite) -> Result<(), StereoPerceiveError> {
    let available = match site {
        StereoSite::Atom(atom) => molecule.atoms().get(atom).is_some(),
        StereoSite::Bond(bond) => molecule.bonds().get(bond).is_some(),
    };
    if available {
        Ok(())
    } else {
        Err(StereoPerceiveError::InvalidSite { site })
    }
}

fn check_kind(kind: StereoKind) -> Result<(), StereoPerceiveError> {
    if !matches!(kind, StereoKind::Tetrahedral | StereoKind::CisTrans) {
        return Err(StereoPerceiveError::UnsupportedKind { kind });
    }

    Ok(())
}

fn require_frame_fields(molecule: &Molecule, atom: AtomId) -> Result<(), StereoPerceiveError> {
    let view = molecule.atom(atom);
    if view.element().as_lit().is_none()
        || view.implicit_hydrogens().as_lit().is_none()
        || view.lone_pairs().as_lit().is_none()
    {
        return Err(underdetermined_atom_field(molecule, atom));
    }
    Ok(())
}

fn underdetermined_atom_field(molecule: &Molecule, atom: AtomId) -> StereoPerceiveError {
    StereoPerceiveError::UnderdeterminedAtomField {
        atom,
        attributes: Box::new(molecule.atom(atom).attributes().clone()),
    }
}

#[cfg(test)]
mod tests;
