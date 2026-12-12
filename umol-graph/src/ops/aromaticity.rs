//! Aromaticity perception primitive.
//!
//! [`AromaticityPerceiver`] dispatches to one of three aromaticity rules (Hückel
//! rule, HMO, Clar) selected by [`AromaticityModel`] and runs perception
//! against an IR. It is the shared core used by three top-level entities:
//! the resolver (validates `#a` hints filled in by atom-typing), the
//! aromatizer (discovers aromatic systems from a Kekulé bond-order layout),
//! and the validator (verifies pre-existing aromatic systems against the
//! model). [`AromaticityPerceiver::derive`] reads the molecule's aromaticity evidence;
//! [`AromaticityPerceiver::recognize`] accepts caller-supplied aromatic contributions.
//!
//! Resolvers and the aromatizer share system insertion and discharge of member
//! atoms' aromatic-valence assertions.

pub mod clar;
pub mod hmo;
pub mod hueckel;

use std::collections::BTreeSet;

pub use clar::{ClarAromaticity, ClarError};
pub use hmo::{HmoAromaticity, HmoError, HmoOutput};
pub use hueckel::HueckelAromaticity;
use smallvec::SmallVec;
use thiserror::Error;
use umol_graph_core::{ConnectedComponentsAlgorithm, MaximumIndependentSetAlgorithm};
use umol_graph_ir::ir::{
    AromaticSystemForm, AromaticSystemId, AromaticValence, AromaticValenceForm, AsLit,
    AtomConstraintForm, AtomConstraintKey, AtomHandle, AtomId, BondId, BooleanForm, Edits,
    ElectronCountsForm, ElementForm, FrameTransport, Lattice, Molecule, NumForm, RingConfig,
    RingModel, RingSet, RingSetKind,
};
use umol_perm::DynPermutation;
use umol_utils::solution::Solution;

use crate::ops::model::{AromaticityModel, AromaticityRule, ElementScope};

/// Chemistry-level rejection: the algorithm decided the input doesn't satisfy
/// the model. Carried inside `Solution::Contradictory`.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum AromaticityContradiction {
    #[error("hmo: invalid input: {0}")]
    HmoInvalidInput(String),
    #[error("clar: non-benzenoid input: {0}")]
    ClarNonBenzenoid(String),
    #[error("aromaticity inconsistency: {0}")]
    Inconsistency(#[from] AromaticityInconsistency),
}

/// Setup-level failure returned in `Err`, never inside `Solution`.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum AromaticityError {
    #[error("hmo: missing parameters: {0}")]
    HmoMissingParameters(String),
}

/// Algorithms used by aromaticity perception independently of the chemistry
/// semantics in [`AromaticityModel`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AromaticityConfig {
    /// Algorithms used to construct the relevant ring set.
    pub ring_config: RingConfig,
    /// Algorithm used to separate HMO candidate components.
    pub connected_components_algorithm: ConnectedComponentsAlgorithm,
    /// Algorithm used to select disjoint Clar sextets.
    pub maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm,
}

impl Default for AromaticityConfig {
    fn default() -> Self {
        Self {
            ring_config: RingConfig::default(),
            connected_components_algorithm: ConnectedComponentsAlgorithm::Bfs,
            maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm::BranchAndBound,
        }
    }
}

/// Policy-free result of aromaticity perception and constraint/entity comparison.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct AromaticityDerivation {
    /// Aromatic systems accepted by the selected model.
    pub aromatic_systems: Vec<(Vec<AtomId>, AromaticSystemForm)>,
    /// Constraint failures, entity failures, and independently valid mismatches.
    pub inconsistencies: Vec<AromaticityInconsistency>,
}

/// Policy-free classification of aromatic constraint and entity inconsistencies.
#[derive(Clone, Copy, Debug, Error, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum AromaticityInconsistency {
    #[error("aromatic valence at atom {atom:?} cannot produce a valid aromatic system")]
    AromaticValenceFailure { atom: AtomId },
    #[error("aromatic constraint at bond {bond:?} cannot produce a valid aromatic system")]
    AromaticBondConstraintFailure { bond: BondId },
    #[error("aromatic system {aromatic_system:?} is not realizable under the selected model")]
    AromaticSystemFailure { aromatic_system: AromaticSystemId },
    #[error(
        "aromatic valence at atom {atom:?} disagrees with aromatic system {aromatic_system:?}"
    )]
    AromaticValenceMismatch {
        atom: AtomId,
        aromatic_system: AromaticSystemId,
    },
    #[error(
        "aromatic valence at atom {atom:?} disagrees with aromatic constraint at bond {bond:?}"
    )]
    AromaticValenceBondMismatch { atom: AtomId, bond: BondId },
    #[error(
        "aromatic constraint at bond {bond:?} disagrees with aromatic system {aromatic_system:?}"
    )]
    AromaticBondConstraintMismatch {
        bond: BondId,
        aromatic_system: AromaticSystemId,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum KekuleContribution {
    NotAromatic,
    Fixed(AromaticValence),
    RingDouble { partner: AtomId },
}

#[derive(Clone, Debug)]
pub enum AromaticityPerceiver {
    Hueckel(HueckelAromaticity),
    Hmo(HmoAromaticity),
    Clar(ClarAromaticity),
}

impl AromaticityPerceiver {
    pub fn new(model: &AromaticityModel) -> Self {
        match &model.rule {
            AromaticityRule::Hueckel { ring_limits } => Self::Hueckel(HueckelAromaticity::new(
                model.element_scope.clone(),
                model.exocyclic_scope.clone(),
                ring_limits.clone(),
            )),
            AromaticityRule::Hmo {
                stabilization_threshold,
            } => Self::Hmo(HmoAromaticity::new(
                model.element_scope.clone(),
                model.exocyclic_scope.clone(),
                *stabilization_threshold,
            )),
            AromaticityRule::Clar => Self::Clar(ClarAromaticity),
        }
    }

    /// The ring set `recognize` perceives over — the rule's ring request
    /// under the configured algorithms.
    pub(crate) fn candidate_rings(
        &self,
        molecule: &Molecule,
        config: AromaticityConfig,
    ) -> RingSet {
        molecule
            .rings(self.ring_request(), config.ring_config)
            .into_ring_set()
    }

    /// Independent search components over atoms that can still contribute.
    /// Hückel and Clar connect overlapping rings; HMO connects eligible pi atoms
    /// across bonds without a non-aromatic assertion, retaining ring-containing components.
    pub(crate) fn candidate_components(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<BTreeSet<AtomId>> {
        match self {
            Self::Hueckel(hueckel) => hueckel.candidate_components(molecule, rings, can_contribute),
            Self::Hmo(hmo) => hmo.candidate_components(molecule, rings, can_contribute),
            Self::Clar(clar) => clar.candidate_components(molecule, rings, can_contribute),
        }
    }

    /// Containing candidates under the remaining atom eligibility: rings and
    /// permitted unions for Hückel, rings for Clar, and the ring-containing pi
    /// component of at least three atoms for HMO. Results are sorted and distinct.
    pub(crate) fn candidate_aromatic_systems(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        atom: AtomId,
        can_contribute: impl Fn(AtomId) -> bool,
    ) -> Vec<BTreeSet<AtomId>> {
        match self {
            Self::Hueckel(hueckel) => {
                hueckel.candidate_aromatic_systems(molecule, rings, atom, can_contribute)
            }
            Self::Hmo(hmo) => hmo.candidate_aromatic_systems(molecule, rings, atom, can_contribute),
            Self::Clar(clar) => {
                clar.candidate_aromatic_systems(molecule, rings, atom, can_contribute)
            }
        }
    }

    /// False only when no choice of one aromatic contribution per member can
    /// pass the rule. HMO and Clar provide no contribution bound and return true.
    pub(crate) fn accepts_contributions(&self, members: &[&[AromaticValence]]) -> bool {
        match self {
            Self::Hueckel(hueckel) => hueckel.accepts_contributions(members),
            Self::Hmo(hmo) => hmo.accepts_contributions(members),
            Self::Clar(clar) => clar.accepts_contributions(members),
        }
    }

    /// Recognize aromatic systems from caller-supplied aromatic contributions.
    ///
    /// Uses the captured chemistry model and configured graph algorithms.
    /// The closure returns each atom's aromatic membership and π contribution.
    /// NotAromatic excludes an atom; Aromatic(0) remains eligible.
    /// Hückel recognition under ElementScope::Any does not inspect element values;
    /// an AllowList requires a literal permitted element.
    /// No returned system contains both endpoints of a non-aromatic bond assertion.
    /// Conflicting combined candidates are rejected without an alternative partition search.
    ///
    /// # Errors
    ///
    /// Returns an error when required model parameters are unavailable.
    /// Semantic model rejections use Contradictory.
    ///
    /// # Semantic properties
    ///
    /// The molecule is unchanged. Determined returns one collection of pairwise-disjoint
    /// systems with sorted member lists and aligned electron contributions.
    #[allow(clippy::complexity)]
    pub fn recognize<F>(
        &self,
        molecule: &Molecule,
        config: AromaticityConfig,
        electrons_at: F,
    ) -> Result<
        Solution<Vec<(Vec<AtomId>, AromaticSystemForm)>, AromaticityContradiction>,
        AromaticityError,
    >
    where
        F: Fn(AtomId) -> AromaticValence,
    {
        let rings = self.candidate_rings(molecule, config);
        self.recognize_from_rings(
            molecule,
            &rings,
            config,
            |atom| matches!(electrons_at(atom), AromaticValence::Aromatic(_)),
            |atom, _| electrons_at(atom),
        )
    }

    /// Recognize aromatic systems from an existing candidate ring set using
    /// candidate-scoped eligibility and electron contributions.
    #[allow(clippy::complexity)]
    pub(crate) fn recognize_from_rings<C, E>(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        config: AromaticityConfig,
        can_contribute: C,
        electrons_in: E,
    ) -> Result<
        Solution<Vec<(Vec<AtomId>, AromaticSystemForm)>, AromaticityContradiction>,
        AromaticityError,
    >
    where
        C: Fn(AtomId) -> bool,
        E: Fn(AtomId, &[AtomId]) -> AromaticValence,
    {
        let aromatic_systems = match self {
            Self::Hueckel(hueckel) => {
                hueckel.recognize_from_rings(molecule, rings, &can_contribute, &electrons_in)
            }
            Self::Hmo(hmo) => match hmo.recognize_from_rings(
                molecule,
                rings,
                config.connected_components_algorithm,
                &can_contribute,
                &electrons_in,
            ) {
                Ok(aromatic_systems) => aromatic_systems,
                Err(HmoError::MissingParameters(s)) => {
                    return Err(AromaticityError::HmoMissingParameters(s));
                }
                Err(HmoError::InvalidInput(s)) => {
                    return Ok(Solution::Contradictory(
                        AromaticityContradiction::HmoInvalidInput(s),
                    ));
                }
                Err(HmoError::UndeterminedAtom(_)) => {
                    return Ok(Solution::Underdetermined(Vec::new()));
                }
            },
            Self::Clar(clar) => match clar.recognize_from_rings(
                molecule,
                rings,
                config.maximum_independent_set_algorithm,
                &can_contribute,
                &electrons_in,
            ) {
                Ok(aromatic_systems) => aromatic_systems,
                Err(ClarError::NonBenzenoid(s)) => {
                    return Ok(Solution::Contradictory(
                        AromaticityContradiction::ClarNonBenzenoid(s),
                    ));
                }
            },
        };

        let mut sorted = aromatic_systems;
        sorted.sort_by(|a, b| a.0.first().cmp(&b.0.first()));
        Ok(Solution::Determined(sorted))
    }

    /// Perceive aromatic systems from complete aromatic-valence evidence and classify inconsistencies.
    /// Every stored system must reappear with equal members in the perception of the whole molecule.
    /// Contradictory evidence is reported before perception; nonliteral aromatic counts leave
    /// perception underdetermined. An atom without aromatic evidence is excluded.
    pub fn derive(
        &self,
        molecule: &Molecule,
        config: AromaticityConfig,
    ) -> Result<Solution<AromaticityDerivation, AromaticityContradiction>, AromaticityError> {
        let mut contributions = Vec::with_capacity(molecule.atoms().count());
        let mut inconsistencies = BTreeSet::new();
        let mut underdetermined = false;
        for atom in molecule.atoms().ids() {
            match read_aromatic_valence(molecule, atom) {
                Ok(Some(value)) => contributions.push(value),
                Ok(None) => underdetermined = true,
                Err(inconsistency) => {
                    inconsistencies.insert(inconsistency);
                }
            }
        }
        if !inconsistencies.is_empty() {
            return Ok(Solution::Determined(AromaticityDerivation {
                aromatic_systems: Vec::new(),
                inconsistencies: inconsistencies.into_iter().collect(),
            }));
        }
        let inconsistencies = self.check_aromatic_bonds(molecule);
        if !inconsistencies.is_empty() {
            return Ok(Solution::Determined(AromaticityDerivation {
                aromatic_systems: Vec::new(),
                inconsistencies,
            }));
        }
        if underdetermined {
            return Ok(Solution::Underdetermined(AromaticityDerivation::default()));
        }
        let rings = self.candidate_rings(molecule, config);
        let required_atoms: Vec<_> = molecule
            .atoms()
            .iter()
            .filter_map(|atom| {
                matches!(
                    atom.attributes().constraints.aromatic_valence(),
                    AromaticValenceForm::Aromatic(_)
                )
                .then_some(atom.id())
            })
            .collect();
        self.derive_from_rings(molecule, &rings, config, &required_atoms, |atom| {
            contributions[atom.index()]
        })
    }

    /// Perceive aromatic systems from localized Kekulé bonds, lone pairs, and any existing stored
    /// systems, and classify evidence inconsistencies without mutating the molecule.
    ///
    /// Atoms already in a stored aromatic system take their contribution from complete aromatic
    /// evidence (matching [`AromaticityPerceiver::derive`]); other ring atoms are classified from
    /// incident localized bond orders, [`AtomView::steric_number`](umol_graph_ir::ir::AtomView::steric_number),
    /// lone pairs, and unpaired electrons so that each contributing ring atom retains three
    /// in-plane σ-domains after π-transfer. Every ring double-bond contribution requires its
    /// double-bond partner to belong to the same candidate system.
    ///
    /// Non-literal bond orders or steric/spin fields on non-excluded ring atoms, or non-literal
    /// elements inspected by the active rule or exocyclic scope, yield [`Solution::Underdetermined`].
    /// Stored systems must reappear with equal members and frame-aligned compatible attributes;
    /// newly perceived systems whose member assertions disagree with perceived contributions report
    /// [`AromaticityInconsistency::AromaticValenceMismatch`] with prospective ids starting at
    /// `molecule.aromatic_systems().count()`.
    ///
    /// # Errors
    ///
    /// Returns an error when required model parameters are unavailable.
    /// Semantic model rejections use [`Solution::Contradictory`].
    pub fn derive_from_kekule(
        &self,
        molecule: &Molecule,
        config: AromaticityConfig,
    ) -> Result<Solution<AromaticityDerivation, AromaticityContradiction>, AromaticityError> {
        let rings = self.candidate_rings(molecule, config);
        let atom_count = molecule.atoms().count();
        let mut contributions = Vec::with_capacity(atom_count);
        let mut evidenced_assertions: Vec<Option<AtomConstraintForm>> =
            Vec::with_capacity(atom_count);
        let mut required_atoms = Vec::new();
        let mut inconsistencies = BTreeSet::new();
        let mut underdetermined = false;

        let inspects_atom_element = match self {
            Self::Hueckel(hueckel) => {
                matches!(&hueckel.element_scope, ElementScope::AllowList(list) if !list.is_empty())
            }
            Self::Hmo(hmo) => {
                !matches!(&hmo.element_scope, ElementScope::AllowList(list) if list.is_empty())
            }
            Self::Clar(_) => true,
        };
        let inspects_partner_element = match self {
            Self::Hueckel(hueckel) => {
                matches!(&hueckel.exocyclic_scope, ElementScope::AllowList(list) if !list.is_empty())
            }
            Self::Hmo(hmo) => {
                matches!(&hmo.exocyclic_scope, ElementScope::AllowList(list) if !list.is_empty())
            }
            Self::Clar(_) => false,
        };

        for view in molecule.atoms().iter() {
            let atom = view.id();
            if matches!(
                view.attributes().constraints.aromatic_valence(),
                AromaticValenceForm::Aromatic(_)
            ) {
                required_atoms.push(atom);
            }
            if view.aromatic_system_id().is_some() {
                evidenced_assertions.push(None);
                match read_aromatic_valence(molecule, atom) {
                    Ok(Some(value)) => contributions.push(KekuleContribution::Fixed(value)),
                    Ok(None) => {
                        underdetermined = true;
                        contributions.push(KekuleContribution::NotAromatic);
                    }
                    Err(inconsistency) => {
                        inconsistencies.insert(inconsistency);
                        contributions.push(KekuleContribution::NotAromatic);
                    }
                }
                continue;
            }
            let Some(evidence) = view
                .constraints()
                .evidenced(AtomConstraintKey::AromaticValence)
            else {
                inconsistencies.insert(aromatic_valence_inconsistency(molecule, atom));
                evidenced_assertions.push(None);
                contributions.push(KekuleContribution::NotAromatic);
                continue;
            };
            evidenced_assertions.push((!evidence.is_undetermined()).then_some(evidence.clone()));
            if matches!(
                evidence,
                AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic)
            ) || !rings.contains_atom(atom)
            {
                contributions.push(KekuleContribution::NotAromatic);
                continue;
            }

            let mut double: Option<(BondId, AtomId)> = None;
            let mut order_underdetermined = false;
            let mut order_excluded = false;
            for neighbor in view.neighbors() {
                let Some(order) = neighbor.bond().order().as_lit() else {
                    order_underdetermined = true;
                    break;
                };
                match order {
                    1 => {}
                    2 if double.is_none() => {
                        double = Some((neighbor.bond_id(), neighbor.atom_id()))
                    }
                    _ => {
                        order_excluded = true;
                        break;
                    }
                }
            }
            if order_underdetermined {
                underdetermined = true;
                contributions.push(KekuleContribution::NotAromatic);
                continue;
            }
            if order_excluded {
                contributions.push(KekuleContribution::NotAromatic);
                continue;
            }

            let (Some(steric_number), Some(lone_pairs), Some(unpaired)) = (
                view.steric_number().and_then(|value| value.as_lit()),
                view.lone_pairs().as_lit(),
                view.unpaired_electrons().count.as_lit(),
            ) else {
                underdetermined = true;
                contributions.push(KekuleContribution::NotAromatic);
                continue;
            };

            let mut exocyclic_partner = None;
            let contribution = match double {
                Some((bond, partner)) => {
                    if !rings.contains_atom(partner) {
                        if unpaired == 0 && steric_number == 3 {
                            exocyclic_partner = Some(partner);
                            KekuleContribution::Fixed(AromaticValence::Aromatic(0))
                        } else {
                            KekuleContribution::NotAromatic
                        }
                    } else if rings.contains_bond(bond) && steric_number + unpaired == 3 {
                        KekuleContribution::RingDouble { partner }
                    } else {
                        KekuleContribution::NotAromatic
                    }
                }
                None => {
                    if lone_pairs >= 1 && steric_number + unpaired == 4 {
                        KekuleContribution::Fixed(AromaticValence::Aromatic(2))
                    } else if unpaired == 0 && steric_number == 3 {
                        KekuleContribution::Fixed(AromaticValence::Aromatic(0))
                    } else {
                        KekuleContribution::NotAromatic
                    }
                }
            };

            if !matches!(contribution, KekuleContribution::NotAromatic) {
                if inspects_atom_element && view.element().as_lit().is_none() {
                    underdetermined = true;
                }
                if let Some(partner) = exocyclic_partner {
                    if inspects_partner_element
                        && molecule.atom(partner).element().as_lit().is_none()
                    {
                        underdetermined = true;
                    }
                }
            }
            contributions.push(contribution);
        }

        if !inconsistencies.is_empty() {
            return Ok(Solution::Determined(AromaticityDerivation {
                aromatic_systems: Vec::new(),
                inconsistencies: inconsistencies.into_iter().collect(),
            }));
        }
        let bond_inconsistencies = self.check_aromatic_bonds(molecule);
        if !bond_inconsistencies.is_empty() {
            return Ok(Solution::Determined(AromaticityDerivation {
                aromatic_systems: Vec::new(),
                inconsistencies: bond_inconsistencies,
            }));
        }
        if underdetermined {
            return Ok(Solution::Underdetermined(AromaticityDerivation::default()));
        }

        let aromatic_systems = match self.recognize_from_rings(
            molecule,
            &rings,
            config,
            |atom| !matches!(contributions[atom.index()], KekuleContribution::NotAromatic),
            |atom, members| match contributions[atom.index()] {
                KekuleContribution::NotAromatic => AromaticValence::NotAromatic,
                KekuleContribution::Fixed(value) => value,
                KekuleContribution::RingDouble { partner } => {
                    if members.contains(&partner) {
                        AromaticValence::Aromatic(1)
                    } else {
                        AromaticValence::NotAromatic
                    }
                }
            },
        )? {
            Solution::Determined(aromatic_systems) => aromatic_systems,
            Solution::Underdetermined(_) => {
                return Ok(Solution::Underdetermined(AromaticityDerivation::default()));
            }
            Solution::Contradictory(contradiction) => {
                return Ok(Solution::Contradictory(contradiction));
            }
        };

        let mut inconsistencies =
            self.check_aromatic_systems(molecule, &required_atoms, &aromatic_systems);
        let stored_count = molecule.aromatic_systems().count();
        let mut new_index = 0usize;
        for (atoms, attributes) in &aromatic_systems {
            let matches_stored = atoms
                .first()
                .and_then(|&first| molecule.atom(first).aromatic_system_id())
                .is_some_and(|id| {
                    let stored = molecule.aromatic_system(id);
                    stored.atom_ids().len() == atoms.len()
                        && stored
                            .atom_ids()
                            .all(|atom| atoms.binary_search(&atom).is_ok())
                });
            if matches_stored {
                continue;
            }
            let aromatic_system = AromaticSystemId((stored_count + new_index) as u32);
            new_index += 1;
            let ElectronCountsForm::Lit(electrons) = &attributes.electrons else {
                continue;
            };
            for (&atom, &count) in atoms.iter().zip(electrons) {
                if let Some(evidence) = &evidenced_assertions[atom.index()] {
                    if evidence
                        .meet(&AtomConstraintForm::aromatic_valence(
                            AromaticValenceForm::aromatic(count),
                        ))
                        .is_none()
                    {
                        inconsistencies.push(AromaticityInconsistency::AromaticValenceMismatch {
                            atom,
                            aromatic_system,
                        });
                    }
                }
            }
        }
        inconsistencies.sort_unstable();
        inconsistencies.dedup();
        Ok(Solution::Determined(AromaticityDerivation {
            aromatic_systems,
            inconsistencies,
        }))
    }

    /// Derive systems and inconsistencies for literal contributions and required aromatic atoms.
    /// The caller has read atom evidence and checked stored bond assertions. Required atoms
    /// come from own assertions or unanimous completion alternatives.
    pub(crate) fn derive_from_rings(
        &self,
        molecule: &Molecule,
        rings: &RingSet,
        config: AromaticityConfig,
        required_atoms: &[AtomId],
        electrons_at: impl Fn(AtomId) -> AromaticValence,
    ) -> Result<Solution<AromaticityDerivation, AromaticityContradiction>, AromaticityError> {
        let aromatic_systems = match self.recognize_from_rings(
            molecule,
            rings,
            config,
            |atom| matches!(electrons_at(atom), AromaticValence::Aromatic(_)),
            |atom, _| electrons_at(atom),
        )? {
            Solution::Determined(aromatic_systems) => aromatic_systems,
            Solution::Underdetermined(_) => {
                return Ok(Solution::Underdetermined(AromaticityDerivation::default()))
            }
            Solution::Contradictory(contradiction) => {
                return Ok(Solution::Contradictory(contradiction))
            }
        };
        let inconsistencies =
            self.check_aromatic_systems(molecule, required_atoms, &aromatic_systems);
        Ok(Solution::Determined(AromaticityDerivation {
            aromatic_systems,
            inconsistencies,
        }))
    }

    /// Classify negative bond evidence inside stored aromatic systems before searching.
    pub(crate) fn check_aromatic_bonds(
        &self,
        molecule: &Molecule,
    ) -> Vec<AromaticityInconsistency> {
        let mut inconsistencies = BTreeSet::new();
        for aromatic_system in molecule.aromatic_systems().iter() {
            for bond in aromatic_system.bonds() {
                if matches!(
                    bond.attributes().constraints.aromatic(),
                    BooleanForm::Lit(false)
                ) {
                    inconsistencies.insert(
                        AromaticityInconsistency::AromaticBondConstraintMismatch {
                            bond: bond.id(),
                            aromatic_system: aromatic_system.id(),
                        },
                    );
                }
            }
        }
        inconsistencies.into_iter().collect()
    }

    /// Compare a perceived partition with sorted member lists against aromatic requirements.
    /// Stored systems must have equal members and lattice-compatible attributes in a common frame.
    pub(crate) fn check_aromatic_systems(
        &self,
        molecule: &Molecule,
        required_atoms: &[AtomId],
        aromatic_systems: &[(Vec<AtomId>, AromaticSystemForm)],
    ) -> Vec<AromaticityInconsistency> {
        let mut membership: SmallVec<[(AtomId, usize); 32]> = if aromatic_systems.len() > 1 {
            aromatic_systems
                .iter()
                .enumerate()
                .flat_map(|(index, (atoms, _))| atoms.iter().map(move |&atom| (atom, index)))
                .collect()
        } else {
            SmallVec::new()
        };
        membership.sort_unstable_by_key(|&(atom, _)| atom);
        let aromatic_system_at = |atom| match aromatic_systems {
            [] => None,
            [(members, _)] => members.binary_search(&atom).ok().map(|_| 0),
            _ => membership
                .binary_search_by_key(&atom, |&(member, _)| member)
                .ok()
                .map(|index| membership[index].1),
        };
        let mut inconsistencies = Vec::new();
        for &atom in required_atoms {
            if aromatic_system_at(atom).is_none() {
                inconsistencies.push(AromaticityInconsistency::AromaticValenceFailure { atom });
            }
        }
        for bond in molecule.bonds().iter() {
            if matches!(
                bond.attributes().constraints.aromatic(),
                BooleanForm::Lit(true)
            ) {
                let [a, b] = bond.atom_ids();
                if aromatic_system_at(a).is_none_or(|index| aromatic_system_at(b) != Some(index)) {
                    inconsistencies.push(AromaticityInconsistency::AromaticBondConstraintFailure {
                        bond: bond.id(),
                    });
                }
            }
        }
        for aromatic_system in molecule.aromatic_systems().iter() {
            let mut members = aromatic_system.atom_ids();
            let member_count = members.len();
            let reproduced = members
                .next()
                .and_then(aromatic_system_at)
                .filter(|&index| {
                    aromatic_systems[index].0.len() == member_count
                        && members.all(|atom| aromatic_system_at(atom) == Some(index))
                });
            let compatible = reproduced.is_some_and(|index| {
                let stored = aromatic_system.attributes();
                if matches!(&stored.electrons, ElectronCountsForm::Lit(electrons) if electrons.len() != member_count)
                {
                    return false;
                }
                let (atoms, perceived) = &aromatic_systems[index];
                let stored_atoms: SmallVec<[AtomId; 16]> = aromatic_system.atom_ids().collect();
                DynPermutation::between(&stored_atoms, atoms)
                    .and_then(|action| stored.clone().reframe_by(&action))
                    .is_some_and(|reframed| reframed.is_compatible(perceived))
            });
            if !compatible {
                inconsistencies.push(AromaticityInconsistency::AromaticSystemFailure {
                    aromatic_system: aromatic_system.id(),
                });
            }
        }
        inconsistencies.sort_unstable();
        inconsistencies.dedup();
        inconsistencies
    }

    /// Plan a perceived system and discharge entailed member aromatic-valence assertions.
    pub(crate) fn plan_aromatic_system(
        &self,
        molecule: &Molecule,
        atoms: Vec<AtomId>,
        form: AromaticSystemForm,
    ) -> Edits {
        let mut edits = Edits::new();
        let mut changes = Vec::new();
        for (position, &atom) in atoms.iter().enumerate() {
            let Some(member) = molecule.atoms().get(atom) else {
                return Edits::new();
            };
            if let Some(asserted) = member
                .attributes()
                .constraints
                .get(AtomConstraintKey::AromaticValence)
            {
                let contribution = match &form.electrons {
                    ElectronCountsForm::Lit(counts) => counts
                        .get(position)
                        .map_or(NumForm::Undetermined, |&count| NumForm::Lit(count)),
                    ElectronCountsForm::Undetermined => NumForm::Undetermined,
                };
                let derived = AtomConstraintForm::aromatic_valence(AromaticValenceForm::aromatic(
                    contribution,
                ));
                if asserted.matches(&derived) {
                    changes.push((AtomHandle::Id(atom), Some(asserted.clone()), None));
                }
            }
        }
        edits.add_aromatic_system(atoms.into_iter().map(AtomHandle::Id).collect(), form);
        if !changes.is_empty() {
            edits.modify_atom_constraints(AtomConstraintKey::AromaticValence, changes);
        }
        edits
    }

    fn ring_request(&self) -> RingModel {
        let max_ring_size = match self {
            Self::Hueckel(hueckel) => hueckel.ring_limits.max_ring_size,
            Self::Hmo(_) => 22,
            Self::Clar(_) => 6,
        };
        RingModel {
            kind: RingSetKind::Relevant,
            max_ring_size,
        }
    }
}

fn ring_components<F>(rings: &RingSet, capable: F) -> Vec<BTreeSet<AtomId>>
where
    F: Fn(AtomId) -> bool,
{
    let mut components: Vec<BTreeSet<AtomId>> = Vec::new();
    for ring in rings.iter() {
        if !ring.atoms().iter().all(|&atom| capable(atom)) {
            continue;
        }
        let ring: BTreeSet<AtomId> = ring.atoms().iter().copied().collect();
        let (connected, disjoint): (Vec<_>, Vec<_>) = components
            .into_iter()
            .partition(|component| !component.is_disjoint(&ring));
        let mut merged = ring;
        for component in connected {
            merged.extend(component);
        }
        components = disjoint;
        components.push(merged);
    }
    components.sort();
    components
}

pub(super) fn exocyclic_double_bonds_in_scope(
    molecule: &Molecule,
    rings: &RingSet,
    exocyclic_scope: &ElementScope,
    atom: AtomId,
) -> bool {
    let mut double_partner = None;
    for neighbor in molecule.atom(atom).neighbors() {
        if matches!(neighbor.bond().order(), NumForm::Lit(2)) {
            if double_partner.is_some() {
                return false;
            }
            double_partner = Some(neighbor.atom_id());
        }
    }
    let Some(partner) = double_partner else {
        return true;
    };
    if rings.contains_atom(partner) {
        return false;
    }
    match exocyclic_scope {
        ElementScope::Any => true,
        ElementScope::AllowList(elements) => matches!(
            molecule.atom(partner).element(),
            ElementForm::Lit(element) if elements.contains(element)
        ),
    }
}

fn bond_exclusions(molecule: &Molecule) -> Vec<[AtomId; 2]> {
    molecule
        .bonds()
        .iter()
        .filter(|bond| {
            matches!(
                bond.attributes().constraints.aromatic(),
                BooleanForm::Lit(false)
            )
        })
        .map(|bond| bond.atom_ids())
        .collect()
}

/// Read complete aromatic evidence; a nonliteral count is None and a contradiction is Err.
pub(super) fn read_aromatic_valence(
    molecule: &Molecule,
    atom: AtomId,
) -> Result<Option<AromaticValence>, AromaticityInconsistency> {
    let view = molecule.atom(atom);
    if let Some(aromatic_system) = view
        .aromatic_system_id()
        .map(|id| molecule.aromatic_system(id))
    {
        if matches!(&aromatic_system.attributes().electrons, ElectronCountsForm::Lit(electrons) if electrons.len() != aromatic_system.atom_ids().len())
        {
            return Err(AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: aromatic_system.id(),
            });
        }
    }
    let constraints = view.constraints();
    let key = AtomConstraintKey::AromaticValence;
    match constraints.evidenced_complete(key) {
        Some(AtomConstraintForm::AromaticValence(value)) => Ok(value.as_lit()),
        None => Err(aromatic_valence_inconsistency(molecule, atom)),
        Some(_) => unreachable!("aromatic-valence reading preserves its key"),
    }
}

/// Classify bottom aromatic-valence evidence from the contributing assertions and relations.
fn aromatic_valence_inconsistency(molecule: &Molecule, atom: AtomId) -> AromaticityInconsistency {
    let view = molecule.atom(atom);
    if view
        .constraints()
        .asserted(AtomConstraintKey::AromaticValence)
        .is_none()
    {
        return AromaticityInconsistency::AromaticValenceFailure { atom };
    }
    if let Some(aromatic_system) = view.aromatic_system_id() {
        return AromaticityInconsistency::AromaticValenceMismatch {
            atom,
            aromatic_system,
        };
    }
    if let Some(neighbor) = view.neighbors().find(|neighbor| {
        matches!(
            neighbor.bond().constraints().aromatic(),
            BooleanForm::Lit(true)
        )
    }) {
        return AromaticityInconsistency::AromaticValenceBondMismatch {
            atom,
            bond: neighbor.bond_id(),
        };
    }
    AromaticityInconsistency::AromaticValenceFailure { atom }
}

#[cfg(test)]
mod tests {
    use std::mem;

    use rstest::*;
    use umol_chem::element::Element;
    use umol_graph_core::{RelevantCycleEnumerationAlgorithm, SimpleCycleEnumerationAlgorithm};
    use umol_graph_ir::ir::{
        AromaticSystemId, AromaticValenceForm, AtomConstraintForm, AtomConstraintKey, AtomForm,
        AtomId, BondConstraintKey, BondForm, ElectronCountsForm, ElementForm, Molecule,
        MoleculeEntries, NumForm, UnpairedElectronsForm,
    };
    use umol_graph_ir::{mol_dsl, mol_dsl_concrete};

    use super::*;
    use crate::ops::model::{AromaticityRule, AromaticityTieBreak, ElementScope, RingLimits};

    #[rstest]
    fn test_aromaticity_config_default() {
        assert_eq!(
            AromaticityConfig::default(),
            AromaticityConfig {
                ring_config: RingConfig {
                    simple_cycle_algorithm: SimpleCycleEnumerationAlgorithm::ReadTarjan,
                    relevant_cycle_algorithm: RelevantCycleEnumerationAlgorithm::Vismara,
                },
                connected_components_algorithm: ConnectedComponentsAlgorithm::Bfs,
                maximum_independent_set_algorithm: MaximumIndependentSetAlgorithm::BranchAndBound,
            }
        );
    }

    #[rstest]
    #[case::fused_pair(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]}"#),
        &[], vec![(0..10).collect()], vec![(0..10).collect()]
    )]
    #[case::incapable_ring_atom(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]}"#),
        &[0], vec![vec![4, 5, 6, 7, 8, 9]], vec![(1..10).collect()]
    )]
    #[case::coupled_rings(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]]}"#),
        &[], vec![(0..6).collect(), (6..12).collect()], vec![(0..12).collect()]
    )]
    #[case::non_aromatic_link(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [5 6 "1#a!"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]]}"#),
        &[], vec![(0..6).collect(), (6..12).collect()], vec![(0..6).collect(), (6..12).collect()]
    )]
    #[case::acyclic(
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :bonds [[0 1 "1"] [1 2 "1"]]}"#),
        &[], vec![], vec![]
    )]
    fn test_aromaticity_perceiver_candidate_components(
        #[values(
            AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
            AromaticityRule::Hmo { stabilization_threshold: 0.0 },
            AromaticityRule::Clar
        )]
        rule: AromaticityRule,
        #[case] molecule: Molecule,
        #[case] excluded: &[u32],
        #[case] ring_components: Vec<Vec<u32>>,
        #[case] pi_components: Vec<Vec<u32>>,
    ) {
        let expected = if matches!(rule, AromaticityRule::Hmo { .. }) {
            pi_components
        } else {
            ring_components
        };
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule,
            tie_break: AromaticityTieBreak::Strict,
        });
        let rings = perceiver.candidate_rings(&molecule, AromaticityConfig::default());
        assert_eq!(
            perceiver.candidate_components(&molecule, &rings, |atom| !excluded.contains(&atom.0)),
            expected
                .into_iter()
                .map(|atoms| atoms.into_iter().map(AtomId).collect::<BTreeSet<_>>())
                .collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::hueckel_rings_and_union(
        AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
        4, &[], vec![(0..6).collect(), (0..10).collect(), vec![4, 5, 6, 7, 8, 9]]
    )]
    #[case::hueckel_rings_only(
        AromaticityRule::Hueckel { ring_limits: RingLimits { include_unions: false, ..Default::default() } },
        4, &[], vec![(0..6).collect(), vec![4, 5, 6, 7, 8, 9]]
    )]
    #[case::hueckel_incapable_member(
        AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
        4, &[0], vec![vec![4, 5, 6, 7, 8, 9]]
    )]
    #[case::hueckel_non_ring_atom(
        AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
        11, &[], vec![]
    )]
    #[case::hmo_pi_component(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        4, &[], vec![(0..12).collect()]
    )]
    #[case::hmo_incapable_member(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        4, &[0], vec![(1..12).collect()]
    )]
    #[case::hmo_non_ring_atom(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        11, &[], vec![(0..12).collect()]
    )]
    #[case::hmo_short_component(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        0, &[2, 3, 4, 5, 6, 7, 8, 9, 10, 11], vec![]
    )]
    #[case::hmo_incapable_atom(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        4, &[4], vec![]
    )]
    #[case::clar_rings(
        AromaticityRule::Clar, 4, &[], vec![(0..6).collect(), vec![4, 5, 6, 7, 8, 9]]
    )]
    #[case::clar_incapable_member(
        AromaticityRule::Clar, 4, &[0], vec![vec![4, 5, 6, 7, 8, 9]]
    )]
    #[case::clar_non_ring_atom(
        AromaticityRule::Clar, 11, &[], vec![]
    )]
    fn test_aromaticity_perceiver_candidate_aromatic_systems(
        #[case] rule: AromaticityRule,
        #[case] atom: u32,
        #[case] excluded: &[u32],
        #[case] expected: Vec<Vec<u32>>,
    ) {
        let molecule = mol_dsl!(
            r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"] [9 10 "1"] [10 11 "1"]]}"#
        );
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule,
            tie_break: AromaticityTieBreak::Strict,
        });
        let rings = perceiver.candidate_rings(&molecule, AromaticityConfig::default());
        assert_eq!(
            perceiver.candidate_aromatic_systems(&molecule, &rings, AtomId(atom), |atom| !excluded
                .contains(&atom.0)),
            expected
                .into_iter()
                .map(|atoms| atoms.into_iter().map(AtomId).collect::<BTreeSet<_>>())
                .collect::<Vec<_>>()
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::hueckel_fused_merged(
        AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]}"#),
        vec![(0..10).map(AtomId).collect::<Vec<_>>()]
    )]
    #[case::hueckel_coupled_ordered(
        AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [5 6 "1"]
                    [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]]}"#),
        vec![
            (0..6).map(AtomId).collect::<Vec<_>>(),
            (6..12).map(AtomId).collect::<Vec<_>>(),
        ]
    )]
    #[case::hmo_ring(
        AromaticityRule::Hmo { stabilization_threshold: 0.0 },
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        vec![(0..6).map(AtomId).collect::<Vec<_>>()]
    )]
    #[case::clar_sextet(
        AromaticityRule::Clar,
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]}"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5)]]
    )]
    fn test_aromaticity_perceiver_recognize_decomposition(
        #[case] rule: AromaticityRule,
        #[case] molecule: Molecule,
        #[case] expected: Vec<Vec<AtomId>>,
    ) {
        // The selection relies on the perception contract: one decomposition
        // per input — pairwise-disjoint systems with sorted member lists, in
        // a deterministic order.
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule,
            tie_break: AromaticityTieBreak::Strict,
        });
        let electrons = |_: AtomId| AromaticValence::Aromatic(1);
        let config = AromaticityConfig::default();
        let rings = perceiver.candidate_rings(&molecule, config);
        let Solution::Determined(first) = perceiver
            .recognize_from_rings(
                &molecule,
                &rings,
                config,
                |atom| matches!(electrons(atom), AromaticValence::Aromatic(_)),
                |atom, _| electrons(atom),
            )
            .unwrap()
        else {
            panic!("perception did not determine");
        };
        let members: Vec<Vec<AtomId>> = first.iter().map(|(atoms, _)| atoms.clone()).collect();
        assert_eq!(members, expected);
        for (index, (atoms, _)) in first.iter().enumerate() {
            assert!(atoms.windows(2).all(|pair| pair[0] < pair[1]));
            for (other_index, (other, _)) in first.iter().enumerate() {
                if index != other_index {
                    assert!(atoms.iter().all(|atom| !other.contains(atom)));
                }
            }
        }
        let Solution::Determined(second) = perceiver
            .recognize(&molecule, config, electrons)
            .unwrap()
        else {
            panic!("perception did not determine");
        };
        assert_eq!(first, second);
    }

    #[rstest]
    #[case::excluded_ring(
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        vec![],
    )]
    #[case::peripheral_exclusion(
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [4 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 5 "1"]]}"#),
        vec![vec![AtomId(4), AtomId(5), AtomId(6), AtomId(7), AtomId(8), AtomId(9)]],
    )]
    #[case::separate_aromatic_systems(
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 6 "1"]
                    [0 6 "1#a!"]]}"#),
        vec![(0..6).map(AtomId).collect(), (6..12).map(AtomId).collect()],
    )]
    #[case::excluded_chord(
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 3 "1#a!"]]}"#),
        vec![],
    )]
    #[case::coronene_hub_exclusion_with_separate_benzene(
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"
                    "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C" "C"
                    "C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 10 "1"] [10 11 "1"] [11 12 "1"]
                    [12 13 "1"] [13 14 "1"] [14 15 "1"] [15 16 "1"] [16 17 "1"] [17 18 "1"]
                    [18 19 "1"] [19 20 "1"] [20 21 "1"] [21 22 "1"] [22 23 "1"] [23 6 "1"]
                    [0 6 "1"] [1 9 "1"] [2 12 "1"] [3 15 "1"] [4 18 "1"] [5 21 "1"]
                    [24 25 "1"] [25 26 "1"] [26 27 "1"] [27 28 "1"] [28 29 "1"] [29 24 "1"]]}"#),
        vec![(24..30).map(AtomId).collect()],
    )]
    fn test_aromaticity_perceiver_recognize_constraints(
        #[case] molecule: Molecule,
        #[case] members: Vec<Vec<AtomId>>,
        #[values(
            AromaticityRule::Hueckel { ring_limits: RingLimits::default() },
            AromaticityRule::Hmo { stabilization_threshold: 0.1 },
            AromaticityRule::Clar,
        )]
        rule: AromaticityRule,
    ) {
        let expected: Vec<_> = members
            .into_iter()
            .map(|atoms| {
                let form = AromaticSystemForm {
                    electrons: ElectronCountsForm::Lit(vec![1; atoms.len()]),
                    charge: NumForm::Lit(0),
                    unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                    constraints: Default::default(),
                };
                (atoms, form)
            })
            .collect();
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule,
            tie_break: AromaticityTieBreak::Strict,
        });
        let config = AromaticityConfig::default();
        let electrons_at = |_| AromaticValence::Aromatic(1);
        assert_eq!(
            perceiver.recognize(&molecule, config, electrons_at),
            Ok(Solution::Determined(expected.clone())),
        );
        let rings = perceiver.candidate_rings(&molecule, config);
        let can_contribute = |atom| matches!(electrons_at(atom), AromaticValence::Aromatic(_));
        let electrons_in = |atom, _: &[AtomId]| electrons_at(atom);
        let mut direct = match perceiver {
            AromaticityPerceiver::Hueckel(hueckel) => {
                hueckel.recognize_from_rings(&molecule, &rings, &can_contribute, &electrons_in)
            }
            AromaticityPerceiver::Hmo(hmo) => hmo
                .recognize_from_rings(
                    &molecule,
                    &rings,
                    config.connected_components_algorithm,
                    &can_contribute,
                    &electrons_in,
                )
                .unwrap(),
            AromaticityPerceiver::Clar(clar) => clar
                .recognize_from_rings(
                    &molecule,
                    &rings,
                    config.maximum_independent_set_algorithm,
                    &can_contribute,
                    &electrons_in,
                )
                .unwrap(),
        };
        direct.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(direct, expected);
    }

    #[rstest]
    #[case::undetermined_any(ElementScope::Any, ElementForm::Undetermined, vec![1; 6], true)]
    #[case::undetermined_allow_list(ElementScope::AllowList(vec![Element::C]), ElementForm::Undetermined, vec![1; 6], false)]
    #[case::carbon_any(ElementScope::Any, ElementForm::Lit(Element::C), vec![1; 6], true)]
    #[case::carbon_allow_list(ElementScope::AllowList(vec![Element::C]), ElementForm::Lit(Element::C), vec![1; 6], true)]
    #[case::nitrogen_any(ElementScope::Any, ElementForm::Lit(Element::N), vec![1; 6], true)]
    #[case::nitrogen_excluded(ElementScope::AllowList(vec![Element::C]), ElementForm::Lit(Element::N), vec![1; 6], false)]
    #[case::zero_contributions(ElementScope::Any, ElementForm::Undetermined, vec![0, 2, 0, 2, 0, 2], true)]
    fn test_aromaticity_perceiver_recognize_scope(
        #[case] scope: ElementScope,
        #[case] element: ElementForm,
        #[case] contributions: Vec<i64>,
        #[case] accepted: bool,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: (0..6)
                .map(|_| AtomForm {
                    element: element.clone(),
                    ..Default::default()
                })
                .collect(),
            bonds: (0..6)
                .map(|atom| {
                    (
                        AtomId(atom),
                        AtomId((atom + 1) % 6),
                        BondForm::from_order(1),
                    )
                })
                .collect(),
            ..Default::default()
        });
        let original = molecule.clone();
        let model = AromaticityModel {
            element_scope: scope,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::Strict,
        };
        let expected = if accepted {
            vec![(
                (0..6).map(AtomId).collect(),
                AromaticSystemForm {
                    electrons: ElectronCountsForm::Lit(contributions.clone()),
                    charge: NumForm::Lit(0),
                    unpaired_electrons: UnpairedElectronsForm::closed_shell(),
                    constraints: Default::default(),
                },
            )]
        } else {
            Vec::new()
        };
        assert_eq!(
            AromaticityPerceiver::new(&model).recognize(
                &molecule,
                AromaticityConfig::default(),
                |atom| AromaticValence::Aromatic(contributions[atom.index()]),
            ),
            Ok(Solution::Determined(expected)),
        );
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::pyridone_daylight(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5)]],
    )]
    #[case::pyridone_mdl(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        vec![],
    )]
    #[case::exocyclic_methylene_daylight(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        vec![],
    )]
    #[case::exocyclic_methylene_permissive(
        AromaticityModel::permissive(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5)]],
    )]
    #[case::tropylium_mdl(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["C#c+#a0" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        }"#),
        vec![(0..7).map(AtomId).collect()],
    )]
    #[case::cyclic_double_partner_permissive(
        AromaticityModel::permissive(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "C" "C" "C"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "2"] [6 7 "1"] [7 8 "1"] [8 6 "1"]]
        }"#),
        vec![],
    )]
    #[case::cumulated_double_bonds_permissive(
        AromaticityModel::permissive(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "O" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [0 6 "2"] [0 7 "2"]]
        }"#),
        vec![],
    )]
    #[case::acenaphthenequinone_union_rejection(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#a"
                    "C#a0" "C#a0" "O" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [3 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "1"] [9 4 "1"]
                    [5 10 "1"] [10 11 "1"] [11 9 "1"]
                    [10 12 "2"] [11 13 "2"]]
        }"#),
        vec![(0..10).map(AtomId).collect()],
    )]
    #[case::cyclopropenone_two_electrons(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"] [0 3 "2"]]
        }"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2)]],
    )]
    #[case::squaric_acid_two_electrons(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a0" "C#a" "C#a" "O" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"] [0 4 "2"] [1 5 "2"]]
        }"#),
        vec![vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3)]],
    )]
    #[case::hmo_exocyclic_excluded_without_missing_params(
        AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C, Element::N]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Hmo { stabilization_threshold: 0.5 },
            tie_break: AromaticityTieBreak::Strict,
        },
        mol_dsl!(r#"{
            :atoms ["C#a0" "C#a" "C#a" "C#a" "C#a" "N#a2" "O"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        vec![],
    )]
    fn test_aromaticity_perceiver_recognize_exocyclic_and_unions(
        #[case] model: AromaticityModel,
        #[case] molecule: Molecule,
        #[case] expected_members: Vec<Vec<AtomId>>,
    ) {
        let Solution::Determined(systems) = AromaticityPerceiver::new(&model)
            .recognize(
                &molecule,
                AromaticityConfig::default(),
                |atom| match molecule
                    .atom(atom)
                    .attributes()
                    .constraints
                    .aromatic_valence()
                {
                    AromaticValenceForm::Aromatic(NumForm::Lit(n)) => AromaticValence::Aromatic(*n),
                    _ => AromaticValence::NotAromatic,
                },
            )
            .unwrap()
        else {
            panic!("expected Determined");
        };
        let actual: Vec<Vec<AtomId>> = systems.into_iter().map(|(atoms, _)| atoms).collect();
        assert_eq!(actual, expected_members);
    }

    fn any_hueckel() -> AromaticityPerceiver {
        AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::Strict,
        })
    }

    fn aromatic(element: Element, pi: i64) -> AtomForm {
        let mut atom = AtomForm::from_element(element);
        atom.charge = NumForm::Lit(0);
        atom.unpaired_electrons = UnpairedElectronsForm::closed_shell();
        atom.constraints.set(AtomConstraintForm::AromaticValence(
            AromaticValenceForm::Aromatic(NumForm::Lit(pi)),
        ));
        atom
    }

    fn pyrrole() -> Molecule {
        let atoms = vec![
            aromatic(Element::N, 2),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
            aromatic(Element::C, 1),
        ];
        let bonds: Vec<_> = (0..5)
            .map(|i| (AtomId(i), AtomId((i + 1) % 5), BondForm::from_order(1)))
            .collect();
        Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        })
    }

    fn run_full(
        perceiver: &AromaticityPerceiver,
        molecule: &mut Molecule,
    ) -> Solution<(), AromaticityContradiction> {
        let outcome = perceiver
            .recognize(molecule, AromaticityConfig::default(), |v| {
                match molecule.atom(v).attributes().constraints.aromatic_valence() {
                    AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                        AromaticValence::Aromatic(*n)
                    }
                    _ => AromaticValence::NotAromatic,
                }
            })
            .unwrap();
        match outcome {
            Solution::Determined(aromatic_systems) => {
                let edits: Edits = aromatic_systems
                    .into_iter()
                    .flat_map(|(atoms, form)| perceiver.plan_aromatic_system(molecule, atoms, form))
                    .collect();
                *molecule = mem::take(molecule).apply(edits).unwrap();
                Solution::Determined(())
            }
            Solution::Underdetermined(_) => Solution::Underdetermined(()),
            Solution::Contradictory(c) => Solution::Contradictory(c),
        }
    }

    #[rstest]
    #[case::missing_evidence(
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                    [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        }"#),
        AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: (0..6).map(|id| {
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(id) }
            }).collect(),
        },
    )]
    #[case::zero_contribution(
        mol_dsl!(r#"{
            :atoms ["C#a" "C#a" "C#a" "C#a" "C#a" "C#a" "C#c+#a0"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                    [4 5 "1"] [5 6 "1"] [6 0 "1"]]
        }"#),
        AromaticityDerivation {
            aromatic_systems: vec![(
                (0..7).map(AtomId).collect(),
                AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 1, 1, 0])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        },
    )]
    fn test_aromaticity_perceiver_derive_membership(
        #[case] molecule: Molecule,
        #[case] expected: AromaticityDerivation,
    ) {
        assert_eq!(
            AromaticityPerceiver::new(&AromaticityModel::daylight())
                .derive(&molecule, AromaticityConfig::default()),
            Ok(Solution::Determined(expected)),
        );
    }

    #[rstest]
    #[case::daylight_furan(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["O#n1#a2" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"] [4 0 "1#a"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4)],
                AromaticSystemForm::from_electrons(vec![2, 1, 1, 1, 1])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::mdl_furan(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["O#n1#a2" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"] [4 0 "1#a"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(0) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(1) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(2) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(3) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(4) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(0) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(1) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(2) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(3) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(4) },
            ],
        }),
    )]
    #[case::missing_and_extra_projections(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#h" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#a" "C"]
            :bonds [[0 1 "1#a!"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"] [6 7 "1#a"]]
            :aromatic-systems [{
                :atoms [0 1 2 3 4 5]
                :attrs "[1,1,1,1,1,1]"
            }]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            }],
        }),
    )]
    #[case::vacuous_projections(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a*" "C#a*" "C#a*" "C#a*" "C#a*" "C#a*"]
            :bonds [[0 1 "1#a*"] [1 2 "1#a*"] [2 3 "1#a*"] [3 4 "1#a*"]
                    [4 5 "1#a*"] [5 0 "1#a*"]]
            :aromatic-systems [{
                :atoms [0 1 2 3 4 5]
                :attrs "[1,1,1,1,1,1]"
            }]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![
                    AtomId(0),
                    AtomId(1),
                    AtomId(2),
                    AtomId(3),
                    AtomId(4),
                    AtomId(5),
                ],
                AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 1, 1])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::electron_contribution(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{
                :atoms [0 1 2 3 4 5]
                :attrs "[2,0,1,1,1,1]"
            }]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![
                AromaticityInconsistency::AromaticValenceMismatch {
                    atom: AtomId(0),
                    aromatic_system: AromaticSystemId(0),
                },
                AromaticityInconsistency::AromaticValenceMismatch {
                    atom: AtomId(1),
                    aromatic_system: AromaticSystemId(0),
                },
            ],
        }),
    )]
    #[case::conformant_aromatic_system(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
            :aromatic-systems [{
                :atoms [0 1 2 3 4 5]
                :attrs "[1,1,1,1,1,1]"
            }]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![
                    AtomId(0),
                    AtomId(1),
                    AtomId(2),
                    AtomId(3),
                    AtomId(4),
                    AtomId(5),
                ],
                AromaticSystemForm::from_electrons(vec![1, 1, 1, 1, 1, 1])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::short_counts(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,2]"}]}"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }],
        }),
    )]
    #[case::long_counts(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{:atoms ["C" "C" "C"] :aromatic-systems [{:atoms [0 1 2] :attrs "[1,2,0,5]"}]}"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }],
        }),
    )]
    #[case::existing_aromatic_system_rejected(
        AromaticityModel::mdl(),
        mol_dsl!(r#"{
            :atoms ["O#n1#a2" "C#h#a" "C#h#a" "C#h#a" "C#h#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"] [4 0 "1#a"]]
            :aromatic-systems [{
                :atoms [0 1 2 3 4]
                :attrs "[2,1,1,1,1]"
            }]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(0) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(1) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(2) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(3) },
                AromaticityInconsistency::AromaticValenceFailure { atom: AtomId(4) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(0) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(1) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(2) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(3) },
                AromaticityInconsistency::AromaticBondConstraintFailure { bond: BondId(4) },
                AromaticityInconsistency::AromaticSystemFailure {
                    aromatic_system: AromaticSystemId(0),
                },
            ],
        }),
    )]
    #[case::bond_mismatch_unknown_first(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a+" "C" "C" "C" "C" "C" "C"]
            :bonds [[1 2 "1#a!"] [2 3 "1"] [3 4 "1"]
                    [4 5 "1"] [5 6 "1"] [6 1 "1"]]
            :aromatic-systems [{:atoms [1 2 3 4 5 6] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            }],
        }),
    )]
    #[case::bond_mismatch_unknown_last(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C" "C" "C" "C" "C" "C" "C#a+"]
            :bonds [[0 1 "1#a!"] [1 2 "1"] [2 3 "1"]
                    [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticBondConstraintMismatch {
                bond: BondId(0),
                aromatic_system: AromaticSystemId(0),
            }],
        }),
    )]
    #[case::non_ground_assertion(
        AromaticityModel::daylight(),
        mol_dsl!(r#"{
            :atoms ["C#a+" "C#a" "C#a" "C#a" "C#a" "C#a"]
            :bonds [[0 1 "1#a"] [1 2 "1#a"] [2 3 "1#a"] [3 4 "1#a"]
                    [4 5 "1#a"] [5 0 "1#a"]]
        }"#),
        Solution::Underdetermined(AromaticityDerivation::default()),
    )]
    fn test_aromaticity_perceiver_derive(
        #[case] model: AromaticityModel,
        #[case] molecule: Molecule,
        #[case] expected: Solution<AromaticityDerivation, AromaticityContradiction>,
    ) {
        let original = molecule.clone();
        assert_eq!(
            AromaticityPerceiver::new(&model)
                .derive(&molecule, AromaticityConfig::default())
                .unwrap(),
            expected
        );
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::dihydropteridine_hueckel(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 9 "1"] [9 0 "1"]
                    [4 5 "2"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "2"]]
        }"#),
        Solution::Determined(AromaticityDerivation::default()),
    )]
    #[case::dihydropteridine_hmo(
        AromaticityModel {
            rule: AromaticityRule::Hmo { stabilization_threshold: 0.1 },
            ..AromaticityModel::daylight()
        },
        mol_dsl_concrete!(r#"{
            :atoms ["C#h" "N#n" "C#h" "N#n" "C" "N#n" "C#h2" "C#h2" "N#n" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 9 "1"] [9 0 "1"]
                    [4 5 "2"] [5 6 "1"] [6 7 "1"] [7 8 "1"] [8 9 "2"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![AtomId(0), AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5), AtomId(8), AtomId(9)],
                AromaticSystemForm::from_electrons(vec![1; 8])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::asymmetric_naphthalene_clar(
        AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
        mol_dsl_concrete!(r#"{
            :atoms ["C#h" "C#h" "C" "C#h" "C#h" "C#h" "C#h" "C" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 6 "1"]
                    [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 0 "1"] [2 7 "1"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![AtomId(2), AtomId(3), AtomId(4), AtomId(5), AtomId(6), AtomId(7)],
                AromaticSystemForm::from_electrons(vec![1; 6])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::phenol_clar(
        AromaticityModel { rule: AromaticityRule::Clar, ..AromaticityModel::daylight() },
        mol_dsl_concrete!(r#"{
            :atoms ["O#h#n2" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 6 "2"] [6 1 "1"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5), AtomId(6)],
                AromaticSystemForm::from_electrons(vec![1; 6])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::stored_and_kekule_biphenyl(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["C#h" "C#h" "C#h" "C#h" "C#h" "C"
                    "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [5 6 "1"]
                    [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 10 "1"] [10 11 "2"] [11 6 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![
                (
                    (0..6).map(AtomId).collect(),
                    AromaticSystemForm::from_electrons(vec![1; 6])
                        .with_charge(0)
                        .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
                ),
                (
                    (6..12).map(AtomId).collect(),
                    AromaticSystemForm::from_electrons(vec![1; 6])
                        .with_charge(0)
                        .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
                ),
            ],
            inconsistencies: vec![],
        }),
    )]
    #[case::stored_nonconforming_furan_mdl(
        AromaticityModel::mdl(),
        mol_dsl_concrete!(r#"{
            :atoms ["O#n" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4] :attrs "[2,1,1,1,1]"}]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![],
            inconsistencies: vec![AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            }],
        }),
    )]
    #[case::stored_fused_with_kekule_naphthalene(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["C#h" "C#h" "C#h" "C" "C" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]
                    [3 6 "1"] [6 7 "2"] [7 8 "1"] [8 9 "2"] [9 4 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]"}]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                (0..10).map(AtomId).collect(),
                AromaticSystemForm::from_electrons(vec![1; 10])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![AromaticityInconsistency::AromaticSystemFailure {
                aromatic_system: AromaticSystemId(0),
            }],
        }),
    )]
    #[case::wildcard_ring_atom_allow_list(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["*#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        }"#),
        Solution::Underdetermined(AromaticityDerivation::default()),
    )]
    #[case::wildcard_ring_atom_permissive(
        AromaticityModel::permissive(),
        mol_dsl_concrete!(r#"{
            :atoms ["*#h" "C#h" "C#h" "C#h" "C#h" "C#h"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "2"] [3 4 "1"] [4 5 "2"] [5 0 "1"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                (0..6).map(AtomId).collect(),
                AromaticSystemForm::from_electrons(vec![1; 6])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    #[case::wildcard_saturated_ring_atom_allow_list(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["*#h2" "C#h2" "C#h2" "C#h2" "C#h2" "C#h2"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        }"#),
        Solution::Determined(AromaticityDerivation::default()),
    )]
    #[case::wildcard_exocyclic_partner_daylight(
        AromaticityModel::daylight(),
        mol_dsl_concrete!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h#n" "*"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        Solution::Underdetermined(AromaticityDerivation::default()),
    )]
    #[case::wildcard_exocyclic_partner_mdl(
        AromaticityModel::mdl(),
        mol_dsl_concrete!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h#n" "*"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        Solution::Determined(AromaticityDerivation::default()),
    )]
    #[case::wildcard_exocyclic_partner_permissive(
        AromaticityModel::permissive(),
        mol_dsl_concrete!(r#"{
            :atoms ["C" "C#h" "C#h" "C#h" "C#h" "N#h#n" "*"]
            :bonds [[0 1 "1"] [1 2 "2"] [2 3 "1"] [3 4 "2"] [4 5 "1"] [5 0 "1"] [0 6 "2"]]
        }"#),
        Solution::Determined(AromaticityDerivation {
            aromatic_systems: vec![(
                (0..6).map(AtomId).collect(),
                AromaticSystemForm::from_electrons(vec![0, 1, 1, 1, 1, 2])
                    .with_charge(0)
                    .with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
            )],
            inconsistencies: vec![],
        }),
    )]
    fn test_aromaticity_perceiver_derive_from_kekule(
        #[case] model: AromaticityModel,
        #[case] molecule: Molecule,
        #[case] expected: Solution<AromaticityDerivation, AromaticityContradiction>,
    ) {
        let original = molecule.clone();
        assert_eq!(
            AromaticityPerceiver::new(&model)
                .derive_from_kekule(&molecule, AromaticityConfig::default())
                .unwrap(),
            expected
        );
        assert_eq!(molecule, original);
    }

    #[rstest]
    #[case::equal(
        vec![0, 1, 2], vec![0, 1, 2],
        AromaticSystemForm::from_electrons(vec![2, 1, 0]),
        AromaticSystemForm::from_electrons(vec![2, 1, 0]), vec![]
    )]
    #[case::reframed(
        vec![2, 0, 1], vec![0, 1, 2],
        AromaticSystemForm::from_electrons(vec![0, 2, 1]),
        AromaticSystemForm::from_electrons(vec![2, 1, 0]), vec![]
    )]
    #[case::undetermined(
        vec![2, 0, 1], vec![0, 1, 2], AromaticSystemForm::default(),
        AromaticSystemForm::from_electrons(vec![2, 1, 0]).with_charge(0), vec![]
    )]
    #[case::partial_charge(
        vec![0, 1, 2], vec![0, 1, 2],
        AromaticSystemForm::from_electrons(vec![2, 1, 0]).with_charge(NumForm::lit_set([0, 1])),
        AromaticSystemForm::from_electrons(vec![2, 1, 0]).with_charge(0), vec![]
    )]
    #[case::different_members(
        vec![0, 1, 2], vec![0, 1, 3], AromaticSystemForm::default(),
        AromaticSystemForm::default(), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::larger_perceived_system(
        vec![0, 1, 2], vec![0, 1, 2, 3], AromaticSystemForm::default(),
        AromaticSystemForm::default(), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::short_counts(
        vec![0, 1, 2], vec![0, 1, 2], AromaticSystemForm::from_electrons(vec![2, 1]),
        AromaticSystemForm::default(), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::long_counts(
        vec![0, 1, 2], vec![0, 1, 2], AromaticSystemForm::from_electrons(vec![2, 1, 0, 1]),
        AromaticSystemForm::default(), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::different_contributions(
        vec![0, 1, 2], vec![0, 1, 2], AromaticSystemForm::from_electrons(vec![2, 1, 0]),
        AromaticSystemForm::from_electrons(vec![1, 1, 1]), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::different_frame(
        vec![2, 0, 1], vec![0, 1, 2], AromaticSystemForm::from_electrons(vec![2, 1, 0]),
        AromaticSystemForm::from_electrons(vec![2, 1, 0]), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::different_charge(
        vec![0, 1, 2], vec![0, 1, 2], AromaticSystemForm::default().with_charge(1),
        AromaticSystemForm::default().with_charge(0), vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    #[case::different_spin(
        vec![0, 1, 2], vec![0, 1, 2],
        AromaticSystemForm::default().with_unpaired_electrons(UnpairedElectronsForm::closed_shell()),
        AromaticSystemForm::default().with_unpaired_electrons(UnpairedElectronsForm { count: NumForm::Lit(1), multiplicity: NumForm::Lit(2) }),
        vec![AromaticityInconsistency::AromaticSystemFailure { aromatic_system: AromaticSystemId(0) }]
    )]
    fn test_aromaticity_perceiver_check_aromatic_systems(
        #[case] stored_atoms: Vec<u32>,
        #[case] perceived_atoms: Vec<u32>,
        #[case] stored: AromaticSystemForm,
        #[case] perceived: AromaticSystemForm,
        #[case] expected: Vec<AromaticityInconsistency>,
    ) {
        let molecule = Molecule::from_entries(MoleculeEntries {
            atoms: vec![AtomForm::default(); 4],
            aromatic: vec![(stored_atoms.into_iter().map(AtomId).collect(), stored)],
            ..MoleculeEntries::default()
        });
        assert_eq!(
            AromaticityPerceiver::new(&AromaticityModel::daylight()).check_aromatic_systems(
                &molecule,
                &[],
                &[(perceived_atoms.into_iter().map(AtomId).collect(), perceived)],
            ),
            expected,
        );
    }

    #[rstest]
    #[case::benzene(
        mol_dsl!(r#"{
            :atoms ["C#c0#u0#s1#a" "C#c0#u0#s1#a" "C#c0#u0#s1#a"
                    "C#c0#u0#s1#a" "C#c0#u0#s1#a" "C#c0#u0#s1#a"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
        }"#),
        mol_dsl!(r#"{
            :atoms ["C#c0#u0#s1" "C#c0#u0#s1" "C#c0#u0#s1"
                    "C#c0#u0#s1" "C#c0#u0#s1" "C#c0#u0#s1"]
            :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]
            :aromatic-systems [{:atoms [0 1 2 3 4 5] :attrs "[1,1,1,1,1,1]#c0#u0#s1"}]
        }"#),
    )]
    fn test_aromaticity_perceiver_plan_aromatic_system_perception(
        #[case] mut molecule: Molecule,
        #[case] expected: Molecule,
    ) {
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::Strict,
        });
        let solution = run_full(&perceiver, &mut molecule);
        assert_eq!(solution, Solution::Determined(()));
        assert_eq!(molecule, expected);
    }

    #[rstest]
    fn test_aromaticity_perceiver_clar_heterocycle() {
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::Any,
            exocyclic_scope: ElementScope::Any,
            rule: AromaticityRule::Clar,
            tie_break: AromaticityTieBreak::Strict,
        });
        let mut molecule = pyrrole();
        let solution = run_full(&perceiver, &mut molecule);
        assert!(matches!(
            solution,
            Solution::Contradictory(AromaticityContradiction::ClarNonBenzenoid(_))
        ));
    }

    #[rstest]
    #[case::cyclopropenium_cation(
        mol_dsl_concrete!(r#"{:atoms ["C #h #a" "C #h #a" "C #c+ #h #a0"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 0 "1"]]}"#),
        0, vec![1, 1, 0], vec![0, 0, 1], vec![1, 1, 0],
    )]
    #[case::cot_dianion(
        mol_dsl_concrete!(r#"{:atoms ["C #h #a" "C #c- #h #a2" "C #h #a" "C #h #a"
                                "C #h #a" "C #c- #h #a2" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"]
                               [4 5 "1"] [5 6 "1"] [6 7 "1"] [7 0 "1"]]}"#),
        0, vec![1, 2, 1, 1, 1, 2, 1, 1],
        vec![0, -1, 0, 0, 0, -1, 0, 0], vec![1, 2, 1, 1, 1, 2, 1, 1],
    )]
    #[case::s4_dication(
        mol_dsl_concrete!(r#"{:atoms ["S #c+ #n1 #a" "S #n1 #a2" "S #c+ #n1 #a" "S #n1 #a2"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 0 "1"]]}"#),
        0, vec![1, 2, 1, 2], vec![1, 0, 1, 0], vec![1, 2, 1, 2],
    )]
    #[case::boratabenzene_anion(
        mol_dsl_concrete!(r#"{:atoms ["B #c- #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        0, vec![1; 6], vec![-1, 0, 0, 0, 0, 0], vec![1; 6],
    )]
    #[case::borepin(
        mol_dsl_concrete!(r#"{:atoms ["B #h #a0" "C #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 6 "1"] [6 0 "1"]]}"#),
        0, vec![0, 1, 1, 1, 1, 1, 1], vec![0; 7], vec![0, 1, 1, 1, 1, 1, 1],
    )]
    #[case::pyridinium(
        mol_dsl_concrete!(r#"{:atoms ["N #c+ #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        0, vec![1; 6], vec![1, 0, 0, 0, 0, 0], vec![1; 6],
    )]
    #[case::pyrylium(
        mol_dsl_concrete!(r#"{:atoms ["O #c+ #n1 #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 5 "1"] [5 0 "1"]]}"#),
        0, vec![1; 6], vec![1, 0, 0, 0, 0, 0], vec![1; 6],
    )]
    #[case::pyrrole(
        mol_dsl_concrete!(r#"{:atoms ["N #h #a2" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]}"#),
        0, vec![2, 1, 1, 1, 1], vec![0; 5], vec![2, 1, 1, 1, 1],
    )]
    #[case::furan(
        mol_dsl_concrete!(r#"{:atoms ["O #n1 #a2" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]}"#),
        0, vec![2, 1, 1, 1, 1], vec![0; 5], vec![2, 1, 1, 1, 1],
    )]
    #[case::thiophene(
        mol_dsl_concrete!(r#"{:atoms ["S #n1 #a2" "C #h #a" "C #h #a" "C #h #a" "C #h #a"]
                       :bonds [[0 1 "1"] [1 2 "1"] [2 3 "1"] [3 4 "1"] [4 0 "1"]]}"#),
        0, vec![2, 1, 1, 1, 1], vec![0; 5], vec![2, 1, 1, 1, 1],
    )]
    fn test_aromaticity_perceiver_plan_aromatic_system_contributions(
        #[case] molecule: Molecule,
        #[case] aromatic_system_charge: i64,
        #[case] electrons: Vec<i64>,
        #[case] atom_charges: Vec<i64>,
        #[case] aromatic_valences: Vec<i64>,
    ) {
        let outcome = any_hueckel()
            .recognize(&molecule, AromaticityConfig::default(), |v| match molecule
                .atom(v)
                .attributes()
                .constraints
                .aromatic_valence()
            {
                AromaticValenceForm::Aromatic(NumForm::Lit(n)) if *n >= 0 => {
                    AromaticValence::Aromatic(*n)
                }
                _ => AromaticValence::NotAromatic,
            })
            .unwrap();
        let Solution::Determined(aromatic_systems) = outcome else {
            panic!("expected Determined, got {outcome:?}");
        };
        let edits: Edits = aromatic_systems
            .into_iter()
            .flat_map(|(atoms, form)| any_hueckel().plan_aromatic_system(&molecule, atoms, form))
            .collect();
        let molecule = molecule.apply(edits).unwrap();

        let aromatic_system = molecule.aromatic_system(AromaticSystemId(0));
        assert_eq!(
            aromatic_system.attributes().charge,
            NumForm::Lit(aromatic_system_charge)
        );
        assert_eq!(
            aromatic_system.attributes().electrons,
            ElectronCountsForm::Lit(electrons)
        );
        for (i, (q, k)) in atom_charges
            .iter()
            .zip(aromatic_valences.iter())
            .enumerate()
        {
            let id = AtomId(i as u32);
            assert_eq!(molecule.atom(id).attributes().charge, NumForm::Lit(*q));
            assert_eq!(
                molecule
                    .atom(id)
                    .constraints()
                    .derived(AtomConstraintKey::AromaticValence),
                Some(AtomConstraintForm::AromaticValence(
                    AromaticValenceForm::Aromatic(NumForm::Lit(*k))
                ))
            );
            assert_eq!(
                molecule
                    .atom(id)
                    .attributes()
                    .constraints
                    .get(AtomConstraintKey::AromaticValence),
                None
            );
        }
    }

    #[rstest]
    #[case::disjoint_aromatic_systems(
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "2"] [4 5 "1"]]}"#),
        vec![
            (vec![AtomId(0), AtomId(1), AtomId(2)], AromaticSystemForm::from_electrons(vec![1, 1, 1])),
            (vec![AtomId(3), AtomId(4), AtomId(5)], AromaticSystemForm::from_electrons(vec![1, 1, 1])),
        ],
        mol_dsl!(r#"{:atoms ["C" "C" "C" "C" "C" "C"]
            :bonds [[0 1 "2"] [1 2 "1"] [2 3 "1"] [3 4 "2"] [4 5 "1"]]
            :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,1]"}
                               {:atoms [3 4 5] :attrs "[1,1,1]"}]}"#),
    )]
    #[case::member_assertions(
        mol_dsl!(r#"{:atoms ["C#a#v3" "C#a" "C#a0" "C#a2"]
            :bonds [[0 1 "1#a"] [1 2 "2"] [2 3 "1"]]}"#),
        vec![(vec![AtomId(0), AtomId(1), AtomId(2)], AromaticSystemForm::from_electrons(vec![1, 1, 0]))],
        mol_dsl!(r#"{:atoms ["C#v3" "C" "C" "C#a2"]
            :bonds [[0 1 "1#a"] [1 2 "2"] [2 3 "1"]]
            :aromatic-systems [{:atoms [0 1 2] :attrs "[1,1,0]"}]}"#),
    )]
    fn test_aromaticity_perceiver_plan_aromatic_system(
        #[case] molecule: Molecule,
        #[case] aromatic_systems: Vec<(Vec<AtomId>, AromaticSystemForm)>,
        #[case] expected: Molecule,
    ) {
        let perceiver = AromaticityPerceiver::new(&AromaticityModel::daylight());
        let edits: Edits = aromatic_systems
            .into_iter()
            .flat_map(|(atoms, form)| perceiver.plan_aromatic_system(&molecule, atoms, form))
            .collect();
        let molecule = molecule.apply(edits).unwrap();
        assert_eq!(molecule, expected);
    }

    #[rstest]
    fn test_aromaticity_perceiver_hueckel_no_aromatic_atom() {
        let perceiver = AromaticityPerceiver::new(&AromaticityModel {
            element_scope: ElementScope::AllowList(vec![Element::C]),
            exocyclic_scope: ElementScope::AllowList(vec![]),
            rule: AromaticityRule::Hueckel {
                ring_limits: RingLimits::default(),
            },
            tie_break: AromaticityTieBreak::Strict,
        });
        let atoms: Vec<AtomForm> = (0..6).map(|_| AtomForm::from_element(Element::C)).collect();
        let bonds: Vec<_> = (0..6)
            .map(|i| (AtomId(i), AtomId((i + 1) % 6), BondForm::from_order(1)))
            .collect();
        let mut molecule = Molecule::from_entries(MoleculeEntries {
            atoms,
            bonds,
            ..Default::default()
        });
        let solution = run_full(&perceiver, &mut molecule);
        assert!(matches!(solution, Solution::Determined(())));
        assert_eq!(molecule.aromatic_systems().count(), 0);
        let any_aromatic = molecule.bonds().iter().any(|view| {
            view.attributes()
                .constraints
                .contains(BondConstraintKey::Aromatic)
        });
        assert!(!any_aromatic);
    }
}
