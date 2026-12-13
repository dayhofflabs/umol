//! Tree-shaped constraint DSLs.
//!
//! Boundary types between the graph-IR `Constraint` tree and its EDN form. Refs in
//! the tree carry either an integer index or a keyword reference; resolution to /
//! from the `AtomId` / `BondId` / ... in the graph IR is a separate fallible
//! step that consults the surrounding `MoleculeMetadata`.

use umol_edn::{DeError, Edn, EdnError, EdnKeyword, EdnMap, EdnStreamDeserializer, FromEdn, ToEdn};
use umol_perm::{Orientation, Permutation};

use super::aromatic::AromaticSystemConstraintDsl;
use super::atom::{AromaticValenceDsl, AtomConstraintDsl, MulticenterValenceDsl};
use super::bond::{read_bond_dsl, BondConstraintDsl, BondDsl};
use super::boolean::read_boolean_dsl;
use super::config::BondDefaults;
use super::dative::DativeBondConstraintDsl;
use super::edn_utils::{
    consume_single_key_map_close, eof_err, missing, read_edn_map_keys, read_map,
    read_single_key_map_header, read_vec, required_key, single_key_map, unexpected_byte_kind,
};
use super::error::ParseError;
use super::metadata::Metadata;
use super::multicenter::MulticenterBondConstraintDsl;
use super::namespace::Namespace;
use super::noncovalent::NoncovalentBondConstraintDsl;
use super::num::{parse_num, NumDsl};
use super::refs::{
    read_aromatic_system_ref, read_atom_ref, read_bond_ref, read_dative_bond_ref,
    read_multicenter_bond_ref, read_noncovalent_bond_ref, read_stereo_atom_ref,
    read_stereo_bond_ref, AromaticSystemRef, AtomRef, BondRef, DativeBondRef, MulticenterBondRef,
    NoncovalentBondRef, StereoAtomRef, StereoBondRef,
};
use super::relational::{RelationalConstraintDsl, RELATIONAL_KEYS};
use super::stereo::{
    read_stereogenicity_relation, read_topicity_relation, stereo_kind_from_name, RelationValue,
    StereoAtomConstraintDsl, StereoBondConstraintDsl,
};
use crate::ir::bond::BondForm;
use crate::ir::boolean::BooleanForm;
use crate::ir::constraint::{
    AromaticValenceForm, AtomConstraintForm, BondConstraintForm, Constraint, Constraints,
    LigandPermutation, LigandSymmetryForm, MoleculeConstraint, MulticenterValenceForm,
    OrientedLigandPermutation, PathExpr, RingMembershipForm, RingScope, StereoAtomConstraintForm,
    StereoBondConstraintForm, StereoLigandPair, StereogenicityForm, TopicityForm,
};
use crate::ir::id::{AtomId, BondId, StereoLigandPosition};
use crate::ir::num::NumForm;
use crate::ir::spin::UnpairedElectronsForm;
use crate::ir::stereo::{CisTransStereoForm, StereoKind, TetrahedralStereoForm};
use crate::ir::traits::{FromIr, IntoIr};

pub(super) fn read_num_dsl(de: &mut EdnStreamDeserializer<'_>) -> Result<NumDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b'"' => {
            let s = de.read_string()?;
            let v: NumForm = parse_num(s.as_ref()).map_err(|e| DeError::subgrammar("num", e))?;
            Ok(NumDsl(v))
        }
        b'[' => {
            let items = read_vec(de, |d| Ok(d.read_i64()?))?;
            Ok(NumDsl(NumForm::lit_set(items)))
        }
        b':' => {
            let name = de.read_keyword_name()?;
            if name.as_ref() == "undetermined" {
                Ok(NumDsl(NumForm::Undetermined))
            } else {
                Err(
                    DeError::Custom(format!("unexpected keyword :{} in value position", name))
                        .into(),
                )
            }
        }
        _ => Ok(NumDsl(NumForm::Lit(de.read_i64()?))),
    }
}

pub(super) fn read_unpaired_electrons(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<UnpairedElectronsForm, EdnError> {
    let mut count = None;
    let mut multiplicity = None;
    read_map(de, |d, key| {
        match key {
            "count" => count = Some(read_num_dsl(d)?.into_ir(&())),
            "multiplicity" => multiplicity = Some(read_num_dsl(d)?.into_ir(&())),
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["unpaired-electrons".into()],
                }
                .into());
            }
        }
        Ok(())
    })?;
    Ok(UnpairedElectronsForm {
        count: count.ok_or_else(|| missing("count", "unpaired-electrons"))?,
        multiplicity: multiplicity.ok_or_else(|| missing("multiplicity", "unpaired-electrons"))?,
    })
}

pub(super) fn read_aromatic_valence_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<AromaticValenceDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b':' => {
            let name = de.read_keyword_name()?;
            match name.as_ref() {
                "undetermined" => Ok(AromaticValenceDsl(AromaticValenceForm::Undetermined)),
                "not-aromatic" => Ok(AromaticValenceDsl(AromaticValenceForm::NotAromatic)),
                other => Err(DeError::Custom(format!(
                    "unknown aromatic-valence keyword :{}",
                    other
                ))
                .into()),
            }
        }
        b'{' => {
            let key = read_single_key_map_header(de)?;
            match key.as_ref() {
                "aromatic" => {
                    let v = read_num_dsl(de)?.into_ir(&());
                    consume_single_key_map_close(de, "aromatic-valence")?;
                    Ok(AromaticValenceDsl(AromaticValenceForm::Aromatic(v)))
                }
                other => Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["aromatic-valence".into()],
                }
                .into()),
            }
        }
        b => Err(DeError::TypeMismatch {
            expected: ":undetermined / :not-aromatic / {:aromatic <value>}",
            got: unexpected_byte_kind(b),
            path: vec!["aromatic-valence".into()],
        }
        .into()),
    }
}

pub(super) fn read_multicenter_valence_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<MulticenterValenceDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b':' => {
            let name = de.read_keyword_name()?;
            match name.as_ref() {
                "undetermined" => Ok(MulticenterValenceDsl(MulticenterValenceForm::Undetermined)),
                "not-multicenter" => Ok(MulticenterValenceDsl(
                    MulticenterValenceForm::NotMulticenter,
                )),
                other => Err(DeError::Custom(format!(
                    "unknown multicenter-valence keyword :{}",
                    other
                ))
                .into()),
            }
        }
        b'{' => {
            let key = read_single_key_map_header(de)?;
            match key.as_ref() {
                "multicenter" => {
                    let v = read_num_dsl(de)?.into_ir(&());
                    consume_single_key_map_close(de, "multicenter-valence")?;
                    Ok(MulticenterValenceDsl(MulticenterValenceForm::Multicenter(
                        v,
                    )))
                }
                other => Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["multicenter-valence".into()],
                }
                .into()),
            }
        }
        b => Err(DeError::TypeMismatch {
            expected: ":undetermined / :not-multicenter / {:multicenter <value>}",
            got: unexpected_byte_kind(b),
            path: vec!["multicenter-valence".into()],
        }
        .into()),
    }
}

fn read_ring_size(n: i64) -> Result<u8, DeError> {
    u8::try_from(n).map_err(|_| DeError::OutOfRange {
        value: n.to_string(),
        target: "u8",
        path: vec!["ring-membership".into(), "size".into()],
    })
}

/// Streaming-read the `{:size? :count}` map (value of a `:ring-membership` key).
fn read_ring_membership_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<RingMembershipForm, EdnError> {
    let mut size: Option<u8> = None;
    let mut count: Option<NumForm> = None;
    read_map(de, |de, key| {
        match key {
            "size" => size = Some(read_ring_size(de.read_i64()?)?),
            "count" => count = Some(read_num_dsl(de)?.into_ir(&())),
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["ring-membership".into()],
                }
                .into())
            }
        }
        Ok(())
    })?;
    let count =
        count.ok_or_else(|| DeError::Custom("ring-membership missing :count".to_string()))?;
    Ok(RingMembershipForm::new(
        size.map_or(RingScope::All, RingScope::Size),
        count,
    ))
}

/// EDN boundary for a ring-membership fact: `{:size? <int> :count <value>}`.
pub struct RingMembershipDsl(pub RingMembershipForm);

impl ToEdn for RingMembershipDsl {
    fn to_edn(&self) -> Edn<'static> {
        let mut m = EdnMap::with_capacity(2);
        if let RingScope::Size(s) = self.0.scope {
            m.insert(
                Edn::Keyword(EdnKeyword::owned("size".into())),
                Edn::Int(s as i64),
            );
        }
        m.insert(
            Edn::Keyword(EdnKeyword::owned("count".into())),
            NumDsl::from_ir(&self.0.count, &()).to_edn(),
        );
        Edn::Map(m)
    }
}

impl<'de> FromEdn<'de> for RingMembershipDsl {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let Edn::Map(map) = edn else {
            return Err(DeError::TypeMismatch {
                expected: "map",
                got: edn.kind(),
                path: vec!["ring-membership".into()],
            });
        };
        let mut scope = RingScope::All;
        let mut count = None;
        for (k, v) in map.iter() {
            let Edn::Keyword(key) = k else {
                return Err(DeError::TypeMismatch {
                    expected: "keyword",
                    got: k.kind(),
                    path: vec!["ring-membership".into()],
                });
            };
            match key.as_str() {
                "size" => {
                    let Edn::Int(n) = v else {
                        return Err(DeError::TypeMismatch {
                            expected: "int",
                            got: v.kind(),
                            path: vec!["ring-membership".into(), "size".into()],
                        });
                    };
                    scope = RingScope::Size(read_ring_size(*n)?);
                }
                "count" => count = Some(NumDsl::from_edn(v)?.into_ir(&())),
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["ring-membership".into()],
                    })
                }
            }
        }
        let count =
            count.ok_or_else(|| DeError::Custom("ring-membership missing :count".into()))?;
        Ok(Self(RingMembershipForm::new(scope, count)))
    }
}

/// Streaming readers for #T and #C constraints.
macro_rules! read_stereo_site_dsl {
    ($name:ident, $form:ident) => {
        pub(super) fn $name(de: &mut EdnStreamDeserializer<'_>) -> Result<$form, EdnError> {
            match de.peek_byte()?.ok_or_else(eof_err)? {
                b':' => {
                    let name = de.read_keyword_name()?;
                    match name.as_ref() {
                        "undetermined" => Ok($form::Undetermined),
                        "not-stereo" => Ok($form::NotStereo),
                        "stereo" => Ok($form::Stereo),
                        _ => Err(DeError::TypeMismatch {
                            expected: ":undetermined / :not-stereo / :stereo",
                            got: "keyword",
                            path: Vec::new(),
                        }
                        .into()),
                    }
                }
                b => Err(DeError::TypeMismatch {
                    expected: ":undetermined / :not-stereo / :stereo",
                    got: unexpected_byte_kind(b),
                    path: Vec::new(),
                }
                .into()),
            }
        }
    };
}

read_stereo_site_dsl! { read_tetrahedral_stereo_dsl, TetrahedralStereoForm }
read_stereo_site_dsl! { read_cis_trans_stereo_dsl, CisTransStereoForm }

pub(super) fn read_atom_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<AtomConstraintDsl, EdnError> {
    let key = read_single_key_map_header(de)?;
    let c = match key.as_ref() {
        "valence" => AtomConstraintForm::Valence(read_num_dsl(de)?.into_ir(&())),
        "total-valence" => AtomConstraintForm::TotalValence(read_num_dsl(de)?.into_ir(&())),
        "aromatic-valence" => {
            AtomConstraintForm::AromaticValence(read_aromatic_valence_dsl(de)?.into_ir(&()))
        }
        "multicenter-valence" => {
            AtomConstraintForm::MulticenterValence(read_multicenter_valence_dsl(de)?.into_ir(&()))
        }
        "donated-pairs" => AtomConstraintForm::DonatedPairs(read_num_dsl(de)?.into_ir(&())),
        "accepted-pairs" => AtomConstraintForm::AcceptedPairs(read_num_dsl(de)?.into_ir(&())),
        "degree" => AtomConstraintForm::Degree(read_num_dsl(de)?.into_ir(&())),
        "total-degree" => AtomConstraintForm::TotalDegree(read_num_dsl(de)?.into_ir(&())),
        "ring-degree" => AtomConstraintForm::RingDegree(read_num_dsl(de)?.into_ir(&())),
        "ring-valence" => AtomConstraintForm::RingValence(read_num_dsl(de)?.into_ir(&())),
        "total-hydrogens" => AtomConstraintForm::TotalHydrogens(read_num_dsl(de)?.into_ir(&())),
        "ring-membership" => AtomConstraintForm::RingMembership(read_ring_membership_dsl(de)?),
        "tetrahedral-stereo" => {
            AtomConstraintForm::TetrahedralStereo(read_tetrahedral_stereo_dsl(de)?)
        }
        other => {
            return Err(DeError::UnknownField {
                key: other.to_string(),
                path: vec!["atom-constraint".into()],
            }
            .into());
        }
    };
    consume_single_key_map_close(de, "atom-constraint")?;
    Ok(AtomConstraintDsl(c))
}

pub(super) fn read_bond_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<BondConstraintDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b'{' => {
            let key = read_single_key_map_header(de)?;
            let c = match key.as_ref() {
                "aromatic" => BondConstraintForm::Aromatic(read_boolean_dsl(de)?.0),
                "ring-membership" => {
                    BondConstraintForm::RingMembership(read_ring_membership_dsl(de)?)
                }
                "cis-trans-stereo" => {
                    BondConstraintForm::CisTransStereo(read_cis_trans_stereo_dsl(de)?)
                }
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["bond-constraint".into()],
                    }
                    .into());
                }
            };
            consume_single_key_map_close(de, "bond-constraint")?;
            Ok(BondConstraintDsl(c))
        }
        b => Err(DeError::TypeMismatch {
            expected: "{:aromatic …} / {:ring-membership …} / {:cis-trans-stereo …}",
            got: unexpected_byte_kind(b),
            path: vec!["bond-constraint".into()],
        }
        .into()),
    }
}

pub(super) fn read_dative_bond_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<DativeBondConstraintDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b'{' => {
            let key = read_single_key_map_header(de)?;
            let c = match key.as_ref() {
                "aromatic" => DativeBondConstraintDsl::Aromatic(read_boolean_dsl(de)?.0),
                "ring-membership" => {
                    DativeBondConstraintDsl::RingMembership(read_ring_membership_dsl(de)?)
                }
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["dative-bond-constraint".into()],
                    }
                    .into());
                }
            };
            consume_single_key_map_close(de, "dative-bond-constraint")?;
            Ok(c)
        }
        b => Err(DeError::TypeMismatch {
            expected: "{:aromatic …} / {:ring-membership …}",
            got: unexpected_byte_kind(b),
            path: vec!["dative-bond-constraint".into()],
        }
        .into()),
    }
}

pub(super) fn read_aromatic_system_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<AromaticSystemConstraintDsl, EdnError> {
    let key = read_single_key_map_header(de)?;
    let c = match key.as_ref() {
        "electron-count" => {
            AromaticSystemConstraintDsl::ElectronCount(read_num_dsl(de)?.into_ir(&()))
        }
        other => {
            return Err(DeError::UnknownField {
                key: other.to_string(),
                path: vec!["aromatic-system-constraint".into()],
            }
            .into());
        }
    };
    consume_single_key_map_close(de, "aromatic-system-constraint")?;
    Ok(c)
}

pub(super) fn read_multicenter_bond_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<MulticenterBondConstraintDsl, EdnError> {
    let key = read_single_key_map_header(de)?;
    let c = match key.as_ref() {
        "electron-count" => {
            MulticenterBondConstraintDsl::ElectronCount(read_num_dsl(de)?.into_ir(&()))
        }
        other => {
            return Err(DeError::UnknownField {
                key: other.to_string(),
                path: vec!["multicenter-bond-constraint".into()],
            }
            .into());
        }
    };
    consume_single_key_map_close(de, "multicenter-bond-constraint")?;
    Ok(c)
}

pub(super) fn read_noncovalent_bond_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<NoncovalentBondConstraintDsl, EdnError> {
    let key = read_single_key_map_header(de)?;
    let c = match key.as_ref() {
        "intramolecular" => NoncovalentBondConstraintDsl::Intramolecular(read_boolean_dsl(de)?.0),
        other => {
            return Err(DeError::UnknownField {
                key: other.to_string(),
                path: vec!["noncovalent-bond-constraint".into()],
            }
            .into());
        }
    };
    consume_single_key_map_close(de, "noncovalent-bond-constraint")?;
    Ok(c)
}

/// Membership polarity `:in` / `:not-in`. Shared by `#p` and the `#o`/`#g` relations.
/// A permutation as a vector of disjoint cycles `[[0 1 2] [3 4]]`; degree from the
/// stereo kind.
fn read_permutation(
    de: &mut EdnStreamDeserializer<'_>,
    degree: usize,
) -> Result<Permutation, EdnError> {
    let mut cycles: Vec<Vec<usize>> = Vec::new();
    de.consume_byte(b'[')?;
    while !de.try_consume_byte(b']')? {
        de.consume_byte(b'[')?;
        let mut cycle = Vec::new();
        while !de.try_consume_byte(b']')? {
            let n = de.read_i64()?;
            let point = usize::try_from(n).map_err(|_| DeError::OutOfRange {
                value: n.to_string(),
                target: "ligand position",
                path: Vec::new(),
            })?;
            cycle.push(point);
        }
        cycles.push(cycle);
    }
    Permutation::from_cycles(degree, &cycles)
        .map_err(|error| DeError::Custom(error.to_string()).into())
}

/// The `:relation` value: `:undetermined`, one keyword, a keyword vector (`LitSet`),
/// or a `{:not-in [members]}` complement map (`NotSet`).
fn read_relation_value(de: &mut EdnStreamDeserializer<'_>) -> Result<RelationValue, EdnError> {
    match de.peek_byte()? {
        Some(b'[') => Ok(RelationValue::Many(read_vec(de, |de| {
            Ok(de.read_keyword_name()?.into_owned())
        })?)),
        Some(b'{') => {
            let mut complement = None;
            read_map(de, |de, key| {
                match key {
                    "not-in" => {
                        complement =
                            Some(read_vec(de, |de| Ok(de.read_keyword_name()?.into_owned()))?);
                    }
                    other => {
                        return Err(DeError::UnknownField {
                            key: other.to_string(),
                            path: vec!["relation".into()],
                        }
                        .into())
                    }
                }
                Ok(())
            })?;
            let complement = complement.ok_or_else(|| {
                DeError::Custom("relation complement missing :not-in".to_string())
            })?;
            Ok(RelationValue::NotIn(complement))
        }
        _ => {
            let kw = de.read_keyword_name()?.into_owned();
            Ok(if kw == "undetermined" {
                RelationValue::Undetermined
            } else {
                RelationValue::One(kw)
            })
        }
    }
}

fn read_ligand_symmetry(
    de: &mut EdnStreamDeserializer<'_>,
    kind: StereoKind,
) -> Result<LigandSymmetryForm, EdnError> {
    let mut permutation = None;
    let mut orientation = Orientation::Proper;
    let mut invariant = BooleanForm::Lit(true);
    read_map(de, |de, key| {
        match key {
            "permutation" => permutation = Some(read_permutation(de, kind.degree())?),
            "orientation" => {
                orientation = match de.read_keyword_name()?.as_ref() {
                    "proper" => Orientation::Proper,
                    "improper" => Orientation::Improper,
                    other => {
                        return Err(DeError::Custom(format!(
                            "expected :proper | :improper, got :{other}"
                        ))
                        .into())
                    }
                }
            }
            "invariant" => invariant = read_boolean_dsl(de)?.0,
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["ligand-symmetry".into()],
                }
                .into())
            }
        }
        Ok(())
    })?;
    let permutation = permutation
        .ok_or_else(|| DeError::Custom("ligand-symmetry missing :permutation".to_string()))?;
    Ok(LigandSymmetryForm {
        permutation: OrientedLigandPermutation {
            permutation: LigandPermutation(permutation),
            orientation,
        },
        invariant,
    })
}

fn read_topicity(de: &mut EdnStreamDeserializer<'_>) -> Result<TopicityForm, EdnError> {
    let mut pair = None;
    let mut value = None;
    read_map(de, |de, key| {
        match key {
            "pair" => {
                de.consume_byte(b'[')?;
                let mut position = || -> Result<StereoLigandPosition, EdnError> {
                    let n = de.read_i64()?;
                    let p = u32::try_from(n).map_err(|_| DeError::OutOfRange {
                        value: n.to_string(),
                        target: "ligand position",
                        path: Vec::new(),
                    })?;
                    Ok(StereoLigandPosition(p))
                };
                pair = Some(StereoLigandPair::new(position()?, position()?));
                de.consume_byte(b']')?;
            }
            "relation" => value = Some(read_relation_value(de)?),
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["topicity".into()],
                }
                .into())
            }
        }
        Ok(())
    })?;
    let pair = pair.ok_or_else(|| DeError::Custom("topicity missing :pair".to_string()))?;
    let value = value.ok_or_else(|| DeError::Custom("topicity missing :relation".to_string()))?;
    Ok(TopicityForm {
        pair,
        relation: read_topicity_relation(value)?,
    })
}

fn read_stereogenicity(de: &mut EdnStreamDeserializer<'_>) -> Result<StereogenicityForm, EdnError> {
    let mut value = None;
    read_map(de, |de, key| {
        match key {
            "relation" => value = Some(read_relation_value(de)?),
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["stereogenicity".into()],
                }
                .into())
            }
        }
        Ok(())
    })?;
    let value =
        value.ok_or_else(|| DeError::Custom("stereogenicity missing :relation".to_string()))?;
    Ok(read_stereogenicity_relation(value)?)
}

/// Stream a stereo constraint as the positional 2-vector `[<kind> {<key> <value>}]`:
/// kind first (container-fixed) → degree known → the single-key payload streamed.
/// The per-key dispatch is the only per-collection part.
macro_rules! read_stereo_constraint_dsl {
    ($name:ident, $constraint:ident, $dsl:ident, $context:literal) => {
        fn $name(de: &mut EdnStreamDeserializer<'_>) -> Result<$dsl, EdnError> {
            de.consume_byte(b'[')?;
            let kind = stereo_kind_from_name(de.read_keyword_name()?.as_ref())?;
            let key = read_single_key_map_header(de)?;
            let constraint = match key.as_ref() {
                "ligand-symmetry" => $constraint::LigandSymmetry(read_ligand_symmetry(de, kind)?),
                "topicity" => $constraint::Topicity(read_topicity(de)?),
                "stereogenicity" => $constraint::Stereogenicity(read_stereogenicity(de)?),
                other => {
                    return Err(DeError::Custom(format!(
                        "unknown stereo constraint keyword :{other}"
                    ))
                    .into())
                }
            };
            consume_single_key_map_close(de, $context)?;
            de.consume_byte(b']')?;
            Ok($dsl(kind, constraint))
        }
    };
}

read_stereo_constraint_dsl! {
    read_stereo_atom_constraint_dsl, StereoAtomConstraintForm, StereoAtomConstraintDsl,
    "stereo-atom-constraint"
}
read_stereo_constraint_dsl! {
    read_stereo_bond_constraint_dsl, StereoBondConstraintForm, StereoBondConstraintDsl,
    "stereo-bond-constraint"
}

fn read_atom_ref_vec(de: &mut EdnStreamDeserializer<'_>) -> Result<Vec<AtomRef>, EdnError> {
    read_vec(de, read_atom_ref)
}

fn read_atom_ref_pair(
    de: &mut EdnStreamDeserializer<'_>,
    context: &'static str,
) -> Result<[AtomRef; 2], EdnError> {
    de.consume_byte(b'[')?;
    let first = read_atom_ref(de)?;
    let second = read_atom_ref(de)?;
    if !de.try_consume_byte(b']')? {
        return Err(DeError::Custom(format!("{}: expected 2 elements", context)).into());
    }
    Ok([first, second])
}

fn read_atom_constraint_pair(
    de: &mut EdnStreamDeserializer<'_>,
    context: &'static str,
) -> Result<[AtomConstraintDsl; 2], EdnError> {
    de.consume_byte(b'[')?;
    let first = read_atom_constraint_dsl(de)?;
    let second = read_atom_constraint_dsl(de)?;
    if !de.try_consume_byte(b']')? {
        return Err(DeError::Custom(format!("{}: expected 2 elements", context)).into());
    }
    Ok([first, second])
}

pub(super) fn read_relational_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
    key: &str,
) -> Result<RelationalConstraintDsl, EdnError> {
    use RelationalConstraintDsl as R;
    de.consume_byte(b'[')?;
    let c = match key {
        "dative-bond-donors" => R::DativeBondDonors {
            bond: read_dative_bond_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "dative-bond-donor" => R::DativeBondDonor {
            bond: read_dative_bond_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "dative-bond-contains-all-donors" => R::DativeBondContainsAllDonors {
            bond: read_dative_bond_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "dative-bond-all-donors" => R::DativeBondAllDonors {
            bond: read_dative_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "dative-bond-any-donor" => R::DativeBondAnyDonor {
            bond: read_dative_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "dative-bond-acceptor" => R::DativeBondAcceptor {
            bond: read_dative_bond_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "dative-bond-acceptor-satisfies" => R::DativeBondAcceptorSatisfies {
            bond: read_dative_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "dative-bond-parallels" => R::DativeBondParallels {
            dative: read_dative_bond_ref(de)?,
            parallel: read_bond_ref(de)?,
        },
        "aromatic-system-atoms" => R::AromaticSystemAtoms {
            system: read_aromatic_system_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "aromatic-system-contains" => R::AromaticSystemContains {
            system: read_aromatic_system_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "aromatic-system-contains-all" => R::AromaticSystemContainsAll {
            system: read_aromatic_system_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "aromatic-system-all-atoms" => R::AromaticSystemAllAtoms {
            system: read_aromatic_system_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "aromatic-system-any-atom" => R::AromaticSystemAnyAtom {
            system: read_aromatic_system_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "multicenter-bond-atoms" => R::MulticenterBondAtoms {
            bond: read_multicenter_bond_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "multicenter-bond-contains" => R::MulticenterBondContains {
            bond: read_multicenter_bond_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "multicenter-bond-contains-all" => R::MulticenterBondContainsAll {
            bond: read_multicenter_bond_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "multicenter-bond-all-atoms" => R::MulticenterBondAllAtoms {
            bond: read_multicenter_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "multicenter-bond-any-atom" => R::MulticenterBondAnyAtom {
            bond: read_multicenter_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "noncovalent-bond-ends" => R::NoncovalentBondEnds {
            bond: read_noncovalent_bond_ref(de)?,
            atoms: read_atom_ref_pair(de, "noncovalent-bond-ends")?,
        },
        "noncovalent-bond-contains" => R::NoncovalentBondContains {
            bond: read_noncovalent_bond_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "noncovalent-bond-ends-satisfy" => {
            let bond = read_noncovalent_bond_ref(de)?;
            let [a, b] = read_atom_constraint_pair(de, "noncovalent-bond-ends-satisfy")?;
            R::NoncovalentBondEndsSatisfy {
                bond,
                predicates: [Box::new(a), Box::new(b)],
            }
        }
        "stereo-atom-site" => R::StereoAtomSite {
            stereo_atom: read_stereo_atom_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "stereo-atom-contains" => R::StereoAtomContains {
            stereo_atom: read_stereo_atom_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "stereo-atom-ligands" => R::StereoAtomLigands {
            stereo_atom: read_stereo_atom_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "stereo-atom-all-ligands" => R::StereoAtomAllLigands {
            stereo_atom: read_stereo_atom_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "stereo-atom-any-ligand" => R::StereoAtomAnyLigand {
            stereo_atom: read_stereo_atom_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "stereo-bond-site" => R::StereoBondSite {
            stereo_bond: read_stereo_bond_ref(de)?,
            bond: read_bond_ref(de)?,
        },
        "stereo-bond-contains" => R::StereoBondContains {
            stereo_bond: read_stereo_bond_ref(de)?,
            atom: read_atom_ref(de)?,
        },
        "stereo-bond-ligands" => R::StereoBondLigands {
            stereo_bond: read_stereo_bond_ref(de)?,
            atoms: read_atom_ref_vec(de)?,
        },
        "stereo-bond-all-ligands" => R::StereoBondAllLigands {
            stereo_bond: read_stereo_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        "stereo-bond-any-ligand" => R::StereoBondAnyLigand {
            stereo_bond: read_stereo_bond_ref(de)?,
            predicate: Box::new(read_atom_constraint_dsl(de)?),
        },
        other => {
            unreachable!("read_relational_constraint_dsl called with non-relational key {other}")
        }
    };
    if !de.try_consume_byte(b']')? {
        return Err(DeError::Custom(format!("{}: expected 2 elements", key)).into());
    }
    Ok(c)
}

pub(super) fn read_path_expr_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<PathExprDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b'{' => {
            let key = read_single_key_map_header(de)?;
            let expr = match key.as_ref() {
                "bond" => PathExpr::Bond(read_bond_dsl(de)?.into_ir(&BondDefaults::new())),
                "repeat" => {
                    let mut expr = None;
                    let mut count = None;
                    read_map(de, |d, k| {
                        match k {
                            "expr" => expr = Some(read_path_expr_dsl(d)?.0),
                            "count" => count = Some(read_num_dsl(d)?.into_ir(&())),
                            other => {
                                return Err(DeError::UnknownField {
                                    key: other.to_string(),
                                    path: vec!["repeat".into()],
                                }
                                .into());
                            }
                        }
                        Ok(())
                    })?;
                    PathExpr::repeat(
                        expr.ok_or_else(|| missing("expr", "repeat"))?,
                        count.ok_or_else(|| missing("count", "repeat"))?,
                    )
                }
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["path-expr".into()],
                    }
                    .into());
                }
            };
            consume_single_key_map_close(de, "path-expr")?;
            Ok(PathExprDsl(expr))
        }
        b => Err(DeError::TypeMismatch {
            expected: "path-expr single-key map",
            got: unexpected_byte_kind(b),
            path: Vec::new(),
        }
        .into()),
    }
}

fn read_molecule_constraint_body(
    de: &mut EdnStreamDeserializer<'_>,
    key: &str,
) -> Result<MoleculeConstraintDsl, EdnError> {
    // Caller has already consumed the outer `{` and the dispatch key.
    let c = match key {
        "charge-sum" => {
            let mut atoms = None;
            let mut sum = None;
            read_map(de, |d, k| {
                match k {
                    "atoms" => atoms = Some(read_vec(d, read_atom_ref)?),
                    "sum" => sum = Some(read_num_dsl(d)?),
                    other => {
                        return Err(DeError::UnknownField {
                            key: other.to_string(),
                            path: vec!["charge-sum".into()],
                        }
                        .into());
                    }
                }
                Ok(())
            })?;
            MoleculeConstraintDsl::ChargeSum {
                atoms,
                sum: sum.ok_or_else(|| missing("sum", "charge-sum"))?,
            }
        }
        "unpaired-electron-coupling" => {
            let mut atoms = None;
            let mut unpaired_electrons = None;
            read_map(de, |d, k| {
                match k {
                    "atoms" => atoms = Some(read_vec(d, read_atom_ref)?),
                    "unpaired-electrons" => unpaired_electrons = Some(read_unpaired_electrons(d)?),
                    other => {
                        return Err(DeError::UnknownField {
                            key: other.to_string(),
                            path: vec!["unpaired-electron-coupling".into()],
                        }
                        .into());
                    }
                }
                Ok(())
            })?;
            MoleculeConstraintDsl::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons: unpaired_electrons
                    .ok_or_else(|| missing("unpaired-electrons", "unpaired-electron-coupling"))?,
            }
        }
        "bond-order-sum" => {
            let mut bonds = None;
            let mut sum = None;
            read_map(de, |d, k| {
                match k {
                    "bonds" => bonds = Some(read_vec(d, read_bond_ref)?),
                    "sum" => sum = Some(read_num_dsl(d)?),
                    other => {
                        return Err(DeError::UnknownField {
                            key: other.to_string(),
                            path: vec!["bond-order-sum".into()],
                        }
                        .into());
                    }
                }
                Ok(())
            })?;
            MoleculeConstraintDsl::BondOrderSum {
                bonds,
                sum: sum.ok_or_else(|| missing("sum", "bond-order-sum"))?,
            }
        }
        "intramolecular" => {
            let atoms = read_vec(de, read_atom_ref)?;
            let [start, end]: [AtomRef; 2] = atoms.try_into().map_err(|v: Vec<AtomRef>| {
                DeError::Custom(format!("intramolecular must have 2 atoms, got {}", v.len()))
            })?;
            if start == end {
                return Err(
                    DeError::Custom("intramolecular requires 2 distinct atoms".into()).into(),
                );
            }
            MoleculeConstraintDsl::Path {
                start,
                end,
                expr: PathExprDsl(PathExpr::repeat(
                    PathExpr::bond(BondForm::default()),
                    NumForm::RangeFrom(1),
                )),
            }
        }
        "path" => {
            let mut start = None;
            let mut end = None;
            let mut expr = None;
            read_map(de, |d, k| {
                match k {
                    "start" => start = Some(read_atom_ref(d)?),
                    "end" => end = Some(read_atom_ref(d)?),
                    "expr" => expr = Some(read_path_expr_dsl(d)?),
                    other => {
                        return Err(DeError::UnknownField {
                            key: other.to_string(),
                            path: vec!["path".into()],
                        }
                        .into());
                    }
                }
                Ok(())
            })?;
            MoleculeConstraintDsl::Path {
                start: start.ok_or_else(|| missing("start", "path"))?,
                end: end.ok_or_else(|| missing("end", "path"))?,
                expr: expr.ok_or_else(|| missing("expr", "path"))?,
            }
        }
        other => unreachable!("read_molecule_constraint_body called with non-molecule key {other}"),
    };
    Ok(c)
}

pub(super) fn read_molecule_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<MoleculeConstraintDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b':' => {
            let name = de.read_keyword_name()?;
            match name.as_ref() {
                "connected" => Ok(MoleculeConstraintDsl::Connected),
                other => Err(DeError::Custom(format!(
                    "unknown molecule-constraint keyword :{}",
                    other
                ))
                .into()),
            }
        }
        b'{' => {
            let key = read_single_key_map_header(de)?;
            let c = match key.as_ref() {
                "charge-sum"
                | "unpaired-electron-coupling"
                | "bond-order-sum"
                | "intramolecular"
                | "path" => read_molecule_constraint_body(de, &key)?,
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["molecule-constraint".into()],
                    }
                    .into());
                }
            };
            consume_single_key_map_close(de, "molecule-constraint")?;
            Ok(c)
        }
        b => Err(DeError::TypeMismatch {
            expected: ":connected or molecule-constraint single-key map",
            got: unexpected_byte_kind(b),
            path: Vec::new(),
        }
        .into()),
    }
}

pub(super) fn read_constraint_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<ConstraintDsl, EdnError> {
    match de.peek_byte()?.ok_or_else(eof_err)? {
        b':' => {
            let name = de.read_keyword_name()?;
            match name.as_ref() {
                "connected" => Ok(ConstraintDsl::Molecule(MoleculeConstraintDsl::Connected)),
                other => {
                    Err(DeError::Custom(format!("unknown constraint keyword :{}", other)).into())
                }
            }
        }
        b'{' => {
            let key = read_single_key_map_header(de)?;
            let c = match key.as_ref() {
                "atom" => {
                    let (r, inner) =
                        read_entity_leaf(de, read_atom_ref, read_atom_constraint_dsl, "atom")?;
                    ConstraintDsl::Atom(r, inner)
                }
                "bond" => {
                    let (r, inner) =
                        read_entity_leaf(de, read_bond_ref, read_bond_constraint_dsl, "bond")?;
                    ConstraintDsl::Bond(r, inner)
                }
                "dative-bond" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_dative_bond_ref,
                        read_dative_bond_constraint_dsl,
                        "dative-bond",
                    )?;
                    ConstraintDsl::DativeBond(r, inner)
                }
                "aromatic-system" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_aromatic_system_ref,
                        read_aromatic_system_constraint_dsl,
                        "aromatic-system",
                    )?;
                    ConstraintDsl::AromaticSystem(r, inner)
                }
                "multicenter-bond" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_multicenter_bond_ref,
                        read_multicenter_bond_constraint_dsl,
                        "multicenter-bond",
                    )?;
                    ConstraintDsl::MulticenterBond(r, inner)
                }
                "noncovalent-bond" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_noncovalent_bond_ref,
                        read_noncovalent_bond_constraint_dsl,
                        "noncovalent-bond",
                    )?;
                    ConstraintDsl::NoncovalentBond(r, inner)
                }
                "stereo-atom" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_stereo_atom_ref,
                        read_stereo_atom_constraint_dsl,
                        "stereo-atom",
                    )?;
                    ConstraintDsl::StereoAtom(r, inner)
                }
                "stereo-bond" => {
                    let (r, inner) = read_entity_leaf(
                        de,
                        read_stereo_bond_ref,
                        read_stereo_bond_constraint_dsl,
                        "stereo-bond",
                    )?;
                    ConstraintDsl::StereoBond(r, inner)
                }
                "and" => ConstraintDsl::And(read_vec(de, read_constraint_dsl)?),
                "or" => ConstraintDsl::Or(read_vec(de, read_constraint_dsl)?),
                "not" => ConstraintDsl::Not(Box::new(read_constraint_dsl(de)?)),
                "charge-sum"
                | "unpaired-electron-coupling"
                | "bond-order-sum"
                | "intramolecular"
                | "path" => ConstraintDsl::Molecule(read_molecule_constraint_body(de, &key)?),
                k if RELATIONAL_KEYS.contains(&k) => {
                    ConstraintDsl::Relational(read_relational_constraint_dsl(de, k)?)
                }
                other => {
                    return Err(DeError::UnknownField {
                        key: other.to_string(),
                        path: vec!["constraint".into()],
                    }
                    .into());
                }
            };
            consume_single_key_map_close(de, "constraint")?;
            Ok(c)
        }
        b => Err(DeError::TypeMismatch {
            expected: ":connected or constraint map",
            got: unexpected_byte_kind(b),
            path: vec!["constraint".into()],
        }
        .into()),
    }
}

fn read_entity_leaf<R, C>(
    de: &mut EdnStreamDeserializer<'_>,
    read_ref: fn(&mut EdnStreamDeserializer<'_>) -> Result<R, EdnError>,
    read_inner: fn(&mut EdnStreamDeserializer<'_>) -> Result<C, EdnError>,
    context: &'static str,
) -> Result<(R, C), EdnError> {
    de.consume_byte(b'[')?;
    let r = read_ref(de)?;
    let c = read_inner(de)?;
    if !de.try_consume_byte(b']')? {
        return Err(
            DeError::Custom(format!("{} entity leaf must have 2 elements", context)).into(),
        );
    }
    Ok((r, c))
}

pub(super) fn read_constraints_dsl(
    de: &mut EdnStreamDeserializer<'_>,
) -> Result<Vec<ConstraintDsl>, EdnError> {
    read_vec(de, read_constraint_dsl)
}

/// Surface DSL wrapper around [`PathExpr`].
///
/// EDN forms are single-key maps:
/// - `{:bond <bond-dsl>}` for a single localized bond step (`BondDsl` string or
///   bond keyword shorthand, raised/lowered with [`BondDefaults::new`]),
/// - `{:repeat {:expr <path-expr> :count <num-form>}}` for repeated traversal.
#[repr(transparent)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathExprDsl(pub PathExpr);

impl PathExprDsl {
    /// Zero-cost reference cast from `&PathExpr`. Relies on `#[repr(transparent)]`.
    pub fn from_ref(expr: &PathExpr) -> &Self {
        // SAFETY: `#[repr(transparent)]` guarantees identical layout.
        unsafe { &*(expr as *const PathExpr as *const Self) }
    }
}

impl From<PathExpr> for PathExprDsl {
    fn from(expr: PathExpr) -> Self {
        Self(expr)
    }
}

impl FromIr<PathExpr> for PathExprDsl {
    type Context = ();

    fn from_ir(expr: &PathExpr, _context: &Self::Context) -> Self {
        let defaults = BondDefaults::new();
        Self(match expr {
            PathExpr::Bond(bond) => PathExpr::Bond(BondDsl::from_ir(bond, &defaults).0),
            PathExpr::Repeat { expr, count } => PathExpr::Repeat {
                expr: Box::new(Self::from_ir(expr, &()).0),
                count: count.clone(),
            },
        })
    }
}

impl IntoIr<PathExpr> for PathExprDsl {
    type Context = ();

    fn into_ir(self, _context: &Self::Context) -> PathExpr {
        let defaults = BondDefaults::new();
        match self.0 {
            PathExpr::Bond(bond) => PathExpr::Bond(BondDsl(bond).into_ir(&defaults)),
            PathExpr::Repeat { expr, count } => PathExpr::Repeat {
                expr: Box::new(Self(*expr).into_ir(&())),
                count,
            },
        }
    }
}

impl<'de> FromEdn<'de> for PathExprDsl {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let Edn::Map(m) = edn else {
            return Err(DeError::TypeMismatch {
                expected: "path-expr single-key map",
                got: edn.kind(),
                path: Vec::new(),
            });
        };
        if m.len() != 1 {
            return Err(DeError::Custom(format!(
                "path-expr must have exactly one key, got {}",
                m.len()
            )));
        }
        let (k, v) = m.iter().next().unwrap();
        let Edn::Keyword(key) = k else {
            return Err(DeError::TypeMismatch {
                expected: "keyword key",
                got: k.kind(),
                path: vec!["path-expr".into()],
            });
        };
        Ok(Self(match key.as_str() {
            "bond" => PathExpr::Bond(BondDsl::from_edn(v)?.into_ir(&BondDefaults::new())),
            "repeat" => {
                let m = expect_map(v, "repeat")?;
                read_edn_map_keys(m, &["expr", "count"], "repeat")?;
                let expr = Self::from_edn(required_key(m, "expr", "repeat")?)?.0;
                let count = NumDsl::from_edn(required_key(m, "count", "repeat")?)?.into_ir(&());
                PathExpr::repeat(expr, count)
            }
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["path-expr".into()],
                });
            }
        }))
    }

    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        let mut de = EdnStreamDeserializer::new(input);
        let expr = read_path_expr_dsl(&mut de)?;
        de.expect_eof()?;
        Ok(expr)
    }
}

impl ToEdn for PathExprDsl {
    fn to_edn(&self) -> Edn<'static> {
        match &self.0 {
            PathExpr::Bond(bond) => single_key_map(
                "bond",
                BondDsl::from_ir(bond, &BondDefaults::new()).to_edn(),
            ),
            PathExpr::Repeat { expr, count } => {
                let mut m = EdnMap::with_capacity(2);
                m.insert(Edn::keyword("expr"), Self::from_ref(expr).to_edn());
                m.insert(Edn::keyword("count"), NumDsl::from_ir(count, &()).to_edn());
                single_key_map("repeat", Edn::Map(m))
            }
        }
    }
}

/// Surface DSL wrapper around [`MoleculeConstraint`].
///
/// EDN forms are `:connected` (global connectivity) or a single-key map keyed by
/// the variant: `{:charge-sum {...}}`, `{:unpaired-electron-coupling {...}}`,
/// `{:bond-order-sum {...}}`, or `{:path {:start <ref> :end <ref> :expr <path-expr>}}`.
/// `{:intramolecular [<start> <end>]}` (two distinct atom refs) is accepted as
/// parse sugar for `{:path {:start <start> :end <end> :expr {:repeat {:expr {:bond "*"} :count "(1..)"}}}}`.
///
/// For `ChargeSum` / `UnpairedElectronCoupling` / `BondOrderSum`, the `atoms`
/// (or `bonds`) field is `None` to denote the entire molecule's atoms (or bonds).
/// Empty subset must be expressed explicitly as `Some(vec![])`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum MoleculeConstraintDsl {
    ChargeSum {
        atoms: Option<Vec<AtomRef>>,
        sum: NumDsl,
    },
    UnpairedElectronCoupling {
        atoms: Option<Vec<AtomRef>>,
        unpaired_electrons: UnpairedElectronsForm,
    },
    BondOrderSum {
        bonds: Option<Vec<BondRef>>,
        sum: NumDsl,
    },
    Connected,
    Path {
        start: AtomRef,
        end: AtomRef,
        expr: PathExprDsl,
    },
}

fn denote_atom_subset<M: Metadata>(atoms: &Option<Vec<AtomId>>, meta: &M) -> Option<Vec<AtomRef>> {
    atoms
        .as_ref()
        .map(|v| v.iter().map(|&a| AtomRef::denote(a, meta)).collect())
}

fn denote_bond_subset<M: Metadata>(bonds: &Option<Vec<BondId>>, meta: &M) -> Option<Vec<BondRef>> {
    bonds
        .as_ref()
        .map(|v| v.iter().map(|&b| BondRef::denote(b, meta)).collect())
}

fn resolve_atom_subset<N: Namespace>(
    atoms: Option<Vec<AtomRef>>,
    namespace: &N,
) -> Result<Option<Vec<AtomId>>, ParseError> {
    atoms
        .map(|v| {
            v.into_iter()
                .map(|r| r.resolve(namespace))
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()
}

fn resolve_bond_subset<N: Namespace>(
    bonds: Option<Vec<BondRef>>,
    namespace: &N,
) -> Result<Option<Vec<BondId>>, ParseError> {
    bonds
        .map(|v| {
            v.into_iter()
                .map(|r| r.resolve(namespace))
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()
}

impl MoleculeConstraintDsl {
    pub(crate) fn from_ir<M: Metadata>(
        c: &MoleculeConstraint,
        meta: &M,
    ) -> Result<Self, ParseError> {
        Ok(match c {
            MoleculeConstraint::ChargeSum { atoms, sum } => Self::ChargeSum {
                atoms: denote_atom_subset(atoms, meta),
                sum: NumDsl::from_ir(sum, &()),
            },
            MoleculeConstraint::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => Self::UnpairedElectronCoupling {
                atoms: denote_atom_subset(atoms, meta),
                unpaired_electrons: unpaired_electrons.clone(),
            },
            MoleculeConstraint::BondOrderSum { bonds, sum } => Self::BondOrderSum {
                bonds: denote_bond_subset(bonds, meta),
                sum: NumDsl::from_ir(sum, &()),
            },
            MoleculeConstraint::Connected => Self::Connected,
            MoleculeConstraint::Path { start, end, expr } => Self::Path {
                start: AtomRef::denote(*start, meta),
                end: AtomRef::denote(*end, meta),
                expr: PathExprDsl::from_ir(expr, &()),
            },
        })
    }

    pub(crate) fn into_ir<N: Namespace>(
        self,
        namespace: &N,
    ) -> Result<MoleculeConstraint, ParseError> {
        Ok(match self {
            Self::ChargeSum { atoms, sum } => MoleculeConstraint::ChargeSum {
                atoms: resolve_atom_subset(atoms, namespace)?,
                sum: sum.into_ir(&()),
            },
            Self::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => MoleculeConstraint::UnpairedElectronCoupling {
                atoms: resolve_atom_subset(atoms, namespace)?,
                unpaired_electrons,
            },
            Self::BondOrderSum { bonds, sum } => MoleculeConstraint::BondOrderSum {
                bonds: resolve_bond_subset(bonds, namespace)?,
                sum: sum.into_ir(&()),
            },
            Self::Connected => MoleculeConstraint::Connected,
            Self::Path { start, end, expr } => MoleculeConstraint::Path {
                start: start.resolve(namespace)?,
                end: end.resolve(namespace)?,
                expr: expr.into_ir(&()),
            },
        })
    }
}

impl<'de> FromEdn<'de> for MoleculeConstraintDsl {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        if let Edn::Keyword(key) = edn {
            return match key.as_str() {
                "connected" => Ok(Self::Connected),
                other => Err(DeError::Custom(format!(
                    "unknown molecule-constraint keyword :{}",
                    other
                ))),
            };
        }
        let Edn::Map(m) = edn else {
            return Err(DeError::TypeMismatch {
                expected: ":connected or molecule-constraint single-key map",
                got: edn.kind(),
                path: Vec::new(),
            });
        };
        if m.len() != 1 {
            return Err(DeError::Custom(format!(
                "molecule-constraint must have exactly one key, got {}",
                m.len()
            )));
        }
        let (k, v) = m.iter().next().unwrap();
        let Edn::Keyword(key) = k else {
            return Err(DeError::TypeMismatch {
                expected: "keyword key",
                got: k.kind(),
                path: vec!["molecule-constraint".into()],
            });
        };
        Ok(match key.as_str() {
            "charge-sum" => {
                let (atoms, sum) = parse_sum_map::<AtomRef>(v, "charge-sum", "atoms")?;
                Self::ChargeSum { atoms, sum }
            }
            "unpaired-electron-coupling" => {
                let m = expect_map(v, "unpaired-electron-coupling")?;
                read_edn_map_keys(
                    m,
                    &["atoms", "unpaired-electrons"],
                    "unpaired-electron-coupling",
                )?;
                let atoms = parse_optional_refs::<AtomRef>(m, "atoms")?;
                let unpaired_electrons_edn =
                    m.get_keyword("unpaired-electrons")
                        .ok_or_else(|| DeError::MissingField {
                            key: "unpaired-electrons".into(),
                            path: vec!["unpaired-electron-coupling".into()],
                        })?;
                Self::UnpairedElectronCoupling {
                    atoms,
                    unpaired_electrons: parse_unpaired_electrons(unpaired_electrons_edn)?,
                }
            }
            "bond-order-sum" => {
                let (bonds, sum) = parse_sum_map::<BondRef>(v, "bond-order-sum", "bonds")?;
                Self::BondOrderSum { bonds, sum }
            }
            "intramolecular" => {
                let Edn::Vector(items) = v else {
                    return Err(DeError::TypeMismatch {
                        expected: "2-element vector [start end]",
                        got: v.kind(),
                        path: vec!["intramolecular".into()],
                    });
                };
                if items.len() != 2 {
                    return Err(DeError::Custom(format!(
                        "intramolecular must have 2 atoms, got {}",
                        items.len()
                    )));
                }
                let start = AtomRef::from_edn(&items[0])?;
                let end = AtomRef::from_edn(&items[1])?;
                if start == end {
                    return Err(DeError::Custom(
                        "intramolecular requires 2 distinct atoms".into(),
                    ));
                }
                Self::Path {
                    start,
                    end,
                    expr: PathExprDsl(PathExpr::repeat(
                        PathExpr::bond(BondForm::default()),
                        NumForm::RangeFrom(1),
                    )),
                }
            }
            "path" => {
                let m = expect_map(v, "path")?;
                read_edn_map_keys(m, &["start", "end", "expr"], "path")?;
                let start = AtomRef::from_edn(required_key(m, "start", "path")?)?;
                let end = AtomRef::from_edn(required_key(m, "end", "path")?)?;
                let expr = PathExprDsl::from_edn(required_key(m, "expr", "path")?)?;
                Self::Path { start, end, expr }
            }
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["molecule-constraint".into()],
                });
            }
        })
    }

    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        let mut de = EdnStreamDeserializer::new(input);
        let c = read_molecule_constraint_dsl(&mut de)?;
        de.expect_eof()?;
        Ok(c)
    }
}

impl ToEdn for MoleculeConstraintDsl {
    fn to_edn(&self) -> Edn<'static> {
        match self {
            Self::ChargeSum { atoms, sum } => {
                single_key_map("charge-sum", render_sum_map("atoms", atoms, sum))
            }
            Self::UnpairedElectronCoupling {
                atoms,
                unpaired_electrons,
            } => {
                let mut m = EdnMap::with_capacity(2);
                if let Some(refs) = atoms {
                    m.insert(Edn::keyword("atoms"), render_refs(refs));
                }
                m.insert(
                    Edn::keyword("unpaired-electrons"),
                    render_unpaired_electrons(unpaired_electrons),
                );
                single_key_map("unpaired-electron-coupling", Edn::Map(m))
            }
            Self::BondOrderSum { bonds, sum } => {
                single_key_map("bond-order-sum", render_sum_map("bonds", bonds, sum))
            }
            Self::Connected => Edn::keyword("connected"),
            Self::Path { start, end, expr } => {
                let mut m = EdnMap::with_capacity(3);
                m.insert(Edn::keyword("start"), start.to_edn());
                m.insert(Edn::keyword("end"), end.to_edn());
                m.insert(Edn::keyword("expr"), expr.to_edn());
                single_key_map("path", Edn::Map(m))
            }
        }
    }
}

pub(super) fn expect_map<'e>(
    edn: &'e Edn<'e>,
    context: &'static str,
) -> Result<&'e EdnMap<'e>, DeError> {
    match edn {
        Edn::Map(m) => Ok(m),
        other => Err(DeError::TypeMismatch {
            expected: "map",
            got: other.kind(),
            path: vec![context.into()],
        }),
    }
}

fn parse_refs<R>(edn: &Edn<'_>) -> Result<Vec<R>, DeError>
where
    R: for<'de> FromEdn<'de>,
{
    let Edn::Vector(v) = edn else {
        return Err(DeError::TypeMismatch {
            expected: "vector of refs",
            got: edn.kind(),
            path: Vec::new(),
        });
    };
    v.iter().map(R::from_edn).collect()
}

fn render_refs<R: ToEdn>(refs: &[R]) -> Edn<'static> {
    Edn::Vector(refs.iter().map(R::to_edn).collect::<Vec<_>>().into())
}

fn parse_optional_refs<R>(m: &EdnMap<'_>, refs_key: &'static str) -> Result<Option<Vec<R>>, DeError>
where
    R: for<'de> FromEdn<'de>,
{
    match m.get_keyword(refs_key) {
        Some(refs_edn) => parse_refs::<R>(refs_edn).map(Some),
        None => Ok(None),
    }
}

fn parse_sum_map<R>(
    edn: &Edn<'_>,
    context: &'static str,
    refs_key: &'static str,
) -> Result<(Option<Vec<R>>, NumDsl), DeError>
where
    R: for<'de> FromEdn<'de>,
{
    let m = expect_map(edn, context)?;
    read_edn_map_keys(m, &[refs_key, "sum"], context)?;
    let refs = parse_optional_refs::<R>(m, refs_key)?;
    let sum_edn = m.get_keyword("sum").ok_or_else(|| DeError::MissingField {
        key: "sum".into(),
        path: vec![context.into()],
    })?;
    Ok((refs, NumDsl::from_edn(sum_edn)?))
}

fn render_sum_map<R: ToEdn>(refs_key: &str, refs: &Option<Vec<R>>, sum: &NumDsl) -> Edn<'static> {
    let mut m = EdnMap::with_capacity(2);
    if let Some(v) = refs {
        m.insert(
            Edn::Keyword(EdnKeyword::owned(refs_key.into())),
            render_refs(v),
        );
    }
    m.insert(Edn::keyword("sum"), sum.to_edn());
    Edn::Map(m)
}

pub(super) fn parse_unpaired_electrons(edn: &Edn<'_>) -> Result<UnpairedElectronsForm, DeError> {
    let m = expect_map(edn, "unpaired-electrons")?;
    read_edn_map_keys(m, &["count", "multiplicity"], "unpaired-electrons")?;
    let count = m
        .get_keyword("count")
        .ok_or_else(|| DeError::MissingField {
            key: "count".into(),
            path: vec!["unpaired-electrons".into()],
        })?;
    let multiplicity = m
        .get_keyword("multiplicity")
        .ok_or_else(|| DeError::MissingField {
            key: "multiplicity".into(),
            path: vec!["unpaired-electrons".into()],
        })?;
    Ok(UnpairedElectronsForm {
        count: NumDsl::from_edn(count)?.into_ir(&()),
        multiplicity: NumDsl::from_edn(multiplicity)?.into_ir(&()),
    })
}

pub(super) fn render_unpaired_electrons(
    unpaired_electrons: &UnpairedElectronsForm,
) -> Edn<'static> {
    let mut m = EdnMap::with_capacity(2);
    m.insert(
        Edn::keyword("count"),
        NumDsl::from_ir(&unpaired_electrons.count, &()).to_edn(),
    );
    m.insert(
        Edn::keyword("multiplicity"),
        NumDsl::from_ir(&unpaired_electrons.multiplicity, &()).to_edn(),
    );
    Edn::Map(m)
}

/// Surface DSL wrapper around `Constraint`. Single-key-map EDN form:
/// `{:atom [<ref> <atom-constraint>]}` for narrow entity leaves;
/// `{:dative-bond-donor [<bond_ref> <atom_ref>]}` etc. for relational
/// (cross-entity) leaves; `{:charge-sum {...}}` etc. for molecule-scope
/// leaves (keys flattened from `MoleculeConstraintDsl`); `{:and [...]}` /
/// `{:or [...]}` / `{:not <c>}` for combinators.
#[derive(Clone, Debug, PartialEq)]
pub enum ConstraintDsl {
    Atom(AtomRef, AtomConstraintDsl),
    Bond(BondRef, BondConstraintDsl),
    DativeBond(DativeBondRef, DativeBondConstraintDsl),
    AromaticSystem(AromaticSystemRef, AromaticSystemConstraintDsl),
    MulticenterBond(MulticenterBondRef, MulticenterBondConstraintDsl),
    NoncovalentBond(NoncovalentBondRef, NoncovalentBondConstraintDsl),
    StereoAtom(StereoAtomRef, StereoAtomConstraintDsl),
    StereoBond(StereoBondRef, StereoBondConstraintDsl),
    Relational(RelationalConstraintDsl),
    Molecule(MoleculeConstraintDsl),
    And(Vec<ConstraintDsl>),
    Or(Vec<ConstraintDsl>),
    Not(Box<ConstraintDsl>),
}

impl<'de> FromEdn<'de> for ConstraintDsl {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        if let Edn::Keyword(key) = edn {
            return match key.as_str() {
                "connected" => Ok(Self::Molecule(MoleculeConstraintDsl::Connected)),
                other => Err(DeError::Custom(format!(
                    "unknown constraint keyword :{}",
                    other
                ))),
            };
        }
        let Edn::Map(m) = edn else {
            return Err(DeError::TypeMismatch {
                expected: ":connected or constraint map",
                got: edn.kind(),
                path: vec!["constraint".into()],
            });
        };
        if m.len() != 1 {
            return Err(DeError::Custom(format!(
                "constraint must have exactly one key, got {}",
                m.len()
            )));
        }
        let (k, v) = m.iter().next().unwrap();
        let Edn::Keyword(key) = k else {
            return Err(DeError::TypeMismatch {
                expected: "keyword key",
                got: k.kind(),
                path: vec!["constraint".into()],
            });
        };
        Ok(match key.as_str() {
            "atom" => {
                let (r, c) = parse_entity_leaf::<AtomRef, AtomConstraintDsl>(v, "atom")?;
                Self::Atom(r, c)
            }
            "bond" => {
                let (r, c) = parse_entity_leaf::<BondRef, BondConstraintDsl>(v, "bond")?;
                Self::Bond(r, c)
            }
            "dative-bond" => {
                let (r, c) =
                    parse_entity_leaf::<DativeBondRef, DativeBondConstraintDsl>(v, "dative-bond")?;
                Self::DativeBond(r, c)
            }
            "aromatic-system" => {
                let (r, c) = parse_entity_leaf::<AromaticSystemRef, AromaticSystemConstraintDsl>(
                    v,
                    "aromatic-system",
                )?;
                Self::AromaticSystem(r, c)
            }
            "multicenter-bond" => {
                let (r, c) = parse_entity_leaf::<MulticenterBondRef, MulticenterBondConstraintDsl>(
                    v,
                    "multicenter-bond",
                )?;
                Self::MulticenterBond(r, c)
            }
            "noncovalent-bond" => {
                let (r, c) = parse_entity_leaf::<NoncovalentBondRef, NoncovalentBondConstraintDsl>(
                    v,
                    "noncovalent-bond",
                )?;
                Self::NoncovalentBond(r, c)
            }
            "stereo-atom" => {
                let (r, c) =
                    parse_entity_leaf::<StereoAtomRef, StereoAtomConstraintDsl>(v, "stereo-atom")?;
                Self::StereoAtom(r, c)
            }
            "stereo-bond" => {
                let (r, c) =
                    parse_entity_leaf::<StereoBondRef, StereoBondConstraintDsl>(v, "stereo-bond")?;
                Self::StereoBond(r, c)
            }
            "and" => Self::And(parse_constraint_vec(v, "and")?),
            "or" => Self::Or(parse_constraint_vec(v, "or")?),
            "not" => Self::Not(Box::new(ConstraintDsl::from_edn(v)?)),
            // Molecule-scope keys: delegate to MoleculeConstraintDsl.
            "charge-sum"
            | "unpaired-electron-coupling"
            | "bond-order-sum"
            | "intramolecular"
            | "path" => Self::Molecule(MoleculeConstraintDsl::from_edn(edn)?),
            k if RELATIONAL_KEYS.contains(&k) => {
                Self::Relational(RelationalConstraintDsl::from_edn(edn)?)
            }
            other => {
                return Err(DeError::UnknownField {
                    key: other.to_string(),
                    path: vec!["constraint".into()],
                });
            }
        })
    }

    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        let mut de = EdnStreamDeserializer::new(input);
        let c = read_constraint_dsl(&mut de)?;
        de.expect_eof()?;
        Ok(c)
    }
}

impl ToEdn for ConstraintDsl {
    fn to_edn(&self) -> Edn<'static> {
        match self {
            Self::Atom(r, c) => entity_leaf_edn("atom", r, c),
            Self::Bond(r, c) => entity_leaf_edn("bond", r, c),
            Self::DativeBond(r, c) => entity_leaf_edn("dative-bond", r, c),
            Self::AromaticSystem(r, c) => entity_leaf_edn("aromatic-system", r, c),
            Self::MulticenterBond(r, c) => entity_leaf_edn("multicenter-bond", r, c),
            Self::NoncovalentBond(r, c) => entity_leaf_edn("noncovalent-bond", r, c),
            Self::StereoAtom(r, c) => entity_leaf_edn("stereo-atom", r, c),
            Self::StereoBond(r, c) => entity_leaf_edn("stereo-bond", r, c),
            Self::Relational(r) => r.to_edn(),
            Self::Molecule(m) => m.to_edn(),
            Self::And(xs) => combinator_edn("and", xs),
            Self::Or(xs) => combinator_edn("or", xs),
            Self::Not(c) => {
                let mut m = EdnMap::with_capacity(1);
                m.insert(Edn::keyword("not"), c.to_edn());
                Edn::Map(m)
            }
        }
    }
}

impl ConstraintDsl {
    pub(crate) fn from_ir<M: Metadata>(c: &Constraint, meta: &M) -> Result<Self, ParseError> {
        Ok(match c {
            Constraint::Atom(id, c) => Self::Atom(
                AtomRef::denote(*id, meta),
                AtomConstraintDsl::from_ir(c, &()),
            ),
            Constraint::Bond(id, c) => Self::Bond(
                BondRef::denote(*id, meta),
                BondConstraintDsl::from_ir(c, &()),
            ),
            Constraint::DativeBond(id, c) => Self::DativeBond(
                DativeBondRef::denote(*id, meta),
                DativeBondConstraintDsl::from_ir(c),
            ),
            Constraint::AromaticSystem(id, c) => Self::AromaticSystem(
                AromaticSystemRef::denote(*id, meta),
                AromaticSystemConstraintDsl::from_ir(c),
            ),
            Constraint::MulticenterBond(id, c) => Self::MulticenterBond(
                MulticenterBondRef::denote(*id, meta),
                MulticenterBondConstraintDsl::from_ir(c),
            ),
            Constraint::NoncovalentBond(id, c) => Self::NoncovalentBond(
                NoncovalentBondRef::denote(*id, meta),
                NoncovalentBondConstraintDsl::from_ir(c),
            ),
            Constraint::StereoAtom(id, kind, c) => Self::StereoAtom(
                StereoAtomRef::denote(*id, meta),
                StereoAtomConstraintDsl::from_ir(c, kind),
            ),
            Constraint::StereoBond(id, kind, c) => Self::StereoBond(
                StereoBondRef::denote(*id, meta),
                StereoBondConstraintDsl::from_ir(c, kind),
            ),
            Constraint::Relational(rel) => {
                Self::Relational(RelationalConstraintDsl::from_ir(rel, meta))
            }
            Constraint::Molecule(m) => Self::Molecule(MoleculeConstraintDsl::from_ir(m, meta)?),
            Constraint::And(xs) => Self::And(
                xs.iter()
                    .map(|c| ConstraintDsl::from_ir(c, meta))
                    .collect::<Result<_, _>>()?,
            ),
            Constraint::Or(xs) => Self::Or(
                xs.iter()
                    .map(|c| ConstraintDsl::from_ir(c, meta))
                    .collect::<Result<_, _>>()?,
            ),
            Constraint::Not(c) => Self::Not(Box::new(ConstraintDsl::from_ir(c, meta)?)),
        })
    }

    pub(crate) fn into_ir<N: Namespace>(self, namespace: &N) -> Result<Constraint, ParseError> {
        Ok(match self {
            Self::Atom(r, c) => Constraint::Atom(r.resolve(namespace)?, c.into_ir(&())),
            Self::Bond(r, c) => Constraint::Bond(r.resolve(namespace)?, c.into_ir(&())),
            Self::DativeBond(r, c) => Constraint::DativeBond(r.resolve(namespace)?, c.into_ir()),
            Self::AromaticSystem(r, c) => {
                Constraint::AromaticSystem(r.resolve(namespace)?, c.into_ir())
            }
            Self::MulticenterBond(r, c) => {
                Constraint::MulticenterBond(r.resolve(namespace)?, c.into_ir())
            }
            Self::NoncovalentBond(r, c) => {
                Constraint::NoncovalentBond(r.resolve(namespace)?, c.into_ir())
            }
            Self::StereoAtom(r, StereoAtomConstraintDsl(kind, c)) => {
                Constraint::StereoAtom(r.resolve(namespace)?, kind, c)
            }
            Self::StereoBond(r, StereoBondConstraintDsl(kind, c)) => {
                Constraint::StereoBond(r.resolve(namespace)?, kind, c)
            }
            Self::Relational(r) => Constraint::Relational(r.into_ir(namespace)?),
            Self::Molecule(m) => Constraint::Molecule(m.into_ir(namespace)?),
            Self::And(xs) => Constraint::And(
                xs.into_iter()
                    .map(|c| c.into_ir(namespace))
                    .collect::<Result<_, _>>()?,
            ),
            Self::Or(xs) => Constraint::Or(
                xs.into_iter()
                    .map(|c| c.into_ir(namespace))
                    .collect::<Result<_, _>>()?,
            ),
            Self::Not(c) => Constraint::Not(Box::new(c.into_ir(namespace)?)),
        })
    }
}

/// Surface DSL wrapper around `Constraints` (a flat vec of `Constraint`).
/// EDN form: a vector of `ConstraintDsl` EDN forms.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConstraintsDsl(pub Vec<ConstraintDsl>);

impl<'de> FromEdn<'de> for ConstraintsDsl {
    fn from_edn(edn: &Edn<'de>) -> Result<Self, DeError> {
        let Edn::Vector(v) = edn else {
            return Err(DeError::TypeMismatch {
                expected: "vector of constraints",
                got: edn.kind(),
                path: Vec::new(),
            });
        };
        Ok(Self(
            v.iter()
                .map(ConstraintDsl::from_edn)
                .collect::<Result<_, _>>()?,
        ))
    }

    fn from_edn_str(input: &'de str) -> Result<Self, EdnError> {
        let mut de = EdnStreamDeserializer::new(input);
        let cs = read_constraints_dsl(&mut de)?;
        de.expect_eof()?;
        Ok(Self(cs))
    }
}

impl ToEdn for ConstraintsDsl {
    fn to_edn(&self) -> Edn<'static> {
        Edn::Vector(self.0.iter().map(|c| c.to_edn()).collect::<Vec<_>>().into())
    }
}

impl ConstraintsDsl {
    /// Vacuous constraints (per `Constraint::is_vacuous`) are dropped
    /// during IR → DSL lowering, matching the canonical-rendering
    /// rule: a constraint that asserts nothing does not appear in the
    /// canonical surface form.
    pub(crate) fn from_ir<M: Metadata>(cs: &Constraints, meta: &M) -> Result<Self, ParseError> {
        Ok(Self(
            cs.iter()
                .filter(|c| !c.is_vacuous())
                .map(|c| ConstraintDsl::from_ir(c, meta))
                .collect::<Result<_, _>>()?,
        ))
    }

    pub(crate) fn into_ir<N: Namespace>(self, namespace: &N) -> Result<Constraints, ParseError> {
        let mut out = Constraints::new();
        for c in self.0 {
            out.push(c.into_ir(namespace)?);
        }
        Ok(out)
    }
}

fn parse_entity_leaf<R, C>(edn: &Edn<'_>, context: &'static str) -> Result<(R, C), DeError>
where
    R: for<'de> FromEdn<'de>,
    C: for<'de> FromEdn<'de>,
{
    let Edn::Vector(v) = edn else {
        return Err(DeError::TypeMismatch {
            expected: "2-element vector [ref constraint]",
            got: edn.kind(),
            path: vec![context.into()],
        });
    };
    if v.len() != 2 {
        return Err(DeError::Custom(format!(
            "{} entity leaf must have 2 elements, got {}",
            context,
            v.len()
        )));
    }
    Ok((R::from_edn(&v[0])?, C::from_edn(&v[1])?))
}

fn entity_leaf_edn<R: ToEdn, C: ToEdn>(key: &str, r: &R, c: &C) -> Edn<'static> {
    let mut m = EdnMap::with_capacity(1);
    m.insert(
        Edn::Keyword(EdnKeyword::owned(key.into())),
        Edn::Vector(vec![r.to_edn(), c.to_edn()].into()),
    );
    Edn::Map(m)
}

fn parse_constraint_vec(
    edn: &Edn<'_>,
    context: &'static str,
) -> Result<Vec<ConstraintDsl>, DeError> {
    let Edn::Vector(v) = edn else {
        return Err(DeError::TypeMismatch {
            expected: "vector of constraints",
            got: edn.kind(),
            path: vec![context.into()],
        });
    };
    v.iter().map(ConstraintDsl::from_edn).collect()
}

fn combinator_edn(key: &str, xs: &[ConstraintDsl]) -> Edn<'static> {
    let mut m = EdnMap::with_capacity(1);
    m.insert(
        Edn::Keyword(EdnKeyword::owned(key.into())),
        Edn::Vector(xs.iter().map(|c| c.to_edn()).collect::<Vec<_>>().into()),
    );
    Edn::Map(m)
}

#[cfg(test)]
mod tests {
    use pretty_assertions::assert_eq;
    use rstest::*;
    use umol_edn::read_string;
    use umol_perm::{Orientation, Permutation};

    use super::super::metadata::MoleculeMetadata;
    use super::super::namespace::MoleculeContext;
    use super::*;
    use crate::ir::constraint::{
        AromaticValenceForm, AtomConstraintForm, BondConstraintForm, DativeBondConstraintForm,
        LigandPermutation, LigandSymmetryForm, MulticenterValenceForm, OrientedLigandPermutation,
        RelationalConstraint, StereoAtomConstraintForm, StereoLigandPair, StereogenicityForm,
        TopicityForm, TopicityRelationForm,
    };
    use crate::ir::id::{
        AromaticSystemId, DativeBondId, MulticenterBondId, NoncovalentBondId, StereoAtomId,
    };
    use crate::ir::num::NumForm;
    use crate::ir::stereo::{
        CisTransStereoForm, StereoKind, Stereogenicity, TetrahedralStereoForm, Topicity,
    };
    use crate::ir::BooleanForm;

    #[rstest]
    #[case::empty_cycle("[[]]", Permutation::identity(4))]
    #[case::single_cycle("[[0 1 2]]", Permutation::from_image(&[1, 2, 0, 3]))]
    #[case::disjoint_cycles("[[0 1] [2 3]]", Permutation::from_image(&[1, 0, 3, 2]))]
    fn test_read_permutation(#[case] input: &str, #[case] expected: Permutation) {
        let mut de = EdnStreamDeserializer::new(input);
        assert_eq!(read_permutation(&mut de, 4), Ok(expected));
        assert_eq!(de.expect_eof(), Ok(()));
    }

    #[rstest]
    #[case::overlap(
        "[[0 1] [1 2]]",
        EdnError::De(DeError::Custom("cycle point 1 occurs more than once".to_string())),
    )]
    #[case::repeated(
        "[[0 1 0]]",
        EdnError::De(DeError::Custom("cycle point 0 occurs more than once".to_string())),
    )]
    #[case::out_of_range(
        "[[0 4]]",
        EdnError::De(DeError::Custom(
            "cycle point 4 at cycle 0, position 1 is outside 0..4".to_string(),
        )),
    )]
    #[case::negative(
        "[[0 -1]]",
        EdnError::De(DeError::OutOfRange {
            value: "-1".to_string(),
            target: "ligand position",
            path: Vec::new(),
        }),
    )]
    fn test_read_permutation_error(#[case] input: &str, #[case] expected: EdnError) {
        assert_eq!(
            read_permutation(&mut EdnStreamDeserializer::new(input), 4),
            Err(expected),
        );
    }

    /// A namespace with ten entities of each kind, so index refs up to 9 resolve.
    #[rstest]
    #[case::charge_sum("{:charge-sum {:sum 0 :unexpected 0}}", "charge-sum")]
    #[case::coupling("{:unpaired-electron-coupling {:unpaired-electrons {:count 1 :multiplicity 2} :unexpected 0}}", "unpaired-electron-coupling")]
    #[case::unpaired_electrons("{:unpaired-electron-coupling {:unpaired-electrons {:count 1 :multiplicity 2 :unexpected 0}}}", "unpaired-electrons")]
    #[case::bond_order_sum("{:bond-order-sum {:sum 2 :unexpected 0}}", "bond-order-sum")]
    #[case::path("{:path {:start 0 :end 1 :expr {:bond \"*\"} :unexpected 0}}", "path")]
    #[case::repeat(
        "{:path {:start 0 :end 1 :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\" :unexpected 0}}}}",
        "repeat"
    )]
    #[case::ligand_symmetry(
        "{:stereo-atom [0 [:tetrahedral {:ligand-symmetry {:permutation [[0 1]] :unexpected 0}}]]}",
        "ligand-symmetry"
    )]
    #[case::topicity("{:stereo-atom [0 [:tetrahedral {:topicity {:pair [0 1] :relation :homotopic :unexpected 0}}]]}", "topicity")]
    #[case::stereogenicity(
        "{:stereo-atom [0 [:tetrahedral {:stereogenicity {:relation :nonstereogenic :unexpected 0}}]]}",
        "stereogenicity"
    )]
    #[case::topicity_complement("{:stereo-atom [0 [:tetrahedral {:topicity {:pair [0 1] :relation {:not-in [:homotopic] :unexpected 0}}}]]}", "relation")]
    #[case::stereogenicity_complement("{:stereo-atom [0 [:tetrahedral {:stereogenicity {:relation {:not-in [:nonstereogenic] :unexpected 0}}}]]}", "relation")]
    fn test_read_constraint_dsl_map_keys(
        #[case] source: &str,
        #[case] context: &str,
        #[values(":unexpected", ":other/relation", "[]")] key: &str,
    ) {
        let valid = source.replace(" :unexpected 0", "");
        assert_eq!(
            read_constraint_dsl(&mut EdnStreamDeserializer::new(&valid)).unwrap(),
            ConstraintDsl::from_edn(&read_string(&valid).unwrap()).unwrap(),
        );

        let source = source.replace(":unexpected", key);
        let tree_error = if let Some(name) = key.strip_prefix(':') {
            DeError::UnknownField {
                key: name.into(),
                path: vec![context.into()],
            }
        } else {
            DeError::TypeMismatch {
                expected: "keyword key",
                got: "vector",
                path: vec![context.into()],
            }
        };
        let stream_error = if key.starts_with(':') {
            EdnError::De(tree_error.clone())
        } else {
            umol_edn::ParseError::UnexpectedToken {
                offset: source.find(key).unwrap(),
                found: '[',
            }
            .into()
        };
        assert_eq!(
            ConstraintDsl::from_edn(&read_string(&source).unwrap()),
            Err(tree_error),
        );
        assert_eq!(
            read_constraint_dsl(&mut EdnStreamDeserializer::new(&source)),
            Err(stream_error),
        );
    }

    #[rstest]
    #[case::count(
        "{:unpaired-electron-coupling {:unpaired-electrons {:count 1 :multiplicity 2 :count 3}}}",
        ":count"
    )]
    #[case::orientation("{:stereo-atom [0 [:tetrahedral {:ligand-symmetry {:permutation [[0 1]] :orientation :proper :orientation :improper}}]]}", ":orientation")]
    #[case::relation("{:stereo-atom [0 [:tetrahedral {:stereogenicity {:relation {:not-in [:nonstereogenic] :not-in [:stereogenic]}}}]]}", ":not-in")]
    #[case::path_start("{:path {:start 0 :end 1 :expr {:bond \"*\"} :start 2}}", ":start")]
    #[case::repeat_count(
        "{:path {:start 0 :end 1 :expr {:repeat {:expr {:bond \"*\"} :count 1 :count 2}}}}",
        ":count"
    )]
    fn test_read_constraint_dsl_duplicate_keys(#[case] source: &str, #[case] key: &str) {
        let expected = EdnError::from(umol_edn::ParseError::DuplicateKey {
            offset: source.rfind(key).unwrap(),
        });
        assert_eq!(read_string(source), Err(expected.clone()));
        assert_eq!(
            read_constraint_dsl(&mut EdnStreamDeserializer::new(source)),
            Err(expected),
        );
    }

    #[fixture]
    fn full_namespace() -> MoleculeContext {
        let mut context = MoleculeContext::default();
        for _ in 0..10 {
            context.register_atom(None).unwrap();
        }
        for _ in 0..10 {
            context.register_bond(None, AtomId(0), AtomId(1)).unwrap();
            context
                .register_dative_bond(None, &[AtomId(0)], AtomId(1))
                .unwrap();
            context
                .register_aromatic_system(None, &[AtomId(0)])
                .unwrap();
            context
                .register_multicenter_bond(None, &[AtomId(0)])
                .unwrap();
            context
                .register_noncovalent_bond(None, AtomId(0), AtomId(1))
                .unwrap();
            context.register_stereo_atom(None, AtomId(0), &[]).unwrap();
            context.register_stereo_bond(None, BondId(0), &[]).unwrap();
        }
        context
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::charge_sum(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(0) }, "{:charge-sum {:atoms [0 1] :sum 0}}")]
    #[case::charge_sum_all(MoleculeConstraint::ChargeSum { atoms: None, sum: NumForm::Lit(0) }, "{:charge-sum {:sum 0}}")]
    #[case::unpaired_electron_coupling(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0)]), unpaired_electrons: (1_u8, 2_u8).into() },
        "{:unpaired-electron-coupling {:atoms [0] :unpaired-electrons {:count 1 :multiplicity 2}}}")]
    #[case::unpaired_electron_coupling_all(MoleculeConstraint::UnpairedElectronCoupling { atoms: None, unpaired_electrons: (0_u8, 1_u8).into() },
        "{:unpaired-electron-coupling {:unpaired-electrons {:count 0 :multiplicity 1}}}")]
    #[case::valence(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0), BondId(1)]), sum: NumForm::Lit(4) },
        "{:bond-order-sum {:bonds [0 1] :sum 4}}")]
    #[case::bond_order_sum_all(MoleculeConstraint::BondOrderSum { bonds: None, sum: NumForm::Lit(0) }, "{:bond-order-sum {:sum 0}}")]
    #[case::connected(MoleculeConstraint::Connected, ":connected")]
    #[case::path_bond(
        MoleculeConstraint::Path { start: AtomId(0), end: AtomId(1), expr: PathExpr::bond(BondForm::from_order(1)) },
        "{:path {:start 0 :end 1 :expr {:bond :single}}}"
    )]
    #[case::path_same_endpoint(
        MoleculeConstraint::Path { start: AtomId(2), end: AtomId(2), expr: PathExpr::bond(BondForm::default()) },
        "{:path {:start 2 :end 2 :expr {:bond \"*\"}}}"
    )]
    #[case::path_repeat(
        MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(2),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        },
        "{:path {:start 0 :end 2 :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}}}"
    )]
    fn test_molecule_constraint_dsl_roundtrip(
        #[from(full_namespace)] namespace: MoleculeContext,
        #[case] input: MoleculeConstraint,
        #[case] edn_source: &str,
    ) {
        let meta = MoleculeMetadata::default();
        let dsl = MoleculeConstraintDsl::from_ir(&input, &meta).unwrap();
        let edn = dsl.to_edn();
        let expected = read_string(edn_source).unwrap();
        assert_eq!(edn, expected, "render mismatch");
        let parsed = MoleculeConstraintDsl::from_edn(&edn).unwrap();
        let streamed = MoleculeConstraintDsl::from_edn_str(edn_source).unwrap();
        assert_eq!(streamed, parsed, "stream/tree mismatch");
        let back = parsed.into_ir(&namespace).unwrap();
        assert_eq!(back, input, "parse-back mismatch");
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::ligand_symmetry(
        Constraint::StereoAtom(StereoAtomId(1), StereoKind::Tetrahedral,
            StereoAtomConstraintForm::LigandSymmetry(LigandSymmetryForm {
                permutation: OrientedLigandPermutation { permutation: LigandPermutation(Permutation::from_image(&[1, 0, 2, 3])), orientation: Orientation::Improper },
                invariant: BooleanForm::Lit(false) })),
        "{:stereo-atom [1 [:tetrahedral {:ligand-symmetry {:permutation [[0 1]] :orientation :improper :invariant false}}]]}")]
    #[case::ligand_symmetry_defaults(
        Constraint::StereoAtom(StereoAtomId(0), StereoKind::Tetrahedral,
            StereoAtomConstraintForm::LigandSymmetry(LigandSymmetryForm {
                permutation: OrientedLigandPermutation { permutation: LigandPermutation(Permutation::from_image(&[1, 0, 2, 3])), orientation: Orientation::Proper },
                invariant: BooleanForm::Lit(true) })),
        "{:stereo-atom [0 [:tetrahedral {:ligand-symmetry {:permutation [[0 1]]}}]]}")]
    #[case::topicity(
        Constraint::StereoAtom(StereoAtomId(0), StereoKind::Octahedral,
            StereoAtomConstraintForm::Topicity(TopicityForm {
                pair: StereoLigandPair::new(StereoLigandPosition(0), StereoLigandPosition(1)),
                relation: TopicityRelationForm::Lit(Topicity::Enantiotopic) })),
        "{:stereo-atom [0 [:octahedral {:topicity {:pair [0 1] :relation :enantiotopic}}]]}")]
    #[case::stereogenicity(
        Constraint::StereoAtom(StereoAtomId(0), StereoKind::Tetrahedral,
            StereoAtomConstraintForm::Stereogenicity(StereogenicityForm::Lit(Stereogenicity::Stereogenic))),
        "{:stereo-atom [0 [:tetrahedral {:stereogenicity {:relation :stereogenic}}]]}")]
    fn test_constraint_dsl_stereo_atom_roundtrip(
        #[from(full_namespace)] namespace: MoleculeContext,
        #[case] input: Constraint,
        #[case] edn_source: &str,
    ) {
        let meta = MoleculeMetadata::default();
        let dsl = ConstraintDsl::from_ir(&input, &meta).unwrap();
        let edn = dsl.to_edn();
        assert_eq!(edn, read_string(edn_source).unwrap(), "render mismatch");
        assert_eq!(ConstraintDsl::from_edn_str(edn_source), Ok(dsl));
        let back = ConstraintDsl::from_edn(&edn)
            .unwrap()
            .into_ir(&namespace)
            .unwrap();
        assert_eq!(back, input, "parse-back mismatch");
    }

    #[rstest]
    fn test_molecule_constraint_dsl_rejects_wrong_shape() {
        let err = MoleculeConstraintDsl::from_edn(&Edn::Int(3)).unwrap_err();
        assert!(matches!(err, DeError::TypeMismatch { .. }));
    }

    #[rstest]
    fn test_molecule_constraint_dsl_rejects_unknown_key() {
        let edn = read_string("{:bogus 1}").unwrap();
        let err = MoleculeConstraintDsl::from_edn(&edn).unwrap_err();
        assert!(matches!(err, DeError::UnknownField { .. }));
    }

    #[rstest]
    fn test_molecule_constraint_dsl_charge_sum_rejects_missing_sum() {
        let edn = read_string("{:charge-sum {:atoms [0 1]}}").unwrap();
        let err = MoleculeConstraintDsl::from_edn(&edn).unwrap_err();
        assert!(matches!(err, DeError::MissingField { .. }));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_leaf(Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::Lit(4))), "{:atom [0 {:valence 4}]}")]
    #[case::bond_leaf(Constraint::Bond(BondId(1), BondConstraintForm::Aromatic(BooleanForm::Lit(true))), "{:bond [1 {:aromatic true}]}")]
    #[case::dative_bond_leaf_ring_count(Constraint::DativeBond(DativeBondId(0), DativeBondConstraintForm::ring_membership(RingScope::All, NumForm::Lit(1))),
        "{:dative-bond [0 {:ring-membership {:count 1}}]}")]
    #[case::dative_bond_leaf_donor(Constraint::Relational(RelationalConstraint::DativeBondDonor { bond: DativeBondId(0), atom: AtomId(2) }),
        "{:dative-bond-donor [0 2]}")]
    #[case::dative_bond_leaf_acceptor(Constraint::Relational(RelationalConstraint::DativeBondAcceptor { bond: DativeBondId(0), atom: AtomId(3) }),
        "{:dative-bond-acceptor [0 3]}")]
    #[case::dative_bond_leaf_parallels(Constraint::Relational(RelationalConstraint::DativeBondParallels { dative: DativeBondId(0), parallel: BondId(2) }),
        "{:dative-bond-parallels [0 2]}")]
    #[case::dative_bond_leaf_all_donors(Constraint::Relational(RelationalConstraint::DativeBondAllDonors { bond: DativeBondId(0),
        predicate: Box::new(AtomConstraintForm::Valence(NumForm::Lit(3))) }), "{:dative-bond-all-donors [0 {:valence 3}]}")]
    #[case::aromatic_system_leaf_atoms(Constraint::Relational(RelationalConstraint::AromaticSystemAtoms { system: AromaticSystemId(0),
        atoms: vec![AtomId(0), AtomId(1)] }), "{:aromatic-system-atoms [0 [0 1]]}")]
    #[case::aromatic_system_leaf_contains(Constraint::Relational(RelationalConstraint::AromaticSystemContains { system: AromaticSystemId(0), atom: AtomId(2) }),
        "{:aromatic-system-contains [0 2]}")]
    #[case::aromatic_system_leaf_all_atoms(Constraint::Relational(RelationalConstraint::AromaticSystemAllAtoms { system: AromaticSystemId(0),
        predicate: Box::new(AtomConstraintForm::Valence(NumForm::Lit(4))) }), "{:aromatic-system-all-atoms [0 {:valence 4}]}")]
    #[case::multicenter_leaf_atoms(Constraint::Relational(RelationalConstraint::MulticenterBondAtoms { bond: MulticenterBondId(0),
        atoms: vec![AtomId(0), AtomId(1), AtomId(2)] }), "{:multicenter-bond-atoms [0 [0 1 2]]}")]
    #[case::multicenter_leaf_contains_all(Constraint::Relational(RelationalConstraint::MulticenterBondContainsAll { bond: MulticenterBondId(0),
        atoms: vec![AtomId(0), AtomId(1)] }), "{:multicenter-bond-contains-all [0 [0 1]]}")]
    #[case::multicenter_leaf_any_atom(Constraint::Relational(RelationalConstraint::MulticenterBondAnyAtom { bond: MulticenterBondId(0),
        predicate: Box::new(AtomConstraintForm::Degree(NumForm::Lit(3))) }), "{:multicenter-bond-any-atom [0 {:degree 3}]}")]
    #[case::noncovalent_leaf_ends(Constraint::Relational(RelationalConstraint::NoncovalentBondEnds { bond: NoncovalentBondId(0), atoms: [AtomId(0), AtomId(3)] }),
        "{:noncovalent-bond-ends [0 [0 3]]}")]
    #[case::noncovalent_leaf_contains(Constraint::Relational(RelationalConstraint::NoncovalentBondContains { bond: NoncovalentBondId(0), atom: AtomId(2) }),
        "{:noncovalent-bond-contains [0 2]}")]
    #[case::noncovalent_leaf_ends_satisfy(Constraint::Relational(RelationalConstraint::NoncovalentBondEndsSatisfy { bond: NoncovalentBondId(0),
        predicates: [Box::new(AtomConstraintForm::Valence(NumForm::Lit(2))), Box::new(AtomConstraintForm::Valence(NumForm::Lit(3)))] }),
        "{:noncovalent-bond-ends-satisfy [0 [{:valence 2} {:valence 3}]]}")]
    #[case::molecule_connected(Constraint::Molecule(MoleculeConstraint::Connected), ":connected")]
    #[case::molecule_path(
        Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        }),
        "{:path {:start 0 :end 1 :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}}}"
    )]
    #[case::not_connected(Constraint::Not(Box::new(Constraint::Molecule(MoleculeConstraint::Connected))), "{:not :connected}")]
    #[case::molecule_charge_sum(Constraint::Molecule(MoleculeConstraint::ChargeSum { atoms: Some(vec![AtomId(0), AtomId(1)]), sum: NumForm::Lit(0) }),
        "{:charge-sum {:atoms [0 1] :sum 0}}")]
    #[case::molecule_unpaired_electron_coupling(Constraint::Molecule(MoleculeConstraint::UnpairedElectronCoupling { atoms: Some(vec![AtomId(0)]), unpaired_electrons: (1_u8, 2_u8).into() }),
        "{:unpaired-electron-coupling {:atoms [0] :unpaired-electrons {:count 1 :multiplicity 2}}}")]
    #[case::molecule_bond_order_sum(Constraint::Molecule(MoleculeConstraint::BondOrderSum { bonds: Some(vec![BondId(0), BondId(1)]), sum: NumForm::Lit(4) }),
        "{:bond-order-sum {:bonds [0 1] :sum 4}}")]
    #[case::not(Constraint::Not(Box::new(Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::Lit(3))))), "{:not {:atom [0 {:valence 3}]}}")]
    #[case::and(Constraint::And(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::Valence(NumForm::Lit(4))), Constraint::Bond(BondId(0), BondConstraintForm::Aromatic(BooleanForm::Lit(true)))]),
        "{:and [{:atom [0 {:valence 4}]} {:bond [0 {:aromatic true}]}]}")]
    #[case::or(Constraint::Or(vec![Constraint::Atom(AtomId(0), AtomConstraintForm::Degree(NumForm::Lit(3))), Constraint::Atom(AtomId(0), AtomConstraintForm::Degree(NumForm::Lit(4)))]),
        "{:or [{:atom [0 {:degree 3}]} {:atom [0 {:degree 4}]}]}")]
    fn test_constraint_dsl_roundtrip(
        #[from(full_namespace)] namespace: MoleculeContext,
        #[case] input: Constraint,
        #[case] edn_source: &str,
    ) {
        let meta = MoleculeMetadata::default();
        let dsl = ConstraintDsl::from_ir(&input, &meta).unwrap();
        let edn = dsl.to_edn();
        let expected = read_string(edn_source).unwrap();
        assert_eq!(edn, expected, "render mismatch");
        let parsed = ConstraintDsl::from_edn(&edn).unwrap();
        let streamed = ConstraintDsl::from_edn_str(edn_source).unwrap();
        assert_eq!(streamed, parsed, "stream/tree mismatch");
        let back = parsed.into_ir(&namespace).unwrap();
        assert_eq!(back, input, "parse-back mismatch");
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::valence(AtomConstraintForm::Valence(NumForm::Lit(4)), "{:valence 4}")]
    #[case::aromatic_valence_not_aromatic(AtomConstraintForm::AromaticValence(AromaticValenceForm::NotAromatic), "{:aromatic-valence :not-aromatic}")]
    #[case::aromatic_valence_aromatic(AtomConstraintForm::AromaticValence(AromaticValenceForm::Aromatic(NumForm::Lit(6))), "{:aromatic-valence {:aromatic 6}}")]
    #[case::aromatic_valence_undetermined(AtomConstraintForm::AromaticValence(AromaticValenceForm::Undetermined), "{:aromatic-valence :undetermined}")]
    #[case::multicenter_valence_not_multicenter(AtomConstraintForm::MulticenterValence(MulticenterValenceForm::NotMulticenter), "{:multicenter-valence :not-multicenter}")]
    #[case::multicenter_valence_multicenter(AtomConstraintForm::MulticenterValence(MulticenterValenceForm::Multicenter(NumForm::Lit(3))), "{:multicenter-valence {:multicenter 3}}")]
    #[case::multicenter_valence_undetermined(AtomConstraintForm::MulticenterValence(MulticenterValenceForm::Undetermined), "{:multicenter-valence :undetermined}")]
    #[case::donated_pairs(AtomConstraintForm::DonatedPairs(NumForm::Lit(1)), "{:donated-pairs 1}")]
    #[case::accepted_pairs(AtomConstraintForm::AcceptedPairs(NumForm::Lit(2)), "{:accepted-pairs 2}")]
    #[case::degree(AtomConstraintForm::Degree(NumForm::Lit(3)), "{:degree 3}")]
    #[case::total_degree(AtomConstraintForm::TotalDegree(NumForm::Lit(4)), "{:total-degree 4}")]
    #[case::ring_degree(AtomConstraintForm::RingDegree(NumForm::Lit(2)), "{:ring-degree 2}")]
    #[case::ring_valence(AtomConstraintForm::RingValence(NumForm::Lit(3)), "{:ring-valence 3}")]
    #[case::total_valence(AtomConstraintForm::TotalValence(NumForm::Lit(5)), "{:total-valence 5}")]
    #[case::total_hydrogens(AtomConstraintForm::TotalHydrogens(NumForm::Lit(3)), "{:total-hydrogens 3}")]
    #[case::ring_membership_all(AtomConstraintForm::ring_membership(RingScope::All, NumForm::Lit(1)), "{:ring-membership {:count 1}}")]
    #[case::ring_membership_size(AtomConstraintForm::ring_membership(RingScope::Size(6), 1), "{:ring-membership {:size 6 :count 1}}")]
    #[case::tetrahedral_stereo_not_stereo(AtomConstraintForm::TetrahedralStereo(TetrahedralStereoForm::NotStereo), "{:tetrahedral-stereo :not-stereo}")]
    #[case::tetrahedral_stereo_positive(AtomConstraintForm::TetrahedralStereo(TetrahedralStereoForm::Stereo), "{:tetrahedral-stereo :stereo}")]
    fn test_atom_constraint_dsl_roundtrip(
        #[case] input: AtomConstraintForm,
        #[case] edn_source: &str,
    ) {
        let dsl = AtomConstraintDsl::from_ir(&input, &());
        let edn = dsl.to_edn();
        let expected = read_string(edn_source).unwrap();
        assert_eq!(edn, expected, "render mismatch");
        let parsed = AtomConstraintDsl::from_edn(&edn).unwrap();
        let back = parsed.into_ir(&());
        assert_eq!(back, input, "parse-back mismatch");
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::aromatic(BondConstraintForm::Aromatic(BooleanForm::Lit(true)), "{:bond [0 {:aromatic true}]}")]
    #[case::ring_membership_all(BondConstraintForm::ring_membership(RingScope::All, NumForm::Lit(1)), "{:bond [0 {:ring-membership {:count 1}}]}")]
    #[case::ring_membership_size(BondConstraintForm::ring_membership(RingScope::Size(6), 1), "{:bond [0 {:ring-membership {:size 6 :count 1}}]}")]
    #[case::cis_trans_stereo_not_stereo(BondConstraintForm::CisTransStereo(CisTransStereoForm::NotStereo), "{:bond [0 {:cis-trans-stereo :not-stereo}]}")]
    #[case::cis_trans_stereo_positive(BondConstraintForm::CisTransStereo(CisTransStereoForm::Stereo), "{:bond [0 {:cis-trans-stereo :stereo}]}")]
    fn test_bond_constraint_dsl_roundtrip(
        #[from(full_namespace)] namespace: MoleculeContext,
        #[case] input: BondConstraintForm,
        #[case] edn_source: &str,
    ) {
        let wrapped = Constraint::Bond(BondId(0), input.clone());
        let meta = MoleculeMetadata::default();
        let dsl = ConstraintDsl::from_ir(&wrapped, &meta).unwrap();
        let edn = dsl.to_edn();
        let expected = read_string(edn_source).unwrap();
        assert_eq!(edn, expected);
        let parsed = ConstraintDsl::from_edn(&edn).unwrap();
        let back = parsed.into_ir(&namespace).unwrap();
        assert_eq!(back, wrapped);
    }

    #[rstest]
    #[case::zero(0)]
    #[case::maximum(255)]
    fn test_constraint_dsl_from_edn_str_ring_size(#[case] size: u8) {
        let input = format!("{{:atom [0 {{:ring-membership {{:size {size} :count 1}}}}]}}");
        let expected = ConstraintDsl::Atom(
            AtomRef::Index(0),
            AtomConstraintDsl(AtomConstraintForm::RingMembership(RingMembershipForm::new(
                RingScope::Size(size),
                NumForm::Lit(1),
            ))),
        );
        assert_eq!(
            ConstraintDsl::from_edn(&read_string(&input).unwrap()),
            Ok(expected.clone())
        );
        assert_eq!(ConstraintDsl::from_edn_str(&input), Ok(expected));
    }

    #[rstest]
    #[case::negative_size("{:atom [0 {:ring-membership {:size -1 :count 1}}]}", "u8")]
    #[case::large_size("{:bond [0 {:ring-membership {:size 256 :count 1}}]}", "u8")]
    #[case::negative_position(
        "{:stereo-atom [0 [:tetrahedral {:topicity {:pair [-1 0] :relation :homotopic}}]]}",
        "ligand position"
    )]
    #[case::large_position(
        "{:stereo-atom [0 [:tetrahedral {:topicity {:pair [0 4294967296] :relation :homotopic}}]]}",
        "ligand position"
    )]
    fn test_constraint_dsl_from_edn_str_range(#[case] input: &str, #[case] target: &str) {
        let tree = read_string(input).unwrap();
        assert!(matches!(
            ConstraintDsl::from_edn(&tree),
            Err(DeError::OutOfRange { target: actual, .. }) if actual == target
        ));
        assert!(matches!(
            ConstraintDsl::from_edn_str(input),
            Err(EdnError::De(DeError::OutOfRange { target: actual, .. })) if actual == target
        ));
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::atom_unknown_key("{:atom [0 {:bogus 1}]}")]
    #[case::bond_unknown_key("{:bond [0 {:bogus 1}]}")]
    #[case::bond_unknown_keyword("{:bond [0 :bogus]}")]
    #[case::bond_wrong_type("{:bond [0 7]}")]
    #[case::dative_unknown_key("{:dative-bond [0 {:bogus 1}]}")]
    #[case::aromatic_system_unknown_key("{:aromatic-system [0 {:bogus 1}]}")]
    #[case::multicenter_unknown_key("{:multicenter-bond [0 {:bogus 1}]}")]
    #[case::noncovalent_unknown_key("{:noncovalent-bond [0 {:bogus 1}]}")]
    #[case::aromatic_valence_unknown_keyword("{:atom [0 {:aromatic-valence :bogus}]}")]
    #[case::aromatic_valence_unknown_key("{:atom [0 {:aromatic-valence {:bogus 1}}]}")]
    #[case::multicenter_valence_unknown_keyword("{:atom [0 {:multicenter-valence :bogus}]}")]
    #[case::multicenter_valence_unknown_key("{:atom [0 {:multicenter-valence {:bogus 1}}]}")]
    #[case::short_pair("{:stereo-atom [0 [:tetrahedral {:topicity {:pair [0] :relation :homotopic}}]]}")]
    #[case::long_pair("{:stereo-atom [0 [:tetrahedral {:topicity {:pair [0 1 2] :relation :homotopic}}]]}")]
    fn test_constraint_dsl_from_edn_subvariant_error(#[case] source: &str) {
        let edn = read_string(source).unwrap();
        let err = ConstraintDsl::from_edn(&edn).unwrap_err();
        assert!(ConstraintDsl::from_edn_str(source).is_err());
        assert!(
            matches!(
                err,
                DeError::UnknownField { .. }
                    | DeError::TypeMismatch { .. }
                    | DeError::Custom(_)
                    | DeError::MissingField { .. },
            ),
            "unexpected error: {err:?}",
        );
    }

    #[rstest]
    fn test_constraint_dsl_rejects_unknown_key() {
        let edn = read_string("{:bogus 1}").unwrap();
        let err = ConstraintDsl::from_edn(&edn).unwrap_err();
        assert!(matches!(err, DeError::UnknownField { .. }));
    }

    #[rstest]
    fn test_constraints_dsl_empty_roundtrip(#[from(full_namespace)] namespace: MoleculeContext) {
        let meta = MoleculeMetadata::default();
        let cs = Constraints::new();
        let dsl = ConstraintsDsl::from_ir(&cs, &meta).unwrap();
        let edn = dsl.to_edn();
        assert_eq!(edn, read_string("[]").unwrap());
        let parsed = ConstraintsDsl::from_edn(&edn).unwrap();
        let back = parsed.into_ir(&namespace).unwrap();
        assert_eq!(back, cs);
    }

    #[rstest]
    fn test_constraints_dsl_multi_roundtrip(#[from(full_namespace)] namespace: MoleculeContext) {
        let meta = MoleculeMetadata::default();
        let mut cs = Constraints::new();
        cs.push(Constraint::Atom(
            AtomId(0),
            AtomConstraintForm::Valence(NumForm::Lit(4)),
        ));
        cs.push(Constraint::Molecule(MoleculeConstraint::Connected));
        cs.push(Constraint::Molecule(MoleculeConstraint::Path {
            start: AtomId(0),
            end: AtomId(1),
            expr: PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        }));
        let dsl = ConstraintsDsl::from_ir(&cs, &meta).unwrap();
        let edn = dsl.to_edn();
        let source = "[{:atom [0 {:valence 4}]} :connected {:path {:start 0 :end 1 :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}}}]";
        let expected = read_string(source).unwrap();
        assert_eq!(edn, expected);
        let parsed = ConstraintsDsl::from_edn(&edn).unwrap();
        assert_eq!(ConstraintsDsl::from_edn_str(source).unwrap(), parsed);
        let back = parsed.into_ir(&namespace).unwrap();
        assert_eq!(back, cs);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond_any(PathExpr::bond(BondForm::default()), "{:bond \"*\"}")]
    #[case::bond_single(PathExpr::bond(BondForm::from_order(1)), "{:bond :single}")]
    #[case::bond_double(PathExpr::bond(BondForm::from_order(2)), "{:bond :double}")]
    #[case::bond_triple(PathExpr::bond(BondForm::from_order(3)), "{:bond :triple}")]
    #[case::bond_quadruple(PathExpr::bond(BondForm::from_order(4)), "{:bond :quadruple}")]
    #[case::bond_aromatic(
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true)))),
        "{:bond :aromatic}"
    )]
    #[case::bond_ring_filtered(
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::ring_membership(RingScope::All, NumForm::RangeFrom(1)))),
        "{:bond \"1#R+\"}"
    )]
    #[case::repeat_range_from(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1)),
        "{:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}"
    )]
    #[case::repeat_lit(
        PathExpr::repeat(PathExpr::bond(BondForm::from_order(1)), NumForm::Lit(3)),
        "{:repeat {:expr {:bond :single} :count 3}}"
    )]
    #[case::repeat_undetermined(
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::Undetermined),
        "{:repeat {:expr {:bond \"*\"} :count :undetermined}}"
    )]
    #[case::nested_repeat(
        PathExpr::repeat(
            PathExpr::repeat(PathExpr::bond(BondForm::from_order(2)), NumForm::Lit(2)),
            NumForm::RangeTo(3),
        ),
        "{:repeat {:expr {:repeat {:expr {:bond :double} :count 2}} :count \"(..3)\"}}"
    )]
    fn test_path_expr_dsl_roundtrip(#[case] input: PathExpr, #[case] edn_source: &str) {
        let dsl = PathExprDsl::from_ir(&input, &());
        assert_eq!(PathExprDsl::from_ref(&input), &dsl);
        let edn = dsl.to_edn();
        assert_eq!(edn, read_string(edn_source).unwrap());
        let via_tree = PathExprDsl::from_edn(&edn).unwrap();
        let via_stream = PathExprDsl::from_edn_str(edn_source).unwrap();
        assert_eq!(via_stream, via_tree);
        assert_eq!(via_tree.into_ir(&()), input);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::bond_string_order("{:bond \"1\"}", PathExpr::bond(BondForm::from_order(1)))]
    #[case::bond_string_aromatic(
        "{:bond \"1#a\"}",
        PathExpr::bond(BondForm::from_order(1).with_constraint(BondConstraintForm::Aromatic(BooleanForm::Lit(true))))
    )]
    #[case::repeat_reversed_keys(
        "{:repeat {:count \"(1..)\" :expr {:bond \"*\"}}}",
        PathExpr::repeat(PathExpr::bond(BondForm::default()), NumForm::RangeFrom(1))
    )]
    fn test_path_expr_dsl_parse_forms(#[case] source: &str, #[case] expected: PathExpr) {
        let via_tree = PathExprDsl::from_edn(&read_string(source).unwrap()).unwrap();
        let via_stream = PathExprDsl::from_edn_str(source).unwrap();
        assert_eq!(via_stream, via_tree);
        assert_eq!(via_tree.into_ir(&()), expected);
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::vector(
        "[1]",
        DeError::TypeMismatch { expected: "path-expr single-key map", got: "vector", path: vec![] }
    )]
    #[case::string(
        "\"*\"",
        DeError::TypeMismatch { expected: "path-expr single-key map", got: "string", path: vec![] }
    )]
    #[case::keyword(
        ":bond",
        DeError::TypeMismatch { expected: "path-expr single-key map", got: "keyword", path: vec![] }
    )]
    #[case::unknown_key(
        "{:concat []}",
        DeError::UnknownField { key: "concat".into(), path: vec!["path-expr".into()] }
    )]
    #[case::repeat_missing_expr(
        "{:repeat {:count 2}}",
        DeError::MissingField { key: "expr".into(), path: vec!["repeat".into()] }
    )]
    #[case::repeat_missing_count(
        "{:repeat {:expr {:bond \"*\"}}}",
        DeError::MissingField { key: "count".into(), path: vec!["repeat".into()] }
    )]
    #[case::repeat_unknown_field(
        "{:repeat {:expr {:bond \"*\"} :count 2 :extra 1}}",
        DeError::UnknownField { key: "extra".into(), path: vec!["repeat".into()] }
    )]
    #[case::unknown_bond_keyword(
        "{:bond :bogus}",
        DeError::Custom("unknown bond keyword :bogus".into())
    )]
    fn test_path_expr_dsl_error(#[case] source: &str, #[case] expected: DeError) {
        assert_eq!(
            PathExprDsl::from_edn(&read_string(source).unwrap()),
            Err(expected.clone())
        );
        assert_eq!(PathExprDsl::from_edn_str(source), Err(expected.into()));
    }

    #[rstest]
    #[case::index_refs(
        "{:intramolecular [0 1]}",
        MoleculeConstraintDsl::Path {
            start: AtomRef::Index(0),
            end: AtomRef::Index(1),
            expr: PathExprDsl(PathExpr::repeat(
                PathExpr::bond(BondForm::default()),
                NumForm::RangeFrom(1),
            )),
        },
        "{:path {:start 0 :end 1 :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}}}"
    )]
    #[case::keyword_refs(
        "{:intramolecular [:a :b]}",
        MoleculeConstraintDsl::Path {
            start: AtomRef::Keyword("a".into()),
            end: AtomRef::Keyword("b".into()),
            expr: PathExprDsl(PathExpr::repeat(
                PathExpr::bond(BondForm::default()),
                NumForm::RangeFrom(1),
            )),
        },
        "{:path {:start :a :end :b :expr {:repeat {:expr {:bond \"*\"} :count \"(1..)\"}}}}"
    )]
    #[case::path_reversed_keys(
        "{:path {:expr {:bond :single} :end 1 :start 0}}",
        MoleculeConstraintDsl::Path {
            start: AtomRef::Index(0),
            end: AtomRef::Index(1),
            expr: PathExprDsl(PathExpr::bond(BondForm::from_order(1))),
        },
        "{:path {:start 0 :end 1 :expr {:bond :single}}}"
    )]
    fn test_molecule_constraint_dsl_parse_forms(
        #[case] source: &str,
        #[case] expected: MoleculeConstraintDsl,
        #[case] canonical: &str,
    ) {
        let via_tree = MoleculeConstraintDsl::from_edn(&read_string(source).unwrap()).unwrap();
        let via_stream = MoleculeConstraintDsl::from_edn_str(source).unwrap();
        assert_eq!(via_tree, expected);
        assert_eq!(via_stream, expected);
        assert_eq!(via_tree.to_edn(), read_string(canonical).unwrap());
        assert_eq!(
            ConstraintDsl::from_edn(&read_string(source).unwrap()).unwrap(),
            ConstraintDsl::Molecule(expected.clone()),
        );
        assert_eq!(
            ConstraintDsl::from_edn_str(source).unwrap(),
            ConstraintDsl::Molecule(expected),
        );
    }

    #[rustfmt::skip]
    #[rstest]
    #[case::connected_empty_map(
        "{:connected {}}",
        DeError::UnknownField { key: "connected".into(), path: vec!["molecule-constraint".into()] },
        DeError::UnknownField { key: "connected".into(), path: vec!["constraint".into()] },
    )]
    #[case::connected_atoms_map(
        "{:connected {:atoms [0 1]}}",
        DeError::UnknownField { key: "connected".into(), path: vec!["molecule-constraint".into()] },
        DeError::UnknownField { key: "connected".into(), path: vec!["constraint".into()] },
    )]
    #[case::unknown_keyword(
        ":bogus",
        DeError::Custom("unknown molecule-constraint keyword :bogus".into()),
        DeError::Custom("unknown constraint keyword :bogus".into()),
    )]
    #[case::intramolecular_empty(
        "{:intramolecular []}",
        DeError::Custom("intramolecular must have 2 atoms, got 0".into()),
        DeError::Custom("intramolecular must have 2 atoms, got 0".into()),
    )]
    #[case::intramolecular_one(
        "{:intramolecular [0]}",
        DeError::Custom("intramolecular must have 2 atoms, got 1".into()),
        DeError::Custom("intramolecular must have 2 atoms, got 1".into()),
    )]
    #[case::intramolecular_three(
        "{:intramolecular [0 1 2]}",
        DeError::Custom("intramolecular must have 2 atoms, got 3".into()),
        DeError::Custom("intramolecular must have 2 atoms, got 3".into()),
    )]
    #[case::intramolecular_same_index(
        "{:intramolecular [0 0]}",
        DeError::Custom("intramolecular requires 2 distinct atoms".into()),
        DeError::Custom("intramolecular requires 2 distinct atoms".into()),
    )]
    #[case::intramolecular_same_keyword(
        "{:intramolecular [:a :a]}",
        DeError::Custom("intramolecular requires 2 distinct atoms".into()),
        DeError::Custom("intramolecular requires 2 distinct atoms".into()),
    )]
    #[case::path_missing_start(
        "{:path {:end 1 :expr {:bond \"*\"}}}",
        DeError::MissingField { key: "start".into(), path: vec!["path".into()] },
        DeError::MissingField { key: "start".into(), path: vec!["path".into()] },
    )]
    #[case::path_missing_end(
        "{:path {:start 0 :expr {:bond \"*\"}}}",
        DeError::MissingField { key: "end".into(), path: vec!["path".into()] },
        DeError::MissingField { key: "end".into(), path: vec!["path".into()] },
    )]
    #[case::path_missing_expr(
        "{:path {:start 0 :end 1}}",
        DeError::MissingField { key: "expr".into(), path: vec!["path".into()] },
        DeError::MissingField { key: "expr".into(), path: vec!["path".into()] },
    )]
    fn test_molecule_constraint_dsl_error(
        #[case] source: &str,
        #[case] expected_mol: DeError,
        #[case] expected_constraint: DeError,
    ) {
        let edn = read_string(source).unwrap();
        assert_eq!(MoleculeConstraintDsl::from_edn(&edn), Err(expected_mol.clone()));
        assert_eq!(MoleculeConstraintDsl::from_edn_str(source), Err(expected_mol.into()));
        assert_eq!(ConstraintDsl::from_edn(&edn), Err(expected_constraint.clone()));
        assert_eq!(ConstraintDsl::from_edn_str(source), Err(expected_constraint.into()));
    }
}
