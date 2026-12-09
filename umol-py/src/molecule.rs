//! `Molecule` — an owned graph-IR root, wrapping
//! `umol_graph_ir::ir::Molecule`.

use std::str::FromStr;

use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use umol_graph::export::export_smiles_with;
use umol_graph::fingerprint::PatternFingerprinter as GraphPatternFingerprinter;
use umol_graph::ingest::{ingest_smiles_unresolved_with, ingest_smiles_with};
use umol_graph::ops::model::{
    ChemistryModel as GraphChemistryModel, ValenceModel as GraphValenceModel,
};
use umol_graph::ops::resolve::{
    IsotopePolicy as GraphIsotopePolicy, ResolveConfig as GraphResolveConfig,
    Resolver as GraphResolver,
};
use umol_graph::ops::transform::{
    AddStereoConfig as GraphAddStereoConfig, FoldHydrogensSelection as GraphFoldHydrogensSelection,
    RemoveStereoConfig as GraphRemoveStereoConfig, StereoEnumerator as GraphStereoEnumerator,
    Transform, UnfoldHydrogensSelection as GraphUnfoldHydrogensSelection,
};
use umol_graph_ir::dsl::MoleculeDsl as GraphIrMoleculeDsl;
use umol_graph_ir::ir::{
    AtomId as GraphIrAtomId, BondId as GraphIrBondId, FromIr, IntoIr, Molecule as GraphIrMolecule,
    MoleculeEntries as GraphIrMoleculeEntries, React as GraphIrReact,
};
use umol_io::smiles::SmilesIoConfig as IoSmilesIoConfig;
use umol_utils::solution::Solution as GraphSolution;

use crate::aromatic::{AromaticSystemForm, AromaticSystemViews};
use crate::atom::{AtomForm, AtomViews};
use crate::bond::{BondForm, BondViews};
use crate::compact::MoleculeCompaction;
use crate::constraint::molecule::{Constraint, ConstraintsView};
use crate::correspondence::MoleculeCorrespondence;
use crate::dative::{DativeBondForm, DativeBondViews};
use crate::defaults::MoleculeDefaults;
use crate::edit::Edits;
use crate::error::{
    add_stereo_error, aromatize_error, fingerprint_error, fold_hydrogens_error, kekulize_error,
    metadata_error, molecule_apply_error, parse_error, remove_stereo_error, smiles_input_error,
    smiles_output_error, unfold_hydrogens_error, InvalidStructureError, InvalidatedViewError,
};
use crate::fingerprint::config::{
    HashedFingerprintConfig, PatternFingerprintConfig, StructuralFingerprintConfig,
};
use crate::fingerprint::value::{
    BitFp, CountedHashedFeatureSet, HashedFeatureSet, StructuralFeatureSet,
};
use crate::metadata::{Entity, MoleculeMetadata};
use crate::model::aromaticity::{AromaticityConfig, AromaticityModel};
use crate::model::stereo::StereoModel;
use crate::model::ChemistryModel;
use crate::multicenter::{MulticenterBondForm, MulticenterBondViews};
use crate::noncovalent::{NoncovalentBondForm, NoncovalentBondViews};
use crate::reaction::{
    PreparedReaction, Reaction, ReactionApplicationConfig, ReactionProductsIter,
};
use crate::resolve::{ResolveConfig, ResolveContradiction, ResolveReport, Solution};
use crate::ring::{RingConfig, RingModel, RingViews};
use crate::smiles::SmilesIoConfig;
use crate::stereo::{
    StereoAtomForm, StereoAtomViews, StereoBondForm, StereoBondViews, StereoLigand, StereoSite,
    StereogenicSiteKind,
};
use crate::substructure::SubstructureSearchConfig;
use crate::symmetry::{GraphSymmetry, GraphSymmetryConfig, GraphSymmetryView};
use crate::transaction::{MoleculeEditor, RollbackMethod};
use crate::transform::{
    AddStereoConfig, EnumerateStereoConfig, EnumerateStereoIter, FoldHydrogensSelection,
    KekulizeConfig, RemoveStereoConfig, UnfoldHydrogensSelection,
};

/// A molecule: the owned graph-IR root.
///
/// Copy-producing operations preserve the source and its views. Whole-molecule mutation
/// invalidates existing views; ordinary attribute changes remain visible through them.
#[pyclass(module = "umol")]
#[derive(Debug)]
pub struct Molecule {
    value: GraphIrMolecule,
    counter: u64,
}

#[pymethods]
impl Molecule {
    /// An empty molecule: zero atoms, zero bonds.
    #[new]
    fn new() -> Self {
        Self::from_rust(GraphIrMolecule::new())
    }

    /// Parse a molecule from its EDN representation under explicit construction defaults.
    #[staticmethod]
    #[pyo3(signature = (text, *, defaults=None))]
    fn parse(text: &str, defaults: Option<MoleculeDefaults>) -> PyResult<Self> {
        let defaults = defaults.unwrap_or_else(MoleculeDefaults::new);
        let molecule = GraphIrMoleculeDsl::from_str(text)
            .map_err(parse_error)?
            .into_ir(defaults.to_rust());
        Ok(Self::from_rust(molecule))
    }

    /// Parse a molecule and return `(molecule, metadata)`, retaining entity
    /// keywords and atom aliases for metadata-preserving rendering.
    #[staticmethod]
    #[pyo3(signature = (text, *, defaults=None))]
    fn parse_with_metadata(
        text: &str,
        defaults: Option<MoleculeDefaults>,
    ) -> PyResult<(Self, MoleculeMetadata)> {
        let defaults = defaults.unwrap_or_else(MoleculeDefaults::new);
        let dsl = GraphIrMoleculeDsl::from_str(text).map_err(parse_error)?;
        let metadata = MoleculeMetadata::from_rust(dsl.metadata().clone());
        Ok((Self::from_rust(dsl.into_ir(defaults.to_rust())), metadata))
    }

    /// Render a canonical positional DSL representation without entity
    /// keywords or atom aliases.
    #[pyo3(signature = (*, defaults=None))]
    fn render(&self, defaults: Option<MoleculeDefaults>) -> String {
        let defaults = defaults.unwrap_or_else(MoleculeDefaults::new);
        GraphIrMoleculeDsl::from_ir(self.to_rust(), defaults.to_rust()).to_string()
    }

    /// Render a canonical DSL representation with persistent metadata.
    ///
    /// Raises `MetadataError` if the detached metadata is not coherent with
    /// this molecule.
    #[pyo3(signature = (metadata, *, defaults=None))]
    fn render_with_metadata(
        &self,
        metadata: &MoleculeMetadata,
        defaults: Option<MoleculeDefaults>,
    ) -> PyResult<String> {
        let defaults = defaults.unwrap_or_else(MoleculeDefaults::new);
        let lowered = GraphIrMoleculeDsl::from_ir(self.to_rust(), defaults.to_rust())
            .into_parts()
            .0;
        GraphIrMoleculeDsl::new(lowered, metadata.to_rust().clone())
            .map(|dsl| dsl.to_string())
            .map_err(metadata_error)
    }

    fn __str__(&self) -> String {
        self.render(None)
    }

    /// A molecule from its entries. Each bond is a `(first, second, bond)` triple:
    /// two atom indices into `atoms` and a `BondForm`. Each dative bond is a
    /// `(donors, acceptor, bond)` triple: a list of donor atom indices, one
    /// acceptor atom index, and a `DativeBondForm`. Each aromatic system is an
    /// `(atoms, system)` pair: a list of member atom indices and an `AromaticSystemForm`.
    /// Each multicenter bond is an `(atoms, bond)` pair: a list of member atom indices
    /// and a `MulticenterBondForm`. Each noncovalent bond is a `([first, second], bond)`
    /// pair: the two (unordered) endpoint atom indices and a `NoncovalentBondForm`. Each
    /// stereo atom / stereo bond is a `(site, ligands, value)` triple: the site atom / bond
    /// index, a list of `StereoLigand`s in frame order, and a `StereoAtomForm` / `StereoBondForm`.
    #[staticmethod]
    #[pyo3(signature = (atoms, *, bonds=Vec::new(), dative_bonds=Vec::new(), aromatic_systems=Vec::new(), multicenter_bonds=Vec::new(), noncovalent_bonds=Vec::new(), stereo_atoms=Vec::new(), stereo_bonds=Vec::new(), constraints=Vec::new()))]
    #[allow(clippy::too_many_arguments)] // one argument per entity kind — the full molecule surface
    fn from_entries(
        py: Python<'_>,
        atoms: Vec<Py<AtomForm>>,
        bonds: Vec<(u32, u32, Py<BondForm>)>,
        dative_bonds: Vec<(Vec<u32>, u32, Py<DativeBondForm>)>,
        aromatic_systems: Vec<(Vec<u32>, Py<AromaticSystemForm>)>,
        multicenter_bonds: Vec<(Vec<u32>, Py<MulticenterBondForm>)>,
        noncovalent_bonds: Vec<([u32; 2], Py<NoncovalentBondForm>)>,
        stereo_atoms: Vec<(u32, Vec<StereoLigand>, Py<StereoAtomForm>)>,
        stereo_bonds: Vec<(u32, Vec<StereoLigand>, Py<StereoBondForm>)>,
        constraints: Vec<Py<Constraint>>,
    ) -> PyResult<Self> {
        let ir_atoms = atoms
            .iter()
            .map(|atom| atom.bind(py).borrow().to_rust().clone())
            .collect();
        let ir_bonds = bonds
            .iter()
            .map(|(first, second, bond)| {
                (
                    GraphIrAtomId(*first),
                    GraphIrAtomId(*second),
                    bond.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_dative = dative_bonds
            .iter()
            .map(|(donors, acceptor, bond)| {
                (
                    donors.iter().map(|&donor| GraphIrAtomId(donor)).collect(),
                    GraphIrAtomId(*acceptor),
                    bond.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_aromatic = aromatic_systems
            .iter()
            .map(|(atoms, system)| {
                (
                    atoms.iter().map(|&atom| GraphIrAtomId(atom)).collect(),
                    system.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_multicenter = multicenter_bonds
            .iter()
            .map(|(atoms, bond)| {
                (
                    atoms.iter().map(|&atom| GraphIrAtomId(atom)).collect(),
                    bond.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_noncovalent = noncovalent_bonds
            .iter()
            .map(|([first, second], bond)| {
                (
                    [GraphIrAtomId(*first), GraphIrAtomId(*second)],
                    bond.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_stereo_atoms = stereo_atoms
            .iter()
            .map(|(site, ligands, value)| {
                (
                    GraphIrAtomId(*site),
                    ligands.iter().copied().map(StereoLigand::to_rust).collect(),
                    value.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_stereo_bonds = stereo_bonds
            .iter()
            .map(|(site, ligands, value)| {
                (
                    GraphIrBondId(*site),
                    ligands.iter().copied().map(StereoLigand::to_rust).collect(),
                    value.bind(py).borrow().to_rust().clone(),
                )
            })
            .collect();
        let ir_constraints = constraints
            .iter()
            .map(|constraint| constraint.bind(py).borrow().to_rust(py))
            .collect::<PyResult<Vec<_>>>()?;
        GraphIrMolecule::try_from_entries(GraphIrMoleculeEntries {
            atoms: ir_atoms,
            bonds: ir_bonds,
            dative: ir_dative,
            aromatic: ir_aromatic,
            multicenter: ir_multicenter,
            noncovalent: ir_noncovalent,
            stereo_atoms: ir_stereo_atoms,
            stereo_bonds: ir_stereo_bonds,
            constraints: ir_constraints.into(),
        })
        .map(Self::from_rust)
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Ingest a molecule from SMILES, resolving it by default.
    /// Defaults are OpenSMILES, SMILES valence, Natural isotope completion and Strict wildcard handling.
    /// With resolve=False, apply format-owned defaults and convert to graph IR without
    /// resolution; chemistry_model and resolve_config are ignored. io_config applies
    /// in both modes. An explicitly supplied resolve_config is preserved when resolving.
    #[staticmethod]
    #[pyo3(signature = (source, *, resolve=true, io_config=None, chemistry_model=None, resolve_config=None))]
    fn from_smiles(
        source: &str,
        resolve: bool,
        io_config: Option<SmilesIoConfig>,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
    ) -> PyResult<Self> {
        let io_config =
            io_config.map_or_else(IoSmilesIoConfig::opensmiles, SmilesIoConfig::to_rust);
        if !resolve {
            return ingest_smiles_unresolved_with(source, &io_config)
                .map(Self::from_rust)
                .map_err(smiles_input_error);
        }
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel {
                    valence: GraphValenceModel::smiles(),
                    ..GraphChemistryModel::default()
                };
                &default_model
            }
        };
        let resolve_config = resolve_config.map_or_else(
            || GraphResolveConfig {
                isotope: GraphIsotopePolicy::Natural,
                ..Default::default()
            },
            ResolveConfig::to_rust,
        );

        ingest_smiles_with(source, &io_config, chemistry_model, &resolve_config)
            .map(Self::from_rust)
            .map_err(smiles_input_error)
    }

    /// Export this molecule as SMILES text under explicit IO, chemistry, and resolution policies.
    /// Omitted options select OpenSMILES, SMILES valence, and Natural isotope policy.
    /// The molecule is unchanged on success and failure.
    #[pyo3(signature = (*, io_config=None, chemistry_model=None, resolve_config=None))]
    fn to_smiles(
        &self,
        io_config: Option<SmilesIoConfig>,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
    ) -> PyResult<String> {
        let io_config =
            io_config.map_or_else(IoSmilesIoConfig::opensmiles, SmilesIoConfig::to_rust);
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel {
                    valence: GraphValenceModel::smiles(),
                    ..GraphChemistryModel::default()
                };
                &default_model
            }
        };
        let resolve_config = resolve_config.map_or_else(
            || GraphResolveConfig {
                isotope: GraphIsotopePolicy::Natural,
                ..Default::default()
            },
            ResolveConfig::to_rust,
        );

        export_smiles_with(self.to_rust(), &io_config, chemistry_model, &resolve_config)
            .map_err(smiles_output_error)
    }

    /// Copy the molecule into an independent owner.
    fn copy(&self) -> Self {
        Self::from_rust(self.to_rust().clone())
    }

    /// Copy this molecule into an independent editor, preserving the source and its views.
    fn edit(&self) -> MoleculeEditor {
        MoleculeEditor::from_rust(self.to_rust().clone().edit())
    }

    /// Consume the edit batch and return a changed copy of this molecule.
    ///
    /// Raises `TransactionError` when the edits cannot be applied and `InvalidStructureError` when
    /// the modified draft cannot be published as a molecule.
    /// The source and its views remain unchanged on success or failure. A transferred batch stays
    /// consumed even if application or publication fails.
    fn apply(&self, py: Python<'_>, edits: Py<Edits>) -> PyResult<Self> {
        self.to_rust()
            .clone()
            .apply(edits.try_borrow_mut(py)?.take()?)
            .map(Self::from_rust)
            .map_err(molecule_apply_error)
    }

    /// Apply the batch to a copy as in apply, also returning the source-to-result
    /// correspondence.
    fn tracked_apply(
        &self,
        py: Python<'_>,
        edits: Py<Edits>,
    ) -> PyResult<(Self, MoleculeCorrespondence)> {
        self.to_rust()
            .clone()
            .tracked_apply(edits.try_borrow_mut(py)?.take()?)
            .map(|(molecule, correspondence)| {
                (
                    Self::from_rust(molecule),
                    MoleculeCorrespondence::from_rust(correspondence),
                )
            })
            .map_err(molecule_apply_error)
    }

    /// Consume prepared batches in order and apply them in one transaction.
    ///
    /// The input iterable is collected before any batch is consumed.
    /// Each batch has its own handle namespace. Once execution starts, existing views are
    /// invalidated, including on failure or a no-op. Application and integrity failures restore
    /// the molecule under normalized equality, preserving participant order.
    /// If a batch cannot be consumed, earlier batches remain consumed and the molecule is unchanged.
    /// RollbackMethod.Journal is the default; RollbackMethod.Clone edits a working copy.
    #[pyo3(signature = (batches, *, rollback_method=RollbackMethod::Journal))]
    fn transact(
        slf: Py<Self>,
        py: Python<'_>,
        batches: &Bound<'_, PyAny>,
        rollback_method: RollbackMethod,
    ) -> PyResult<()> {
        let batches = batches
            .try_iter()?
            .map(|item| -> PyResult<Py<Edits>> { Ok(item?.cast_into::<Edits>()?.unbind()) })
            .collect::<PyResult<Vec<_>>>()?;
        let batches = batches
            .into_iter()
            .map(|edits| edits.try_borrow_mut(py)?.take())
            .collect::<PyResult<Vec<_>>>()?;
        let mut molecule = slf.try_borrow_mut(py)?;
        molecule.advance_counter();
        molecule
            .to_rust_mut()
            .transact(batches, rollback_method.to_rust())
            .map_err(molecule_apply_error)
    }

    /// Apply prepared batches and return the transaction-entry to result correspondence.
    ///
    /// Batches are consumed and existing views are invalidated as in transact.
    /// RollbackMethod.Journal is the default; RollbackMethod.Clone edits a working copy.
    #[pyo3(signature = (batches, *, rollback_method=RollbackMethod::Journal))]
    fn tracked_transact(
        slf: Py<Self>,
        py: Python<'_>,
        batches: &Bound<'_, PyAny>,
        rollback_method: RollbackMethod,
    ) -> PyResult<MoleculeCorrespondence> {
        let batches = batches
            .try_iter()?
            .map(|item| -> PyResult<Py<Edits>> { Ok(item?.cast_into::<Edits>()?.unbind()) })
            .collect::<PyResult<Vec<_>>>()?;
        let batches = batches
            .into_iter()
            .map(|edits| edits.try_borrow_mut(py)?.take())
            .collect::<PyResult<Vec<_>>>()?;
        let mut molecule = slf.try_borrow_mut(py)?;
        molecule.advance_counter();
        molecule
            .to_rust_mut()
            .tracked_transact(batches, rollback_method.to_rust())
            .map(MoleculeCorrespondence::from_rust)
            .map_err(molecule_apply_error)
    }

    /// Combine by disjoint concatenation. For each entity kind, this molecule's ids remain
    /// the prefix and other follows in its original order.
    fn combine(&self, other: &Self) -> Self {
        Self::from_rust(self.to_rust().clone().combine(other.to_rust()))
    }

    /// Append other in place, preserving existing ids and each entity kind's order.
    fn combine_from(slf: Py<Self>, py: Python<'_>, other: Py<Self>) -> PyResult<()> {
        let other = other.try_borrow(py)?.to_rust().clone();
        let mut molecule = slf.try_borrow_mut(py)?;
        molecule.advance_counter();
        molecule.to_rust_mut().combine_from(&other);
        Ok(())
    }

    /// Combine an iterable by disjoint concatenation, in input order for each entity kind.
    #[staticmethod]
    fn combine_all(py: Python<'_>, molecules: &Bound<'_, PyAny>) -> PyResult<Self> {
        let molecules = molecules
            .try_iter()?
            .map(|item| -> PyResult<Py<Molecule>> { Ok(item?.cast_into::<Molecule>()?.unbind()) })
            .collect::<PyResult<Vec<_>>>()?;
        let borrowed = molecules
            .iter()
            .map(|molecule| molecule.try_borrow(py))
            .collect::<Result<Vec<_>, _>>()?;
        let molecules = borrowed.iter().map(|molecule| molecule.to_rust());
        Ok(Self::from_rust(GraphIrMolecule::combine_all(molecules)))
    }

    /// Resolve a copy of this molecule under the chemistry model.
    ///
    /// Determined carries the resolved molecule. The source and its views remain
    /// unchanged on every outcome. No report is built.
    /// The default model is ChemistryModel.default(). WildcardPolicy.Admit permits a
    /// partial result when the phases can finish with the wildcard fields open.
    ///
    /// Raises RuntimeError for planning errors.
    #[pyo3(signature = (*, chemistry_model=None, resolve_config=None))]
    fn resolve(
        &self,
        py: Python<'_>,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
    ) -> PyResult<Solution> {
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel::default();
                &default_model
            }
        };
        let resolve_config =
            resolve_config.map_or_else(GraphResolveConfig::default, ResolveConfig::to_rust);
        let solution = GraphResolver::with_config(chemistry_model, resolve_config)
            .resolve(self.to_rust().clone())
            .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
        Ok(match solution {
            GraphSolution::Determined(molecule) => Solution::Determined {
                molecule: Some(Py::new(py, Self::from_rust(molecule))?),
            },
            GraphSolution::Underdetermined(()) => Solution::Underdetermined {},
            GraphSolution::Contradictory(contradiction) => Solution::Contradictory {
                contradiction: ResolveContradiction::from_rust(contradiction),
            },
        })
    }

    /// Resolve a copy of this molecule and return (solution, report).
    ///
    /// Ownership and errors follow resolve. Determined carries the resolved molecule.
    /// The report is present for Determined and Underdetermined, and None for Contradictory.
    #[pyo3(signature = (*, chemistry_model=None, resolve_config=None))]
    fn resolve_with_report(
        &self,
        py: Python<'_>,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
    ) -> PyResult<(Solution, Option<ResolveReport>)> {
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel::default();
                &default_model
            }
        };
        let resolve_config =
            resolve_config.map_or_else(GraphResolveConfig::default, ResolveConfig::to_rust);
        let solution = GraphResolver::with_config(chemistry_model, resolve_config)
            .resolve_with_report(self.to_rust().clone())
            .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
        Ok(match solution {
            GraphSolution::Determined((molecule, report)) => (
                Solution::Determined {
                    molecule: Some(Py::new(py, Self::from_rust(molecule))?),
                },
                Some(ResolveReport::from_rust(report)),
            ),
            GraphSolution::Underdetermined(report) => (
                Solution::Underdetermined {},
                Some(ResolveReport::from_rust(report)),
            ),
            GraphSolution::Contradictory(contradiction) => (
                Solution::Contradictory {
                    contradiction: ResolveContradiction::from_rust(contradiction),
                },
                None,
            ),
        })
    }

    /// Resolve in place, retaining changes only on Determined.
    ///
    /// Other outcomes restore the molecule under normalized equality. Existing views
    /// are invalidated once execution starts, including on rejection or error.
    /// Determined has molecule=None; no report is built. Defaults and errors follow resolve.
    /// Rollback defaults to Clone; Journal provides the same recovery guarantee.
    #[pyo3(signature = (*, chemistry_model=None, resolve_config=None, rollback_method=RollbackMethod::Clone))]
    fn resolve_into(
        &mut self,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
        rollback_method: RollbackMethod,
    ) -> PyResult<Solution> {
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel::default();
                &default_model
            }
        };
        let resolve_config =
            resolve_config.map_or_else(GraphResolveConfig::default, ResolveConfig::to_rust);
        self.advance_counter();
        let solution = GraphResolver::with_config(chemistry_model, resolve_config)
            .resolve_into(self.to_rust_mut(), rollback_method.to_rust())
            .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
        Ok(match solution {
            GraphSolution::Determined(()) => Solution::Determined { molecule: None },
            GraphSolution::Underdetermined(()) => Solution::Underdetermined {},
            GraphSolution::Contradictory(contradiction) => Solution::Contradictory {
                contradiction: ResolveContradiction::from_rust(contradiction),
            },
        })
    }

    /// Resolve in place and return (solution, report).
    ///
    /// Mutation, restoration, invalidation, and errors follow resolve_into.
    /// The report is present for Determined and Underdetermined, and None for Contradictory.
    #[pyo3(signature = (*, chemistry_model=None, resolve_config=None, rollback_method=RollbackMethod::Clone))]
    fn resolve_into_with_report(
        &mut self,
        chemistry_model: Option<PyRef<'_, ChemistryModel>>,
        resolve_config: Option<ResolveConfig>,
        rollback_method: RollbackMethod,
    ) -> PyResult<(Solution, Option<ResolveReport>)> {
        let default_model;
        let chemistry_model = match &chemistry_model {
            Some(model) => model.to_rust(),
            None => {
                default_model = GraphChemistryModel::default();
                &default_model
            }
        };
        let resolve_config =
            resolve_config.map_or_else(GraphResolveConfig::default, ResolveConfig::to_rust);
        self.advance_counter();
        let solution = GraphResolver::with_config(chemistry_model, resolve_config)
            .resolve_into_with_report(self.to_rust_mut(), rollback_method.to_rust())
            .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
        Ok(match solution {
            GraphSolution::Determined(report) => (
                Solution::Determined { molecule: None },
                Some(ResolveReport::from_rust(report)),
            ),
            GraphSolution::Underdetermined(report) => (
                Solution::Underdetermined {},
                Some(ResolveReport::from_rust(report)),
            ),
            GraphSolution::Contradictory(contradiction) => (
                Solution::Contradictory {
                    contradiction: ResolveContradiction::from_rust(contradiction),
                },
                None,
            ),
        })
    }

    /// Aromatize an independent copy using the supplied model and optional configuration.
    ///
    /// Preserves this molecule and its views on every outcome. Raises RuntimeError for setup
    /// errors, UnderdeterminedError for missing data, or ContradictionError for contradictions.
    #[pyo3(signature = (model, *, config=None))]
    fn aromatize(
        &self,
        model: &AromaticityModel,
        config: Option<AromaticityConfig>,
    ) -> PyResult<Self> {
        self.to_rust()
            .clone()
            .aromatize(&model.to_rust(), config.unwrap_or_default().to_rust())
            .map(Self::from_rust)
            .map_err(aromatize_error)
    }

    /// Aromatize in place. Rejection preserves the molecule; errors follow aromatize.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    /// Earlier successful transformations remain applied if this call fails.
    #[pyo3(signature = (model, *, config=None))]
    fn aromatize_into(
        &mut self,
        model: &AromaticityModel,
        config: Option<AromaticityConfig>,
    ) -> PyResult<()> {
        let model = model.to_rust();
        let config = config.unwrap_or_default().to_rust();
        self.advance_counter();
        self.to_rust_mut()
            .aromatize_into(&model, config)
            .map_err(aromatize_error)
    }

    /// Kekulize an independent copy using the supplied atom order and optional configuration.
    ///
    /// Preserves this molecule and its views on every outcome. Raises UnderdeterminedError for
    /// missing data, ValueError for an invalid order, InvalidStructureError for inconsistent
    /// electron-count length, ContradictionError for contradictions, or ModelConversionError
    /// when localization is unavailable.
    #[pyo3(signature = (node_order, *, config=None))]
    fn kekulize(&self, node_order: Vec<u32>, config: Option<KekulizeConfig>) -> PyResult<Self> {
        self.to_rust()
            .clone()
            .kekulize(
                node_order.into_iter().map(GraphIrAtomId).collect(),
                config.unwrap_or_default().to_rust(),
            )
            .map(Self::from_rust)
            .map_err(kekulize_error)
    }

    /// Kekulize in place. Rejection preserves the molecule; errors follow kekulize.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    /// Earlier successful transformations remain applied if this call fails.
    #[pyo3(signature = (node_order, *, config=None))]
    fn kekulize_into(
        &mut self,
        node_order: Vec<u32>,
        config: Option<KekulizeConfig>,
    ) -> PyResult<()> {
        let node_order = node_order.into_iter().map(GraphIrAtomId).collect();
        let config = config.unwrap_or_default().to_rust();
        self.advance_counter();
        self.to_rust_mut()
            .kekulize_into(node_order, config)
            .map_err(kekulize_error)
    }

    /// Delocalize charge in an independent copy, preserving this molecule and its views.
    fn delocalize_charge(&self) -> Self {
        let molecule = self
            .to_rust()
            .clone()
            .delocalize_charge()
            .unwrap_or_else(|error| match error {});
        Self::from_rust(molecule)
    }

    /// Delocalize charge in place, invalidating existing views and iterators even on a no-op.
    fn delocalize_charge_into(&mut self) {
        self.advance_counter();
        self.to_rust_mut()
            .delocalize_charge_into()
            .unwrap_or_else(|error| match error {});
    }

    /// Fold selected eligible explicit hydrogens in an independent copy, preserving this molecule
    /// and its views.
    ///
    /// Omitting `selection` folds all eligible ordinary hydrogens. An explicit selection checks
    /// every named atom ID strictly. Raises IndexError for unavailable atom IDs,
    /// InvalidStructureError for ineligible selected hydrogens or negative affected partner counts,
    /// UnderdeterminedError for nonliteral partner counts on explicitly selected hydrogens, or
    /// ModelConversionError when folding cannot preserve a stereo frame.
    ///
    /// Example:
    ///
    /// ```python
    /// product = molecule.fold_hydrogens()
    /// product.unfold_hydrogens_into()
    /// ```
    #[pyo3(signature = (*, selection=None))]
    fn fold_hydrogens(&self, selection: Option<&FoldHydrogensSelection>) -> PyResult<Self> {
        let selection = selection.map_or_else(GraphFoldHydrogensSelection::default, |selection| {
            selection.to_rust().clone()
        });
        self.to_rust()
            .clone()
            .fold_hydrogens(selection)
            .map(Self::from_rust)
            .map_err(fold_hydrogens_error)
    }

    /// Fold selected hydrogens in place. Rejection preserves the molecule; errors follow
    /// fold_hydrogens.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    /// Earlier successful transformations remain applied if this call fails.
    #[pyo3(signature = (*, selection=None))]
    fn fold_hydrogens_into(&mut self, selection: Option<&FoldHydrogensSelection>) -> PyResult<()> {
        let selection = selection.map_or_else(GraphFoldHydrogensSelection::default, |selection| {
            selection.to_rust().clone()
        });
        self.advance_counter();
        self.to_rust_mut()
            .fold_hydrogens_into(selection)
            .map_err(fold_hydrogens_error)
    }

    /// Unfold literal hydrogen counts on selected partners in an independent copy, preserving this
    /// molecule and its views.
    ///
    /// Omitting `selection` unfolds all partners with positive literal counts. An explicit
    /// selection checks every named partner strictly. Raises IndexError for unavailable atom IDs,
    /// InvalidStructureError for negative selected counts or disagreement with a stereo frame, or
    /// UnderdeterminedError for a nonliteral count on an explicitly selected partner or backing a
    /// virtual stereo hydrogen.
    #[pyo3(signature = (*, selection=None))]
    fn unfold_hydrogens(&self, selection: Option<&UnfoldHydrogensSelection>) -> PyResult<Self> {
        let selection = selection
            .map_or_else(GraphUnfoldHydrogensSelection::default, |selection| {
                selection.to_rust().clone()
            });
        self.to_rust()
            .clone()
            .unfold_hydrogens(selection)
            .map(Self::from_rust)
            .map_err(unfold_hydrogens_error)
    }

    /// Unfold selected hydrogens in place. Rejection preserves the molecule; errors follow
    /// unfold_hydrogens.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    /// Earlier successful transformations remain applied if this call fails.
    #[pyo3(signature = (*, selection=None))]
    fn unfold_hydrogens_into(
        &mut self,
        selection: Option<&UnfoldHydrogensSelection>,
    ) -> PyResult<()> {
        let selection = selection
            .map_or_else(GraphUnfoldHydrogensSelection::default, |selection| {
                selection.to_rust().clone()
            });
        self.advance_counter();
        self.to_rust_mut()
            .unfold_hydrogens_into(selection)
            .map_err(unfold_hydrogens_error)
    }

    /// Add selected stereo in an independent copy, preserving the source and its views.
    #[pyo3(signature = (model, *, config=None))]
    fn add_stereo(
        &self,
        py: Python<'_>,
        model: &StereoModel,
        config: Option<&AddStereoConfig>,
    ) -> PyResult<Self> {
        let config = config.map_or_else(GraphAddStereoConfig::default, |config| {
            config.to_rust().clone()
        });
        self.to_rust()
            .clone()
            .add_stereo(&model.to_rust(), config)
            .map(Self::from_rust)
            .map_err(|error| add_stereo_error(py, error))
    }

    /// Add selected stereo in place. Rejection preserves the molecule.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    #[pyo3(signature = (model, *, config=None))]
    fn add_stereo_into(
        &mut self,
        py: Python<'_>,
        model: &StereoModel,
        config: Option<&AddStereoConfig>,
    ) -> PyResult<()> {
        let model = model.to_rust();
        let config = config.map_or_else(GraphAddStereoConfig::default, |config| {
            config.to_rust().clone()
        });
        self.advance_counter();
        self.to_rust_mut()
            .add_stereo_into(&model, config)
            .map_err(|error| add_stereo_error(py, error))
    }

    /// Remove selected stereo in an independent copy, preserving the source and its views.
    #[pyo3(signature = (model, *, config=None))]
    fn remove_stereo(
        &self,
        py: Python<'_>,
        model: &StereoModel,
        config: Option<&RemoveStereoConfig>,
    ) -> PyResult<Self> {
        let config = config.map_or_else(GraphRemoveStereoConfig::default, |config| {
            config.to_rust().clone()
        });
        self.to_rust()
            .clone()
            .remove_stereo(&model.to_rust(), config)
            .map(Self::from_rust)
            .map_err(|error| remove_stereo_error(py, error))
    }

    /// Remove selected stereo in place. Rejection preserves the molecule.
    ///
    /// Execution invalidates existing views and iterators, including on rejection or a no-op.
    #[pyo3(signature = (model, *, config=None))]
    fn remove_stereo_into(
        &mut self,
        py: Python<'_>,
        model: &StereoModel,
        config: Option<&RemoveStereoConfig>,
    ) -> PyResult<()> {
        let model = model.to_rust();
        let config = config.map_or_else(GraphRemoveStereoConfig::default, |config| {
            config.to_rust().clone()
        });
        self.advance_counter();
        self.to_rust_mut()
            .remove_stereo_into(&model, config)
            .map_err(|error| remove_stereo_error(py, error))
    }

    /// Lazily enumerate consistent absolute stereo assignments in the supplied site order.
    ///
    /// Preserves this molecule and its views. The native iterator owns one source snapshot;
    /// later source mutation does not affect it. Each result is independently mutable.
    /// Preparation rejection yields an empty iterator. Assignments are not deduplicated.
    #[pyo3(signature = (model, sites, *, config=None))]
    fn enumerate_stereo(
        &self,
        model: &StereoModel,
        sites: Vec<StereoSite>,
        config: Option<&EnumerateStereoConfig>,
    ) -> EnumerateStereoIter {
        let model = model.to_rust();
        let sites = sites.into_iter().map(StereoSite::to_rust).collect();
        let transformer = match config {
            Some(config) => {
                GraphStereoEnumerator::with_config(&model, config.to_rust().clone(), sites)
            }
            None => GraphStereoEnumerator::new(&model, sites),
        };
        EnumerateStereoIter::from_rust(transformer.transform_iter(self.to_rust()))
    }

    /// Apply `reaction` and lazily emit one connected product-component list per match.
    ///
    /// Matching is eager; product construction and splitting are lazy. The returned one-shot
    /// iterator owns snapshots of this molecule and the reaction. Reaction-wide precondition
    /// failures raise `InvalidStructureError` here; failures while realizing a match are raised by
    /// iteration.
    ///
    /// Example: `product_sets = molecule.react(reaction)`.
    #[pyo3(signature = (reaction, *, config=None))]
    fn react(
        &self,
        py: Python<'_>,
        reaction: &Reaction,
        config: Option<ReactionApplicationConfig>,
    ) -> PyResult<Py<ReactionProductsIter>> {
        let reaction = reaction.to_rust(py)?;
        let products = GraphIrReact::react(
            self.to_rust(),
            &reaction,
            config.unwrap_or_default().to_rust(),
        )
        .map_err(|error| InvalidStructureError::new_err(error.to_string()))?;

        Py::new(py, ReactionProductsIter::from_rust(products))
    }

    /// Apply a `PreparedReaction` and lazily emit one connected product-component list per match.
    ///
    /// Reaction-wide preconditions were checked when `reaction` was prepared; per-match failures
    /// are raised during iteration.
    fn react_prepared(
        &self,
        py: Python<'_>,
        reaction: &PreparedReaction,
    ) -> PyResult<Py<ReactionProductsIter>> {
        let products = GraphIrReact::react_prepared(self.to_rust(), reaction.to_rust());
        Py::new(py, ReactionProductsIter::from_rust(products))
    }

    /// Combine `reactants` in iterable order, apply `reaction`, and lazily emit product components.
    ///
    /// Any iterable is accepted, including an empty iterable. Matching is eager; product
    /// construction and splitting are lazy. The returned one-shot iterator owns snapshots of all
    /// inputs. Reaction-wide precondition failures raise `InvalidStructureError` here; failures
    /// while realizing a match are raised by iteration.
    ///
    /// Example: `product_sets = Molecule.react_all([first, second], reaction)`.
    #[staticmethod]
    #[pyo3(signature = (reactants, reaction, *, config=None))]
    fn react_all(
        py: Python<'_>,
        reactants: &Bound<'_, PyAny>,
        reaction: &Reaction,
        config: Option<ReactionApplicationConfig>,
    ) -> PyResult<Py<ReactionProductsIter>> {
        let reactants = reactants
            .try_iter()?
            .map(|item| -> PyResult<Py<Molecule>> { Ok(item?.cast_into::<Molecule>()?.unbind()) })
            .collect::<PyResult<Vec<_>>>()?;
        let reactants = reactants
            .iter()
            .map(|molecule| -> PyResult<_> { Ok(molecule.try_borrow(py)?.to_rust().clone()) })
            .collect::<PyResult<Vec<_>>>()?;
        let reaction = reaction.to_rust(py)?;
        let products = GraphIrReact::react(
            reactants.as_slice(),
            &reaction,
            config.unwrap_or_default().to_rust(),
        )
        .map_err(|error| InvalidStructureError::new_err(error.to_string()))?;

        Py::new(py, ReactionProductsIter::from_rust(products))
    }

    /// Combine `reactants` in iterable order, apply a `PreparedReaction`, and lazily emit product
    /// components.
    ///
    /// Any iterable of `Molecule` is accepted, including an empty iterable. Reaction-wide
    /// preconditions were checked when `reaction` was prepared; per-match failures are raised
    /// during iteration.
    #[staticmethod]
    fn react_all_prepared(
        py: Python<'_>,
        reactants: &Bound<'_, PyAny>,
        reaction: &PreparedReaction,
    ) -> PyResult<Py<ReactionProductsIter>> {
        let reactants = reactants
            .try_iter()?
            .map(|item| -> PyResult<Py<Molecule>> { Ok(item?.cast_into::<Molecule>()?.unbind()) })
            .collect::<PyResult<Vec<_>>>()?;
        let reactants = reactants
            .iter()
            .map(|molecule| -> PyResult<_> { Ok(molecule.try_borrow(py)?.to_rust().clone()) })
            .collect::<PyResult<Vec<_>>>()?;
        let products = GraphIrReact::react_prepared(reactants.as_slice(), reaction.to_rust());

        Py::new(py, ReactionProductsIter::from_rust(products))
    }

    /// Decompose into conservatively connected components, ordered by lowest source atom id.
    fn split(&self) -> Vec<Self> {
        self.to_rust()
            .split()
            .into_iter()
            .map(Self::from_rust)
            .collect()
    }

    /// Return the same components as split, paired with source-to-component correspondences.
    fn tracked_split(&self) -> Vec<(Self, MoleculeCorrespondence)> {
        self.to_rust()
            .tracked_split()
            .into_iter()
            .map(|(component, correspondence)| {
                (
                    Self::from_rust(component),
                    MoleculeCorrespondence::from_rust(correspondence),
                )
            })
            .collect()
    }

    /// Extract the atoms selected by a sub-to-host correspondence, preserving host order.
    fn extract(&self, selection: &MoleculeCorrespondence) -> Self {
        Self::from_rust(self.to_rust().extract(selection.to_rust()))
    }

    /// Return the same extraction and its host-to-result compaction.
    fn tracked_extract(&self, selection: &MoleculeCorrespondence) -> (Self, MoleculeCompaction) {
        let (molecule, compaction) = self.to_rust().tracked_extract(selection.to_rust());
        (
            Self::from_rust(molecule),
            MoleculeCompaction::from_rust(compaction),
        )
    }

    /// Find occurrences of this pattern in `host`.
    #[pyo3(signature = (host, *, config=None))]
    fn substructure_matches(
        &self,
        host: &Self,
        config: Option<SubstructureSearchConfig>,
    ) -> Vec<MoleculeCorrespondence> {
        let config = config.unwrap_or_default().to_rust();
        self.to_rust()
            .substructure_matches(host.to_rust(), config)
            .into_iter()
            .map(MoleculeCorrespondence::from_rust)
            .collect()
    }

    /// Return whether this pattern has at least one occurrence in `host`.
    #[pyo3(signature = (host, *, config=None))]
    fn has_substructure_match(
        &self,
        host: &Self,
        config: Option<SubstructureSearchConfig>,
    ) -> bool {
        let config = config.unwrap_or_default().to_rust();
        self.to_rust()
            .has_substructure_match(host.to_rust(), config)
    }

    /// Return the first occurrence of this pattern in `host`, or `None` if no match exists.
    #[pyo3(signature = (host, *, config=None))]
    fn first_substructure_match(
        &self,
        host: &Self,
        config: Option<SubstructureSearchConfig>,
    ) -> Option<MoleculeCorrespondence> {
        let config = config.unwrap_or_default().to_rust();
        self.to_rust()
            .first_substructure_match(host.to_rust(), config)
            .map(MoleculeCorrespondence::from_rust)
    }

    /// Count occurrences of this pattern in `host` without materializing correspondences.
    #[pyo3(signature = (host, *, config=None))]
    fn count_substructure_matches(
        &self,
        host: &Self,
        config: Option<SubstructureSearchConfig>,
    ) -> u64 {
        let config = config.unwrap_or_default().to_rust();
        self.to_rust()
            .count_substructure_matches(host.to_rust(), config)
    }

    /// Generate an unfolded binary hashed fingerprint.
    #[pyo3(signature = (*, config))]
    fn hashed_fingerprint(&self, config: HashedFingerprintConfig) -> PyResult<HashedFeatureSet> {
        config
            .to_rust()
            .featurize(self.to_rust())
            .map(HashedFeatureSet::from_rust)
            .map_err(fingerprint_error)
    }

    /// Generate an unfolded counted hashed fingerprint.
    #[pyo3(signature = (*, config))]
    fn counted_hashed_fingerprint(
        &self,
        config: HashedFingerprintConfig,
    ) -> PyResult<CountedHashedFeatureSet> {
        config
            .to_rust()
            .featurize_counted(self.to_rust())
            .map(CountedHashedFeatureSet::from_rust)
            .map_err(fingerprint_error)
    }

    /// Generate a fixed-width pattern fingerprint.
    #[pyo3(signature = (*, config=None))]
    fn pattern_fingerprint(&self, config: Option<PatternFingerprintConfig>) -> PyResult<BitFp> {
        config
            .map_or_else(
                GraphPatternFingerprinter::new,
                PatternFingerprintConfig::to_rust,
            )
            .fingerprint(self.to_rust())
            .map(BitFp::from_rust)
            .map_err(fingerprint_error)
    }

    /// Generate exact canonical structural features.
    #[pyo3(signature = (*, config))]
    fn structural_fingerprint(
        &self,
        config: StructuralFingerprintConfig,
    ) -> PyResult<StructuralFeatureSet> {
        config
            .to_rust()
            .featurize(self.to_rust())
            .map(StructuralFeatureSet::from_rust)
            .map_err(fingerprint_error)
    }

    /// Compute rings under the supplied model and algorithms, retaining this molecule.
    fn rings(
        slf: Py<Self>,
        py: Python<'_>,
        model: RingModel,
        config: RingConfig,
    ) -> PyResult<RingViews> {
        let rings = slf
            .try_borrow(py)?
            .to_rust()
            .rings(model.to_rust(), config.to_rust())
            .into_ring_set();
        RingViews::from_rust(py, rings, slf)
    }

    /// Compute graph-symmetry data from the supplied forms, retaining this molecule.
    fn graph_symmetry(
        slf: Py<Self>,
        py: Python<'_>,
        config: GraphSymmetryConfig,
    ) -> PyResult<GraphSymmetryView> {
        let symmetry = slf
            .try_borrow(py)?
            .to_rust()
            .graph_symmetry(&config.to_rust())
            .into_graph_symmetry();
        GraphSymmetryView::from_rust(py, symmetry, slf)
    }

    /// Whether this molecule has no remapping to its mirror image.
    /// The supplied data must describe its unchanged molecular representation.
    fn is_chiral(&self, symmetry: &GraphSymmetry) -> bool {
        self.to_rust().is_chiral(symmetry.to_rust())
    }

    /// Whether a preserving remapping sends a to b; false for unavailable ids.
    fn same_proper_orbit(&self, symmetry: &GraphSymmetry, a: u32, b: u32) -> bool {
        self.to_rust()
            .same_proper_orbit(symmetry.to_rust(), GraphIrAtomId(a), GraphIrAtomId(b))
    }

    /// Whether a preserving or mirror remapping sends a to b; false for unavailable ids.
    fn same_star_orbit(&self, symmetry: &GraphSymmetry, a: u32, b: u32) -> bool {
        self.to_rust()
            .same_star_orbit(symmetry.to_rust(), GraphIrAtomId(a), GraphIrAtomId(b))
    }

    /// The proper orbit in atom-id order, empty for an unavailable id.
    fn proper_orbit_of(&self, symmetry: &GraphSymmetry, a: u32) -> Vec<u32> {
        self.to_rust()
            .proper_orbit_of(symmetry.to_rust(), GraphIrAtomId(a))
            .into_iter()
            .map(|id| id.0)
            .collect()
    }

    /// The proper-or-mirror orbit in atom-id order, empty for an unavailable id.
    fn star_orbit_of(&self, symmetry: &GraphSymmetry, a: u32) -> Vec<u32> {
        self.to_rust()
            .star_orbit_of(symmetry.to_rust(), GraphIrAtomId(a))
            .into_iter()
            .map(|id| id.0)
            .collect()
    }

    /// Classify all kinded stereo records in stereo-record id order.
    /// Kindless records are omitted. The returned list belongs to the caller.
    fn stereogenic_site_kinds(
        &self,
        symmetry: &GraphSymmetry,
    ) -> Vec<(Entity, StereogenicSiteKind)> {
        self.to_rust()
            .stereogenic_site_kinds(symmetry.to_rust())
            .into_iter()
            .map(|(entity, kind)| {
                (
                    Entity::from_rust(entity),
                    StereogenicSiteKind::from_rust(kind),
                )
            })
            .collect()
    }

    /// Whether any stored entity has an undetermined principal field or component.
    fn has_wildcards(&self) -> bool {
        self.to_rust().has_wildcards()
    }

    /// The atoms, indexed by integer position.
    #[getter]
    fn atoms(slf: Py<Self>, py: Python<'_>) -> PyResult<AtomViews> {
        AtomViews::new(slf, py)
    }

    /// The bonds, indexed by integer position.
    #[getter]
    fn bonds(slf: Py<Self>, py: Python<'_>) -> PyResult<BondViews> {
        BondViews::new(slf, py)
    }

    /// The dative bonds, indexed by integer position.
    #[getter]
    fn dative_bonds(slf: Py<Self>, py: Python<'_>) -> PyResult<DativeBondViews> {
        DativeBondViews::new(slf, py)
    }

    /// The aromatic systems, indexed by integer position.
    #[getter]
    fn aromatic_systems(slf: Py<Self>, py: Python<'_>) -> PyResult<AromaticSystemViews> {
        AromaticSystemViews::new(slf, py)
    }

    /// The multicenter bonds, indexed by integer position.
    #[getter]
    fn multicenter_bonds(slf: Py<Self>, py: Python<'_>) -> PyResult<MulticenterBondViews> {
        MulticenterBondViews::new(slf, py)
    }

    /// The noncovalent bonds, indexed by integer position.
    #[getter]
    fn noncovalent_bonds(slf: Py<Self>, py: Python<'_>) -> PyResult<NoncovalentBondViews> {
        NoncovalentBondViews::new(slf, py)
    }

    /// The stereo atoms, indexed by integer position.
    #[getter]
    fn stereo_atoms(slf: Py<Self>, py: Python<'_>) -> PyResult<StereoAtomViews> {
        StereoAtomViews::new(slf, py)
    }

    /// The stereo bonds, indexed by integer position.
    #[getter]
    fn stereo_bonds(slf: Py<Self>, py: Python<'_>) -> PyResult<StereoBondViews> {
        StereoBondViews::new(slf, py)
    }

    /// The molecule-level constraints in insertion order.
    #[getter]
    fn constraints(slf: Py<Self>, py: Python<'_>) -> PyResult<ConstraintsView> {
        ConstraintsView::new(slf, py)
    }

    fn __eq__(&self, other: &Self) -> bool {
        self.to_rust() == other.to_rust()
    }

    pub(crate) fn __repr__(&self) -> String {
        let molecule = self.to_rust();
        // Atoms and bonds always; the other entity kinds (dative bonds, aromatic systems,
        // multicenter bonds, noncovalent bonds, stereo atoms, stereo bonds) only when present,
        // so a plain covalent molecule stays uncluttered. Names match the `from_entries` kwargs.
        let mut parts = vec![
            format!("atoms={}", molecule.atoms().count()),
            format!("bonds={}", molecule.bonds().count()),
        ];
        for (name, count) in [
            ("dative_bonds", molecule.dative_bonds().count()),
            ("aromatic_systems", molecule.aromatic_systems().count()),
            ("multicenter_bonds", molecule.multicenter_bonds().count()),
            ("noncovalent_bonds", molecule.noncovalent_bonds().count()),
            ("stereo_atoms", molecule.stereo_atoms().count()),
            ("stereo_bonds", molecule.stereo_bonds().count()),
        ] {
            if count > 0 {
                parts.push(format!("{name}={count}"));
            }
        }
        format!("Molecule({})", parts.join(", "))
    }
}

impl Molecule {
    pub(crate) fn view_counter(&self) -> u64 {
        self.counter
    }

    pub(crate) fn check_access(&self, expected: u64, accessor: &'static str) -> PyResult<()> {
        if self.counter != expected {
            return Err(InvalidatedViewError::new_err(format!(
                "{accessor} was invalidated by Molecule mutation"
            )));
        }
        Ok(())
    }

    pub(crate) fn advance_counter(&mut self) {
        self.counter += 1;
    }

    /// Read access to the wrapped IR molecule.
    pub(crate) fn to_rust(&self) -> &GraphIrMolecule {
        &self.value
    }

    /// Mutable access to the wrapped IR molecule.
    pub(crate) fn to_rust_mut(&mut self) -> &mut GraphIrMolecule {
        &mut self.value
    }

    /// Wrap a Rust molecule as a Python molecule value.
    pub(crate) fn from_rust(molecule: GraphIrMolecule) -> Self {
        Self {
            value: molecule,
            counter: 0,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::iter;

    use pyo3::exceptions::{PyAttributeError, PyRuntimeError};
    use pyo3::types::{PyBytes, PyList};
    use rstest::{fixture, rstest};
    use umol_chem::element::Element as ChemElement;
    use umol_graph::fingerprint::{
        CountedFeatureSet as GraphCountedFeatureSet, FeatureSet as GraphFeatureSet,
        SubstructureFeaturizer as GraphSubstructureFeaturizer,
    };
    use umol_graph::ingest::ingest_smiles;
    use umol_graph::ops::valence::ValenceTable as GraphValenceTable;
    use umol_graph_core::{
        AutomorphismAlgorithm as GraphCoreAutomorphismAlgorithm,
        Correspondence as GraphCoreCorrespondence,
        RelevantCycleEnumerationAlgorithm as GraphCoreRelevantCycleEnumerationAlgorithm,
        SubgraphIsomorphismAlgorithm as GraphCoreSubgraphIsomorphismAlgorithm,
    };
    use umol_graph_ir::dsl::{
        AtomDsl as GraphIrAtomDsl, MoleculeMetadata as GraphIrMoleculeMetadata,
    };
    use umol_graph_ir::ir::{
        AromaticSystemForm as GraphIrAromaticSystemForm,
        AromaticSystemId as GraphIrAromaticSystemId, AtomFieldChange as GraphIrAtomFieldChange,
        AtomForm as GraphIrAtomForm, AtomHandle as GraphIrAtomHandle,
        AtomUpdate as GraphIrAtomUpdate, BondDelta as GraphIrBondDelta,
        BondForm as GraphIrBondForm, Constraint as GraphIrConstraint,
        DativeBondForm as GraphIrDativeBondForm, DativeBondId as GraphIrDativeBondId,
        Delta as GraphIrDelta, Deltas as GraphIrDeltas, Edit as GraphIrEdit, Edits as GraphIrEdits,
        Entity as GraphIrEntity, MoleculeConstraint as GraphIrMoleculeConstraint,
        MoleculeCorrespondence as GraphIrMoleculeCorrespondence,
        MulticenterBondForm as GraphIrMulticenterBondForm,
        MulticenterBondId as GraphIrMulticenterBondId,
        NoncovalentBondForm as GraphIrNoncovalentBondForm,
        NoncovalentBondId as GraphIrNoncovalentBondId,
        NoncovalentBondKind as GraphIrNoncovalentBondKind, NumForm as GraphIrNumForm,
        Reaction as GraphIrReaction,
        SubstructureMatchAlgorithm as GraphIrSubstructureMatchAlgorithm,
        SubstructureMatchConfig as GraphIrSubstructureMatchConfig,
    };
    use umol_graph_ir::mol_dsl;

    use super::*;
    use crate::atom::AtomForm as PyAtomForm;
    use crate::error::{
        ConsumedError, InvalidStructureError, MetadataError, ParseError, TransactionError,
        UnderdeterminedError,
    };
    use crate::fingerprint::config::{
        EcfpHashScheme, PatternFingerprintConfig, RefinementRounds, StructuralFingerprintConfig,
        WlHashScheme,
    };
    use crate::ring::RingConfig;

    #[fixture]
    fn ethanol() -> Molecule {
        Molecule::from_rust(ingest_smiles("CCO").unwrap())
    }

    #[fixture]
    fn ethane() -> Molecule {
        Molecule::from_rust(ingest_smiles("CC").unwrap())
    }

    #[rstest]
    fn test_molecule_new() {
        assert_eq!(Molecule::new().to_rust(), &GraphIrMolecule::new());
    }

    #[rstest]
    #[case::required(
        r#"{:atoms ["C"]}"#,
        None,
        mol_dsl!(r#"{:atoms ["C"]}"#)
    )]
    #[case::ground(
        r#"{:atoms ["C#h4#v0#d0#t0#a!#m!"]}"#,
        Some(MoleculeDefaults::concrete()),
        mol_dsl!(r#"{:atoms ["C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"]}"#)
    )]
    fn test_molecule_parse(
        #[case] text: &str,
        #[case] defaults: Option<MoleculeDefaults>,
        #[case] expected: GraphIrMolecule,
    ) {
        assert_eq!(
            Molecule::parse(text, defaults).unwrap().to_rust(),
            &expected
        );
    }

    #[rstest]
    fn test_molecule_parse_error() {
        Python::attach(|py| {
            let error = Molecule::parse("not edn", None).unwrap_err();

            assert!(error.is_instance_of::<ParseError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "EDN parse: unexpected token 'n' at byte 0"
            );
        });
    }

    #[rstest]
    fn test_molecule_parse_with_metadata() {
        let (molecule, metadata) = Molecule::parse_with_metadata(
            r#"{:atoms [[:carbon :x]] :bonds [] :atom-aliases [:x "C"]}"#,
            None,
        )
        .unwrap();
        let metadata = metadata.to_rust();

        assert_eq!(molecule.to_rust(), &mol_dsl!(r#"{:atoms ["C"]}"#));
        assert_eq!(
            metadata.keyword(GraphIrEntity::Atom(GraphIrAtomId(0))),
            Some("carbon")
        );
        assert_eq!(
            metadata.atom_alias("x"),
            Some(&GraphIrAtomDsl(GraphIrAtomForm::from_element(
                ChemElement::C
            )))
        );
    }

    #[rstest]
    fn test_molecule_parse_with_metadata_defaults() {
        let (molecule, metadata) = Molecule::parse_with_metadata(
            r#"{:atoms ["C#h4#v0#d0#t0#a!#m!"]}"#,
            Some(MoleculeDefaults::concrete()),
        )
        .unwrap();

        assert_eq!(
            molecule.to_rust(),
            &mol_dsl!(r#"{:atoms ["C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"]}"#)
        );
        assert_eq!(
            metadata,
            MoleculeMetadata::from_rust(GraphIrMoleculeMetadata::new())
        );
    }

    #[rstest]
    #[case::required(
        mol_dsl!(r#"{:atoms ["C"]}"#),
        None,
        r#"{:atoms ["C"] :bonds []}"#
    )]
    #[case::ground(
        mol_dsl!(r#"{:atoms ["C#i=#c0#h4#n0#u0#s#v0#d0#t0#a!#m!"]}"#),
        Some(MoleculeDefaults::concrete()),
        r#"{:atoms ["C#h4#v0#d0#t0#a!#m!"] :bonds []}"#
    )]
    fn test_molecule_render(
        #[case] molecule: GraphIrMolecule,
        #[case] defaults: Option<MoleculeDefaults>,
        #[case] expected: &str,
    ) {
        assert_eq!(Molecule::from_rust(molecule).render(defaults), expected);
    }

    #[rstest]
    fn test_molecule_render_with_metadata() {
        let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"]}"#));
        let mut metadata = GraphIrMoleculeMetadata::new();
        metadata
            .set_keyword(GraphIrEntity::Atom(GraphIrAtomId(0)), "carbon")
            .unwrap();
        metadata
            .add_atom_alias(
                "x",
                GraphIrAtomDsl(GraphIrAtomForm::from_element(ChemElement::C)),
            )
            .unwrap();

        assert_eq!(
            molecule
                .render_with_metadata(&MoleculeMetadata::from_rust(metadata), None)
                .unwrap(),
            r#"{:atom-aliases [:x "C"] :atoms [[:carbon :x]] :bonds []}"#
        );
    }

    #[rstest]
    fn test_molecule_render_with_metadata_error() {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"]}"#));
            let mut metadata = GraphIrMoleculeMetadata::new();
            metadata
                .set_keyword(GraphIrEntity::Atom(GraphIrAtomId(1)), "outside")
                .unwrap();

            let error = molecule
                .render_with_metadata(&MoleculeMetadata::from_rust(metadata), None)
                .unwrap_err();

            assert!(error.is_instance_of::<MetadataError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "metadata entity is out of range: atom 1"
            );
        });
    }

    #[rstest]
    fn test_molecule_str() {
        let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C" "O"] :bonds [[0 1 "1"]]}"#));

        assert_eq!(molecule.__str__(), molecule.render(None));
    }

    #[rstest]
    fn test_molecule_from_entries() {
        Python::attach(|py| {
            let atoms = vec![
                Py::new(
                    py,
                    PyAtomForm::from_rust(GraphIrAtomForm::from_element(ChemElement::C)),
                )
                .unwrap(),
                Py::new(
                    py,
                    PyAtomForm::from_rust(GraphIrAtomForm::from_element(ChemElement::B)),
                )
                .unwrap(),
                Py::new(
                    py,
                    PyAtomForm::from_rust(GraphIrAtomForm::from_element(ChemElement::N)),
                )
                .unwrap(),
            ];
            let bonds = vec![(
                0,
                1,
                Py::new(py, BondForm::from_rust(GraphIrBondForm::from_order(1))).unwrap(),
            )];
            let dative = vec![(
                vec![2],
                1,
                Py::new(
                    py,
                    DativeBondForm::from_rust(GraphIrDativeBondForm::from_order(1)),
                )
                .unwrap(),
            )];
            let aromatic = vec![(
                vec![0, 1, 2],
                Py::new(
                    py,
                    AromaticSystemForm::from_rust(GraphIrAromaticSystemForm::from_electrons(vec![
                        1, 1, 1,
                    ])),
                )
                .unwrap(),
            )];
            let multicenter = vec![(
                vec![0, 1, 2],
                Py::new(
                    py,
                    MulticenterBondForm::from_rust(GraphIrMulticenterBondForm::from_electrons(
                        vec![1, 1, 1],
                    )),
                )
                .unwrap(),
            )];
            let noncovalent = vec![(
                [0, 2],
                Py::new(
                    py,
                    NoncovalentBondForm::from_rust(GraphIrNoncovalentBondForm::from_kind(
                        GraphIrNoncovalentBondKind::HydrogenBond,
                    )),
                )
                .unwrap(),
            )];
            let constraint = GraphIrConstraint::Molecule(GraphIrMoleculeConstraint::Connected);
            let constraints = vec![Constraint::from_rust(py, &constraint).unwrap()];
            let molecule = Molecule::from_entries(
                py,
                atoms,
                bonds,
                dative,
                aromatic,
                multicenter,
                noncovalent,
                Vec::new(),
                Vec::new(),
                constraints,
            )
            .unwrap();
            assert_eq!(molecule.to_rust().atoms().count(), 3);
            assert_eq!(molecule.to_rust().bonds().count(), 1);
            let dative_bonds = molecule.to_rust().dative_bonds();
            assert_eq!(dative_bonds.count(), 1);
            let dative_view = dative_bonds.get(GraphIrDativeBondId(0)).unwrap();
            assert_eq!(dative_view.acceptor_id(), GraphIrAtomId(1));
            assert_eq!(
                dative_view.donor_ids().collect::<Vec<_>>(),
                vec![GraphIrAtomId(2)]
            );
            let aromatic_systems = molecule.to_rust().aromatic_systems();
            assert_eq!(aromatic_systems.count(), 1);
            let aromatic_view = aromatic_systems.get(GraphIrAromaticSystemId(0)).unwrap();
            assert_eq!(
                aromatic_view.atom_ids().collect::<Vec<_>>(),
                vec![GraphIrAtomId(0), GraphIrAtomId(1), GraphIrAtomId(2)]
            );
            let multicenter_bonds = molecule.to_rust().multicenter_bonds();
            assert_eq!(multicenter_bonds.count(), 1);
            let multicenter_view = multicenter_bonds.get(GraphIrMulticenterBondId(0)).unwrap();
            assert_eq!(
                multicenter_view.atom_ids().collect::<Vec<_>>(),
                vec![GraphIrAtomId(0), GraphIrAtomId(1), GraphIrAtomId(2)]
            );
            let noncovalent_bonds = molecule.to_rust().noncovalent_bonds();
            assert_eq!(noncovalent_bonds.count(), 1);
            let noncovalent_view = noncovalent_bonds.get(GraphIrNoncovalentBondId(0)).unwrap();
            assert_eq!(
                noncovalent_view.atom_ids(),
                [GraphIrAtomId(0), GraphIrAtomId(2)]
            );
            assert_eq!(molecule.to_rust().constraints().as_slice(), &[constraint]);
        });
    }

    #[rstest]
    #[case::defaults(None, None, None)]
    #[case::explicit(
        Some(SmilesIoConfig::from_rust(&IoSmilesIoConfig::opensmiles())),
        Some(ChemistryModel::from_rust(GraphChemistryModel {
            valence: GraphValenceModel::smiles(),
            ..GraphChemistryModel::default()
        })),
        Some(ResolveConfig::from_rust(GraphResolveConfig::default())),
    )]
    fn test_molecule_from_smiles(
        #[case] io_config: Option<SmilesIoConfig>,
        #[case] chemistry_model: Option<ChemistryModel>,
        #[case] resolve_config: Option<ResolveConfig>,
    ) {
        Python::attach(|py| {
            let chemistry_model = chemistry_model.map(|model| Py::new(py, model).unwrap());
            assert_eq!(
                Molecule::from_smiles(
                    "C",
                    true,
                    io_config,
                    chemistry_model.as_ref().map(|model| model.borrow(py)),
                    resolve_config,
                )
                .unwrap()
                .to_rust(),
                &mol_dsl!(r#"{:atoms ["C#i=#c0#h4#n0#u0#s"]}"#)
            );
        });
    }

    #[rstest]
    #[case::syntax(" C", "ParseError", "Leading whitespace")]
    #[case::incomplete_stereo(
        "C[S@]C",
        "ContradictionError",
        "stereo inconsistency: stereo atom StereoAtomId(0) cannot be realized"
    )]
    #[case::underdetermined("*", "UnderdeterminedError", "resolution underdetermined")]
    fn test_molecule_from_smiles_error(
        #[case] source: &str,
        #[case] expected_type: &str,
        #[case] expected_message: &str,
    ) {
        Python::attach(|py| {
            let error = Molecule::from_smiles(source, true, None, None, None).unwrap_err();
            assert_eq!(error.get_type(py).name().unwrap(), expected_type);
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                expected_message
            );
        });
    }

    #[rstest]
    fn test_molecule_copy() {
        let initial = mol_dsl!(r#"{:atoms ["C"]}"#);
        let mut molecule = Molecule::from_rust(initial.clone());
        molecule.advance_counter();
        let mut copied = molecule.copy();
        assert_eq!(copied.view_counter(), 0);
        assert!(molecule.__eq__(&copied));
        copied
            .to_rust_mut()
            .atom_mut(GraphIrAtomId(0))
            .attributes_mut()
            .charge = GraphIrNumForm::Lit(1);
        assert_eq!(molecule.to_rust(), &initial);
        assert_eq!(copied.to_rust(), &mol_dsl!(r#"{:atoms ["C#c+"]}"#));
    }

    #[rstest]
    fn test_molecule_edit() {
        Python::attach(|py| {
            let expected = mol_dsl!(r#"{:atoms ["N#h3"]}"#);
            let mut molecule = Molecule::from_rust(expected.clone());
            molecule.advance_counter();
            let editor = Py::new(py, molecule.edit()).unwrap();
            let published = editor
                .bind(py)
                .call_method0("finish")
                .unwrap()
                .extract::<Py<Molecule>>()
                .unwrap();

            assert_eq!(published.bind(py).borrow().to_rust(), &expected);
            assert_eq!(molecule.to_rust(), &expected);
            assert_eq!(molecule.view_counter(), 1);
        });
    }

    #[rstest]
    #[case::plain(false)]
    #[case::tracked(true)]
    fn test_molecule_apply(#[case] tracked: bool) {
        let initial = mol_dsl!(r#"{:atoms ["N#h3"]}"#);
        let mut rust_edits = GraphIrEdits::new();
        rust_edits.update_atom(
            GraphIrAtomHandle::Id(GraphIrAtomId(0)),
            initial.atom(GraphIrAtomId(0)).attributes(),
            &GraphIrAtomUpdate {
                implicit_hydrogens: Some(GraphIrNumForm::Lit(2)),
                ..Default::default()
            },
        );
        let methyl = rust_edits
            .add_atom(GraphIrAtomForm::from_element(ChemElement::C).with_implicit_hydrogens(3_i64));
        rust_edits.add_bond(
            GraphIrAtomHandle::Id(GraphIrAtomId(0)),
            methyl,
            GraphIrBondForm::from_order(1),
        );
        let mut molecule = Molecule::from_rust(initial.clone());
        molecule.advance_counter();

        Python::attach(|py| {
            let edits = Py::new(py, Edits::from_rust(rust_edits)).unwrap();

            let result = if tracked {
                molecule.tracked_apply(py, edits).unwrap().0
            } else {
                molecule.apply(py, edits).unwrap()
            };

            assert_eq!(
                result.to_rust(),
                &mol_dsl!(r#"{:atoms ["N#h2" "C#h3"] :bonds [[0 1 "1"]]}"#)
            );
            assert_eq!(molecule.to_rust(), &initial);
            assert_eq!(molecule.view_counter(), 1);
        });
    }

    #[rstest]
    #[case::plain(false)]
    #[case::tracked(true)]
    fn test_molecule_apply_error(#[case] tracked: bool) {
        let initial = mol_dsl!(r#"{:atoms ["C"]}"#);
        let mut molecule = Molecule::from_rust(initial.clone());
        molecule.advance_counter();
        let mut rust_edits = GraphIrEdits::new();
        rust_edits.add_atom(GraphIrAtomForm::from_element(ChemElement::N));
        rust_edits.push(GraphIrEdit::ModifyAtomField {
            id: GraphIrAtomHandle::Id(GraphIrAtomId(7)),
            change: GraphIrAtomFieldChange::Charge {
                old: GraphIrNumForm::Lit(0),
                new: GraphIrNumForm::Lit(1),
            },
        });

        Python::attach(|py| {
            let edits = Py::new(py, Edits::from_rust(rust_edits)).unwrap();

            let error = if tracked {
                molecule.tracked_apply(py, edits).unwrap_err()
            } else {
                molecule.apply(py, edits).unwrap_err()
            };

            assert!(error.is_instance_of::<TransactionError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "atom handle 7 is out of range for 1 entries"
            );
            assert_eq!(molecule.to_rust(), &initial);
            assert_eq!(molecule.view_counter(), 1);
        });
    }

    #[rstest]
    #[case::plain(false)]
    #[case::tracked(true)]
    fn test_molecule_apply_publication_error(#[case] tracked: bool) {
        let initial = mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#);
        let mut molecule = Molecule::from_rust(initial.clone());
        molecule.advance_counter();
        let mut rust_edits = GraphIrEdits::new();
        rust_edits.add_bond(
            GraphIrAtomHandle::Id(GraphIrAtomId(0)),
            GraphIrAtomHandle::Id(GraphIrAtomId(1)),
            GraphIrBondForm::from_order(1),
        );

        Python::attach(|py| {
            let edits = Py::new(py, Edits::from_rust(rust_edits)).unwrap();

            let error = if tracked {
                molecule.tracked_apply(py, edits).unwrap_err()
            } else {
                molecule.apply(py, edits).unwrap_err()
            };

            assert!(error.is_instance_of::<InvalidStructureError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "bond: parallel bonds on atoms [AtomId(0), AtomId(1)]"
            );
            assert_eq!(molecule.to_rust(), &initial);
            assert_eq!(molecule.view_counter(), 1);
        });
    }

    #[rstest]
    #[case::plain(false)]
    #[case::tracked(true)]
    fn test_molecule_apply_borrowed_edits(#[case] tracked: bool) {
        Python::attach(|py| {
            let initial = mol_dsl!(r#"{:atoms ["C"]}"#);
            let mut molecule = Molecule::from_rust(initial.clone());
            molecule.advance_counter();
            let edits = Py::new(py, Edits::from_rust(GraphIrEdits::new())).unwrap();
            let borrowed = edits.borrow(py);
            let error = if tracked {
                molecule.tracked_apply(py, edits.clone_ref(py)).unwrap_err()
            } else {
                molecule.apply(py, edits.clone_ref(py)).unwrap_err()
            };
            assert!(error.is_instance_of::<PyRuntimeError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "Already borrowed"
            );
            assert_eq!(borrowed.to_rust().unwrap(), &GraphIrEdits::new());
            assert_eq!(molecule.to_rust(), &initial);
            assert_eq!(molecule.view_counter(), 1);
        });
    }

    #[rstest]
    #[case::untracked(false)]
    #[case::tracked(true)]
    fn test_molecule_transact_borrow_error(
        #[case] tracked: bool,
        #[values(RollbackMethod::Clone, RollbackMethod::Journal)] rollback_method: RollbackMethod,
    ) {
        Python::attach(|py| {
            let initial = mol_dsl!(r#"{:atoms ["C"]}"#);
            let molecule = Py::new(py, Molecule::from_rust(initial.clone())).unwrap();
            let edits = Py::new(py, Edits::from_rust(GraphIrEdits::new())).unwrap();
            let borrowed = molecule.borrow(py);
            let batches = PyList::new(py, [edits.clone_ref(py)]).unwrap();

            let result = if tracked {
                Molecule::tracked_transact(
                    molecule.clone_ref(py),
                    py,
                    batches.as_any(),
                    rollback_method,
                )
                .map(drop)
            } else {
                Molecule::transact(
                    molecule.clone_ref(py),
                    py,
                    batches.as_any(),
                    rollback_method,
                )
            };

            let error = result.unwrap_err();
            assert!(error.is_instance_of::<PyRuntimeError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "Already borrowed"
            );
            assert_eq!(borrowed.to_rust(), &initial);
            assert_eq!(borrowed.view_counter(), 0);
            assert!(edits
                .borrow(py)
                .to_rust()
                .unwrap_err()
                .is_instance_of::<ConsumedError>(py));
        });
    }

    #[rstest]
    #[case::untracked(false)]
    #[case::tracked(true)]
    fn test_molecule_transact_batch_borrow_error(
        #[case] tracked: bool,
        #[values(RollbackMethod::Clone, RollbackMethod::Journal)] rollback_method: RollbackMethod,
    ) {
        Python::attach(|py| {
            let initial = mol_dsl!(r#"{:atoms ["C"]}"#);
            let molecule = Py::new(py, Molecule::from_rust(initial.clone())).unwrap();
            let first = Py::new(py, Edits::from_rust(GraphIrEdits::new())).unwrap();
            let second = Py::new(py, Edits::from_rust(GraphIrEdits::new())).unwrap();
            let third = Py::new(py, Edits::from_rust(GraphIrEdits::new())).unwrap();
            let borrowed = second.borrow(py);
            let batches = PyList::new(
                py,
                [
                    first.clone_ref(py),
                    second.clone_ref(py),
                    third.clone_ref(py),
                ],
            )
            .unwrap();

            let result = if tracked {
                Molecule::tracked_transact(
                    molecule.clone_ref(py),
                    py,
                    batches.as_any(),
                    rollback_method,
                )
                .map(drop)
            } else {
                Molecule::transact(
                    molecule.clone_ref(py),
                    py,
                    batches.as_any(),
                    rollback_method,
                )
            };

            let error = result.unwrap_err();
            assert!(error.is_instance_of::<PyRuntimeError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "Already borrowed"
            );
            assert_eq!(molecule.borrow(py).to_rust(), &initial);
            assert_eq!(molecule.borrow(py).view_counter(), 0);
            assert!(first
                .borrow(py)
                .to_rust()
                .unwrap_err()
                .is_instance_of::<ConsumedError>(py));
            assert_eq!(borrowed.to_rust().unwrap(), &GraphIrEdits::new());
            assert_eq!(third.borrow(py).to_rust().unwrap(), &GraphIrEdits::new());
        });
    }

    #[rstest]
    fn test_molecule_substructure_matches() {
        let pattern = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#));
        let host = Molecule::from_rust(mol_dsl!(
            r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#
        ));
        let pattern_before = pattern.to_rust().clone();
        let host_before = host.to_rust().clone();
        let expected = vec![
            MoleculeCorrespondence::from_rust(
                GraphIrMoleculeCorrespondence::induce(
                    pattern.to_rust(),
                    host.to_rust(),
                    GraphCoreCorrespondence::new(
                        vec![
                            (GraphIrAtomId(0), GraphIrAtomId(0)),
                            (GraphIrAtomId(1), GraphIrAtomId(1)),
                        ],
                        2,
                        3,
                    )
                    .expect("correspondence producer preserves partial-bijection invariants"),
                )
                .expect("the atom correspondence describes the molecule pair"),
            ),
            MoleculeCorrespondence::from_rust(
                GraphIrMoleculeCorrespondence::induce(
                    pattern.to_rust(),
                    host.to_rust(),
                    GraphCoreCorrespondence::new(
                        vec![
                            (GraphIrAtomId(0), GraphIrAtomId(1)),
                            (GraphIrAtomId(1), GraphIrAtomId(0)),
                        ],
                        2,
                        3,
                    )
                    .expect("correspondence producer preserves partial-bijection invariants"),
                )
                .expect("the atom correspondence describes the molecule pair"),
            ),
        ];

        assert_eq!(pattern.substructure_matches(&host, None), expected);
        assert_eq!(pattern.to_rust(), &pattern_before);
        assert_eq!(host.to_rust(), &host_before);
    }

    #[rstest]
    fn test_molecule_substructure_matches_overlay() {
        let pattern = Molecule::from_rust(mol_dsl!(
            r#"{
                :atoms ["N" "B"]
                :bonds []
                :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]
            }"#
        ));
        let host = Molecule::from_rust(mol_dsl!(
            r#"{
                :atoms ["N" "B" "C"]
                :bonds []
                :dative-bonds [{:donors [0] :acceptor 1 :attrs "1"}]
            }"#
        ));
        let expected = vec![MoleculeCorrespondence::from_rust(
            GraphIrMoleculeCorrespondence::induce(
                pattern.to_rust(),
                host.to_rust(),
                GraphCoreCorrespondence::new(
                    vec![
                        (GraphIrAtomId(0), GraphIrAtomId(0)),
                        (GraphIrAtomId(1), GraphIrAtomId(1)),
                    ],
                    2,
                    3,
                )
                .expect("correspondence producer preserves partial-bijection invariants"),
            )
            .expect("the atom correspondence describes the molecule pair"),
        )];
        let config = SubstructureSearchConfig::from_rust(GraphIrSubstructureMatchConfig {
            match_algorithm: GraphIrSubstructureMatchAlgorithm::Incidence,
            subgraph_isomorphism_algorithm: GraphCoreSubgraphIsomorphismAlgorithm::Glasgow,
            relevant_cycle_algorithm: GraphCoreRelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: GraphCoreAutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        });

        assert_eq!(pattern.substructure_matches(&host, Some(config)), expected);
    }

    #[rstest]
    fn test_molecule_substructure_matches_empty() {
        let pattern = Molecule::from_rust(mol_dsl!(r#"{:atoms ["O"] :bonds []}"#));
        let host = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#));
        let config = SubstructureSearchConfig::from_rust(GraphIrSubstructureMatchConfig {
            match_algorithm: GraphIrSubstructureMatchAlgorithm::GraphAndOverlays,
            subgraph_isomorphism_algorithm: GraphCoreSubgraphIsomorphismAlgorithm::BitsetRi,
            relevant_cycle_algorithm: GraphCoreRelevantCycleEnumerationAlgorithm::Vismara,
            automorphism_algorithm: GraphCoreAutomorphismAlgorithm::TrailIr,
            reduce_pattern_symmetry: false,
            reduce_host_symmetry: false,
        });

        assert_eq!(
            pattern.substructure_matches(&host, Some(config)),
            Vec::new()
        );
    }

    #[rstest]
    #[case::morgan_default(
        HashedFingerprintConfig::Morgan {
            radius: 2,
            ring_config: RingConfig::default(),
        },
        &[
            864662311,
            1535166686,
            2245384272,
            2246728737,
            3542456614,
            4018048386,
        ]
    )]
    #[case::morgan_explicit(
        HashedFingerprintConfig::Morgan {
            radius: 0,
            ring_config: RingConfig::default(),
        },
        &[864662311, 2245384272, 2246728737]
    )]
    #[case::ecfp_default(
        HashedFingerprintConfig::Ecfp {
            radius: 2,
            hashing_scheme: EcfpHashScheme::Xxh3Width64V1(),
            ring_config: RingConfig::default(),
        },
        &[
            63839236075656913,
            1189585227353469813,
            3822471596818936039,
            13652293261850732425,
            15001976065402722634,
            16149328945726899460,
        ]
    )]
    #[case::ecfp_explicit(
        HashedFingerprintConfig::Ecfp {
            radius: 0,
            hashing_scheme: EcfpHashScheme::Xxh3Width64V1(),
            ring_config: RingConfig::default(),
        },
        &[
            1189585227353469813,
            3822471596818936039,
            16149328945726899460,
        ]
    )]
    #[case::wl_default_scheme(
        HashedFingerprintConfig::Wl {
            rounds: RefinementRounds::Fixed { rounds: 3 },
            hashing_scheme: WlHashScheme::Xxh3SortedWidth64V1(),
        },
        &[
            2520347590860685079,
            3352603313223549703,
            4152249898001161146,
            5715207763479934940,
            5807737097854608645,
            7542810387455301591,
            11457795998246593156,
            11986000156817227245,
            12895020514073294021,
            13932567567828606490,
            17305796300852423160,
            17417400371411086222,
        ]
    )]
    #[case::wl_explicit_rounds(
        HashedFingerprintConfig::Wl {
            rounds: RefinementRounds::Fixed { rounds: 1 },
            hashing_scheme: WlHashScheme::Xxh3SortedWidth64V1(),
        },
        &[
            5715207763479934940,
            5807737097854608645,
            7542810387455301591,
            11457795998246593156,
            12895020514073294021,
            17417400371411086222,
        ]
    )]
    fn test_molecule_hashed_fingerprint(
        ethanol: Molecule,
        #[case] config: HashedFingerprintConfig,
        #[case] expected_ids: &[u64],
    ) {
        let fingerprint = ethanol.hashed_fingerprint(config).unwrap();
        assert_eq!(
            fingerprint,
            HashedFeatureSet::from_rust(GraphFeatureSet::from_features(
                expected_ids.iter().copied()
            ))
        );

        Python::attach(|py| {
            let fingerprint = Py::new(py, fingerprint).unwrap();
            let fingerprint = fingerprint.bind(py).as_any();

            assert!(fingerprint
                .getattr("ids")
                .unwrap()
                .call_method1("append", (9u64,))
                .unwrap_err()
                .is_instance_of::<PyAttributeError>(py));
            assert_eq!(
                fingerprint
                    .getattr("ids")
                    .unwrap()
                    .extract::<Vec<u64>>()
                    .unwrap(),
                expected_ids
            );
        });
    }

    #[rstest]
    #[case::morgan(HashedFingerprintConfig::Morgan {
        radius: 2,
        ring_config: RingConfig::default(),
    })]
    #[case::ecfp(HashedFingerprintConfig::Ecfp {
        radius: 2,
        hashing_scheme: EcfpHashScheme::Xxh3Width64V1(),
        ring_config: RingConfig::default(),
    })]
    #[case::wl(HashedFingerprintConfig::Wl {
        rounds: RefinementRounds::Fixed { rounds: 3 },
        hashing_scheme: WlHashScheme::Xxh3SortedWidth64V1(),
    })]
    fn test_molecule_hashed_fingerprint_error(#[case] config: HashedFingerprintConfig) {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#));
            let error = molecule.hashed_fingerprint(config).unwrap_err();
            assert!(error.is_instance_of::<UnderdeterminedError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "fingerprint requires a determined molecule"
            );
        });
    }

    #[rstest]
    #[case::morgan(
        HashedFingerprintConfig::Morgan {
            radius: 2,
            ring_config: RingConfig::default(),
        },
        &[(2246728737, 2), (3545175291, 1)]
    )]
    #[case::ecfp(
        HashedFingerprintConfig::Ecfp {
            radius: 2,
            hashing_scheme: EcfpHashScheme::Xxh3Width64V1(),
            ring_config: RingConfig::default(),
        },
        &[(5513743581508886362, 1), (16149328945726899460, 2)]
    )]
    #[case::wl(
        HashedFingerprintConfig::Wl {
            rounds: RefinementRounds::Fixed { rounds: 3 },
            hashing_scheme: WlHashScheme::Xxh3SortedWidth64V1(),
        },
        &[
            (2659163409134283895, 2),
            (7542810387455301591, 2),
            (9541344068636876323, 2),
            (12512207080905326651, 2),
        ]
    )]
    fn test_molecule_counted_hashed_fingerprint(
        ethane: Molecule,
        #[case] config: HashedFingerprintConfig,
        #[case] expected_entries: &[(u64, u32)],
    ) {
        let fingerprint = ethane.counted_hashed_fingerprint(config).unwrap();
        assert_eq!(
            fingerprint,
            CountedHashedFeatureSet::from_rust(GraphCountedFeatureSet::from_counts(
                expected_entries.iter().copied()
            ))
        );

        Python::attach(|py| {
            let fingerprint = Py::new(py, fingerprint).unwrap();
            let fingerprint = fingerprint.bind(py).as_any();

            assert!(fingerprint
                .getattr("entries")
                .unwrap()
                .call_method1("append", ((9u64, 3u32),))
                .unwrap_err()
                .is_instance_of::<PyAttributeError>(py));
            assert_eq!(
                fingerprint
                    .getattr("entries")
                    .unwrap()
                    .extract::<Vec<(u64, u32)>>()
                    .unwrap(),
                expected_entries
            );
        });
    }

    #[rstest]
    #[case::morgan(HashedFingerprintConfig::Morgan {
        radius: 2,
        ring_config: RingConfig::default(),
    })]
    #[case::ecfp(HashedFingerprintConfig::Ecfp {
        radius: 2,
        hashing_scheme: EcfpHashScheme::Xxh3Width64V1(),
        ring_config: RingConfig::default(),
    })]
    #[case::wl(HashedFingerprintConfig::Wl {
        rounds: RefinementRounds::Fixed { rounds: 3 },
        hashing_scheme: WlHashScheme::Xxh3SortedWidth64V1(),
    })]
    fn test_molecule_counted_hashed_fingerprint_error(#[case] config: HashedFingerprintConfig) {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#));
            let error = molecule.counted_hashed_fingerprint(config).unwrap_err();
            assert!(error.is_instance_of::<UnderdeterminedError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "fingerprint requires a determined molecule"
            );
        });
    }

    #[rstest]
    #[case::omitted(
        None,
        2048,
        &[54, 173, 217, 429, 622, 759, 778, 874, 946, 967, 1022, 1033, 1061, 1236, 1289, 1295]
    )]
    #[case::default(
        Some(PatternFingerprintConfig::from_rust(GraphPatternFingerprinter {
            width: 2048,
            ..GraphPatternFingerprinter::new()
        })),
        2048,
        &[54, 173, 217, 429, 622, 759, 778, 874, 946, 967, 1022, 1033, 1061, 1236, 1289, 1295]
    )]
    #[case::custom(
        Some(PatternFingerprintConfig::from_rust(GraphPatternFingerprinter {
            width: 64,
            ..GraphPatternFingerprinter::new()
        })),
        64,
        &[7, 9, 10, 15, 20, 25, 37, 42, 45, 46, 50, 54, 55, 62]
    )]
    fn test_molecule_pattern_fingerprint(
        ethanol: Molecule,
        #[case] config: Option<PatternFingerprintConfig>,
        #[case] width: usize,
        #[case] expected_bits: &[u64],
    ) {
        let fingerprint = ethanol.pattern_fingerprint(config).unwrap();
        let expected = GraphFeatureSet::from_features(expected_bits.iter().copied())
            .fold(width)
            .unwrap();
        assert_eq!(fingerprint, BitFp::from_rust(expected));
    }

    #[rstest]
    #[case::omitted(None)]
    #[case::default(Some(PatternFingerprintConfig::from_rust(GraphPatternFingerprinter {
        width: 2048,
        ..GraphPatternFingerprinter::new()
    })))]
    #[case::custom(Some(PatternFingerprintConfig::from_rust(GraphPatternFingerprinter {
        width: 64,
        ..GraphPatternFingerprinter::new()
    })))]
    fn test_molecule_pattern_fingerprint_error(#[case] config: Option<PatternFingerprintConfig>) {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#));
            let error = molecule.pattern_fingerprint(config).unwrap_err();
            assert!(error.is_instance_of::<UnderdeterminedError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "fingerprint requires a determined molecule"
            );
        });
    }

    #[rstest]
    #[case::atoms(
        StructuralFingerprintConfig::from_rust(GraphSubstructureFeaturizer::new(0)),
        vec![
            vec![1, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0],
            vec![1, 0, 0, 0, 4, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0],
        ]
    )]
    #[case::bounded(
        StructuralFingerprintConfig::from_rust(GraphSubstructureFeaturizer::new(2)),
        vec![
            vec![1, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 0, 0, 0, 0],
            vec![1, 0, 0, 0, 4, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0],
            vec![
                2, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
                1, 0, 0, 0, 2, 0, 0, 0, 1, 0,
            ],
            vec![
                2, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 4, 0, 0, 0, 8, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
                1, 0, 0, 0, 2, 0, 0, 0, 1, 0,
            ],
            vec![
                3, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0, 4, 0, 0, 0, 8, 0, 0, 0,
                2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 1, 0, 1, 0, 0, 0, 2, 0, 0, 0, 2, 0,
                0, 0, 1, 0,
            ],
        ]
    )]
    fn test_molecule_structural_fingerprint(
        ethanol: Molecule,
        #[case] config: StructuralFingerprintConfig,
        #[case] expected_keys: Vec<Vec<u8>>,
    ) {
        let fingerprint = ethanol.structural_fingerprint(config).unwrap();
        assert_eq!(
            fingerprint,
            StructuralFeatureSet::from_rust(GraphFeatureSet::from_features(
                expected_keys.iter().cloned()
            ))
        );

        Python::attach(|py| {
            let fingerprint = Py::new(py, fingerprint).unwrap();
            let fingerprint = fingerprint.bind(py).as_any();

            assert!(fingerprint
                .getattr("keys")
                .unwrap()
                .call_method1("append", (PyBytes::new(py, b"detached"),))
                .unwrap_err()
                .is_instance_of::<PyAttributeError>(py));
            assert_eq!(
                fingerprint
                    .getattr("keys")
                    .unwrap()
                    .extract::<Vec<Vec<u8>>>()
                    .unwrap(),
                expected_keys
            );
        });
    }

    #[rstest]
    #[case::bounded(StructuralFingerprintConfig::from_rust(GraphSubstructureFeaturizer::new(2)))]
    fn test_molecule_structural_fingerprint_error(#[case] config: StructuralFingerprintConfig) {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"] :bonds []}"#));
            let error = molecule.structural_fingerprint(config).unwrap_err();
            assert!(error.is_instance_of::<UnderdeterminedError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "fingerprint requires a determined molecule"
            );
        });
    }

    #[rstest]
    #[case(vec![], 0)]
    #[case(vec![ChemElement::C], 1)]
    #[case(vec![ChemElement::C, ChemElement::O], 2)]
    fn test_molecule_atoms(#[case] elements: Vec<ChemElement>, #[case] expected: usize) {
        let atoms = elements
            .into_iter()
            .map(GraphIrAtomForm::from_element)
            .collect();
        let molecule = Molecule::from_rust(GraphIrMolecule::from_entries(GraphIrMoleculeEntries {
            atoms,
            ..Default::default()
        }));
        assert_eq!(molecule.to_rust().atoms().count(), expected);
    }

    #[rstest]
    fn test_molecule_constraints() {
        Python::attach(|py| {
            let molecule = Py::new(py, Molecule::new()).unwrap();
            let view = Molecule::constraints(molecule, py).unwrap();
            assert_eq!(
                view.read(py, |constraints| Ok(constraints.to_vec()))
                    .unwrap(),
                Vec::new()
            );
        });
    }

    #[rstest]
    fn test_molecule_eq() {
        assert!(Molecule::new().__eq__(&Molecule::new()));
        let carbon = Molecule::from_rust(GraphIrMolecule::from_entries(GraphIrMoleculeEntries {
            atoms: vec![GraphIrAtomForm::from_element(ChemElement::C)],
            ..Default::default()
        }));
        assert!(!Molecule::new().__eq__(&carbon));
    }

    #[rstest]
    #[case::empty(Molecule::new(), "Molecule(atoms=0, bonds=0)")]
    #[case::noncovalent(
        Molecule::from_rust(GraphIrMolecule::from_entries(GraphIrMoleculeEntries {
            atoms: vec![
                GraphIrAtomForm::from_element(ChemElement::O),
                GraphIrAtomForm::from_element(ChemElement::O),
            ],
            noncovalent: vec![([GraphIrAtomId(0), GraphIrAtomId(1)],
                GraphIrNoncovalentBondForm::from_kind(GraphIrNoncovalentBondKind::HydrogenBond),
            )],
            ..Default::default()
        })),
        "Molecule(atoms=2, bonds=0, noncovalent_bonds=1)"
    )]
    fn test_molecule_repr(#[case] molecule: Molecule, #[case] expected: &str) {
        assert_eq!(molecule.__repr__(), expected);
    }

    #[rstest]
    fn test_molecule_resolve_with_report() {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C#c0"]}"#));
            let model = ChemistryModel::from_rust(GraphChemistryModel {
                valence: GraphValenceModel::smiles(),
                ..GraphChemistryModel::default()
            });

            let model = Py::new(py, model).unwrap();
            let (solution, report) = molecule
                .resolve_with_report(
                    py,
                    Some(model.borrow(py)),
                    Some(ResolveConfig::from_rust(GraphResolveConfig {
                        isotope: GraphIsotopePolicy::Natural,
                        ..Default::default()
                    })),
                )
                .unwrap();

            let Solution::Determined {
                molecule: Some(resolved),
            } = solution
            else {
                panic!("expected Determined");
            };
            assert_eq!(
                resolved.borrow(py).to_rust(),
                &mol_dsl!(r#"{:atoms ["C#i=#c0#h4#n0#u0#s"]}"#)
            );
            assert_eq!(report.unwrap().tie_breaks().0, vec![0]);
            assert_eq!(molecule.to_rust(), &mol_dsl!(r#"{:atoms ["C#c0"]}"#));
        });
    }

    #[rstest]
    fn test_molecule_resolve_with_report_underdetermined() {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C#c0"]}"#));
            let model = ChemistryModel::from_rust(GraphChemistryModel {
                valence: GraphValenceModel::counts(Cow::Borrowed(
                    GraphValenceTable::default_table(),
                )),
                ..GraphChemistryModel::default()
            });

            let model = Py::new(py, model).unwrap();
            let (solution, report) = molecule
                .resolve_with_report(py, Some(model.borrow(py)), None)
                .unwrap();

            let Solution::Underdetermined {} = solution else {
                panic!("expected Underdetermined");
            };
            assert_eq!(
                report
                    .unwrap()
                    .unresolved()
                    .get(0)
                    .unwrap()
                    .iter()
                    .map(|form| form.to_rust().to_string())
                    .collect::<Vec<_>>(),
                vec![
                    "C#c0#h0#n2#u0#s#v0#a!",
                    "C#c0#h#n#u#s2#v0#a!",
                    "C#c0#h2#n#u0#s#v0#a!",
                    "C#c0#h3#n0#u#s2#v0#a!",
                    "C#c0#h4#n0#u0#s#v0#a!",
                ]
            );
            assert_eq!(molecule.to_rust(), &mol_dsl!(r#"{:atoms ["C#c0"]}"#));
        });
    }

    #[rstest]
    fn test_molecule_resolve_with_report_contradiction() {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C#c0#h5"]}"#));
            let model = ChemistryModel::from_rust(GraphChemistryModel {
                valence: GraphValenceModel::smiles(),
                ..GraphChemistryModel::default()
            });

            let model = Py::new(py, model).unwrap();
            let (solution, report) = molecule
                .resolve_with_report(py, Some(model.borrow(py)), None)
                .unwrap();

            let Solution::Contradictory { contradiction } = solution else {
                panic!("expected Contradictory");
            };
            assert_eq!(contradiction.__str__(), "no matching valence state");
            assert_eq!(report, None);
            assert_eq!(molecule.to_rust(), &mol_dsl!(r#"{:atoms ["C#c0#h5"]}"#));
        });
    }

    #[rstest]
    fn test_molecule_resolve_with_report_default_model() {
        Python::attach(|py| {
            let molecule = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C"]}"#));

            let (solution, report) = molecule.resolve_with_report(py, None, None).unwrap();

            let Solution::Underdetermined {} = solution else {
                panic!("expected Underdetermined under the default model");
            };
            assert_eq!(
                report
                    .unwrap()
                    .unresolved()
                    .get(0)
                    .unwrap()
                    .iter()
                    .map(|form| form.to_rust().to_string())
                    .collect::<Vec<_>>(),
                vec![
                    "C#c0#h4#n0#u0#s#v0#d0#t0#a!#m!",
                    "C#c0#h3#n0#u#s2#v0#d0#t0#a!#m!",
                    "C#c0#h2#n0#u2#s3#v0#d0#t0#a!#m!",
                    "C#c0#h2#n0#u2#s#v0#d0#t0#a!#m!",
                    "C#c0#h2#n#u0#s#v0#d0#t0#a!#m!",
                    "C#c0#h#n#u#s2#v0#d0#t0#a!#m!",
                    "C#c0#h#n0#u3#s4#v0#d0#t0#a!#m!",
                    "C#c0#h0#n#u2#s3#v0#d0#t0#a!#m!",
                    "C#c+#h3#n0#u0#s#v0#d0#t0#a!#m!",
                    "C#c-#h3#n#u0#s#v0#d0#t0#a!#m!",
                    "C#c-4#h0#n4#u0#s#v0#d0#t0#a!#m!",
                ]
            );
        });
    }

    #[rstest]
    fn test_molecule_substructure_screening_and_react_prepared() {
        let host = Molecule::from_rust(mol_dsl!(
            r#"{:atoms ["C" "C" "O"] :bonds [[0 1 "1"] [1 2 "1"]]}"#
        ));
        let pattern = Molecule::from_rust(mol_dsl!(r#"{:atoms ["C" "C"] :bonds [[0 1 "1"]]}"#));
        let absent = Molecule::from_rust(mol_dsl!(r#"{:atoms ["S"]}"#));

        assert!(pattern.has_substructure_match(&host, None));
        assert!(!absent.has_substructure_match(&host, None));
        assert_eq!(pattern.count_substructure_matches(&host, None), 2);
        assert_eq!(absent.count_substructure_matches(&host, None), 0);
        assert_eq!(
            pattern.first_substructure_match(&host, None),
            pattern.substructure_matches(&host, None).into_iter().next()
        );
        assert_eq!(absent.first_substructure_match(&host, None), None);

        Python::attach(|py| {
            let reaction = Reaction::from_rust(
                py,
                GraphIrReaction::new(
                    mol_dsl!(r#"{:atoms ["C" "C"] :bonds []}"#),
                    GraphIrDeltas::from_iter([GraphIrDelta::Bond(GraphIrBondDelta::Add {
                        id: GraphIrBondId(0),
                        atoms: [GraphIrAtomId(0), GraphIrAtomId(1)],
                        attributes: GraphIrBondForm::from_order(1),
                    })]),
                ),
            )
            .unwrap();
            let prepared = PreparedReaction::new(py, &reaction, None).unwrap();
            let direct = host.react(py, &reaction, None).unwrap();
            let via_prepared = host.react_prepared(py, &prepared).unwrap();
            let direct_sets: Vec<Vec<GraphIrMolecule>> = iter::from_fn(|| {
                direct
                    .borrow_mut(py)
                    .__next__()
                    .unwrap()
                    .map(|set| set.into_iter().map(|m| m.to_rust().clone()).collect())
            })
            .collect();
            let prepared_sets: Vec<Vec<GraphIrMolecule>> = iter::from_fn(|| {
                via_prepared
                    .borrow_mut(py)
                    .__next__()
                    .unwrap()
                    .map(|set| set.into_iter().map(|m| m.to_rust().clone()).collect())
            })
            .collect();
            assert_eq!(prepared_sets, direct_sets);
        });
    }
}
