//! Python binding for atom-type registries used by valence resolution.

use std::borrow::Cow;
use std::collections::BTreeMap;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyTuple;
use umol_chem::element::{Element as ChemElement, MAX_ATOMIC_NUMBER};
use umol_graph::ops::model::{
    ValenceCandidateSource as GraphValenceCandidateSource, ValenceModel as GraphValenceModel,
    ValenceTieBreak as GraphValenceTieBreak,
};
use umol_graph::ops::valence::{
    AtomTypeRegistry as GraphAtomTypeRegistry, ValenceEntry as GraphValenceEntry,
    ValenceTable as GraphValenceTable,
};

use crate::atom::AtomForm;
use crate::element::Element;

/// An immutable collection of atom patterns used by atom-typing valence resolution.
/// Entries have literal elements, charges in -128..=127 and valences, and undetermined isotopes.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AtomTypeRegistry(GraphAtomTypeRegistry);

#[pymethods]
impl AtomTypeRegistry {
    /// The built-in atom-type registry.
    #[staticmethod]
    fn default() -> Self {
        Self::from_rust(GraphAtomTypeRegistry::default_registry())
    }

    /// Construct a registry from patterns with literal elements, charges and valences, and undetermined isotopes.
    /// Raises ValueError for an invalid entry, including a charge outside -128..=127.
    #[staticmethod]
    fn from_atoms(py: Python<'_>, atoms: Vec<Py<AtomForm>>) -> PyResult<Self> {
        GraphAtomTypeRegistry::try_from_atoms(
            atoms
                .iter()
                .map(|atom| atom.bind(py).borrow().to_rust().clone()),
        )
        .map(Self)
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Parse a registry from its TOML representation.
    #[staticmethod]
    fn from_toml(input: &str) -> PyResult<Self> {
        GraphAtomTypeRegistry::from_toml_str(input)
            .map(Self)
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// The stable content hash of the registry's atom patterns.
    #[getter]
    fn content_hash(&self) -> u64 {
        self.0.content_hash()
    }

    /// The content hash as a fixed-width lowercase hexadecimal string.
    #[getter]
    fn content_hash_hex(&self) -> String {
        self.0.content_hash_hex()
    }

    /// All patterns for an element in ascending valence order, detached from the registry.
    fn lookup_by_element(&self, element: Element) -> Vec<AtomForm> {
        self.0
            .lookup_by_element(ChemElement::from(&element))
            .iter()
            .cloned()
            .map(AtomForm::from_rust)
            .collect()
    }

    /// Patterns registered for an element and localized valence, detached from the registry.
    fn lookup(&self, element: Element, valence: u8) -> Vec<AtomForm> {
        self.0
            .lookup(ChemElement::from(&element), valence)
            .iter()
            .cloned()
            .map(AtomForm::from_rust)
            .collect()
    }

    fn __repr__(&self) -> String {
        if &self.0 == GraphAtomTypeRegistry::default_registry() {
            return "AtomTypeRegistry.default()".to_owned();
        }

        let atoms = (1..=MAX_ATOMIC_NUMBER)
            .filter_map(ChemElement::from_atomic_number)
            .flat_map(|element| self.0.lookup_by_element(element))
            .map(|atom| format!("AtomForm.parse({:?})", atom.to_string()))
            .collect::<Vec<_>>()
            .join(", ");
        format!("AtomTypeRegistry.from_atoms([{atoms}])")
    }
}

impl AtomTypeRegistry {
    pub(crate) fn from_rust(registry: &GraphAtomTypeRegistry) -> Self {
        Self(registry.clone())
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for ChemistryModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> &GraphAtomTypeRegistry {
        &self.0
    }
}

/// Valence states for one element in a counts-based valence table.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValenceEntry(GraphValenceEntry);

#[pymethods]
impl ValenceEntry {
    #[new]
    #[pyo3(signature = (*, target_covalences=Vec::new(), aromatic_valences=Vec::new(), fallback_aromatic_valences=Vec::new()))]
    fn new(
        mut target_covalences: Vec<u8>,
        mut aromatic_valences: Vec<u8>,
        mut fallback_aromatic_valences: Vec<u8>,
    ) -> Self {
        target_covalences.sort_unstable();
        aromatic_valences.sort_unstable();
        fallback_aromatic_valences.sort_unstable();
        Self(GraphValenceEntry {
            target_covalences,
            aromatic_valences,
            fallback_aromatic_valences,
        })
    }

    /// Lewis/Langmuir saturation targets, in ascending order.
    #[getter]
    fn target_covalences<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.0.target_covalences)
    }

    /// Admissible aromatic valences, in ascending order.
    #[getter]
    fn aromatic_valences<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.0.aromatic_valences)
    }

    /// Aromatic valences consulted only when `aromatic_valences` admits no
    /// candidate for the atom, in ascending order.
    #[getter]
    fn fallback_aromatic_valences<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        PyTuple::new(py, &self.0.fallback_aromatic_valences)
    }

    fn __repr__(&self) -> String {
        format!(
            "ValenceEntry(target_covalences={:?}, aromatic_valences={:?}, fallback_aromatic_valences={:?})",
            self.0.target_covalences, self.0.aromatic_valences, self.0.fallback_aromatic_valences
        )
    }
}

impl ValenceEntry {
    pub(crate) fn from_rust(entry: &GraphValenceEntry) -> Self {
        Self(entry.clone())
    }

    pub(crate) fn to_rust(&self) -> &GraphValenceEntry {
        &self.0
    }
}

/// An immutable element-to-valence-entry table used by counts-based resolution.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValenceTable(GraphValenceTable);

#[pymethods]
impl ValenceTable {
    #[new]
    #[pyo3(signature = (*, entries))]
    fn new(entries: BTreeMap<Element, ValenceEntry>) -> Self {
        let mut table = GraphValenceTable::empty();
        for (element, entry) in entries {
            table.insert(ChemElement::from(&element), entry.to_rust().clone());
        }
        Self(table)
    }

    /// The built-in valence table.
    #[staticmethod]
    fn default() -> Self {
        Self::from_rust(GraphValenceTable::default_table())
    }

    /// Parse a valence table from its TOML representation.
    #[staticmethod]
    fn from_toml(input: &str) -> PyResult<Self> {
        GraphValenceTable::from_toml_str(input)
            .map(Self)
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// The stable content hash of the table entries.
    #[getter]
    fn content_hash(&self) -> u64 {
        self.0.content_hash()
    }

    /// The content hash as a fixed-width lowercase hexadecimal string.
    #[getter]
    fn content_hash_hex(&self) -> String {
        self.0.content_hash_hex()
    }

    /// The entry for an element, detached from the table.
    fn entry(&self, element: Element) -> Option<ValenceEntry> {
        self.0
            .entry(ChemElement::from(&element))
            .map(ValenceEntry::from_rust)
    }

    fn __repr__(&self) -> String {
        if &self.0 == GraphValenceTable::default_table() {
            return "ValenceTable.default()".to_owned();
        }

        let entries = (1..=MAX_ATOMIC_NUMBER)
            .filter_map(ChemElement::from_atomic_number)
            .filter_map(|element| {
                self.0.entry(element).map(|entry| {
                    format!(
                        "Element('{}'): {}",
                        element.symbol(),
                        ValenceEntry::from_rust(entry).__repr__()
                    )
                })
            })
            .collect::<Vec<_>>()
            .join(", ");
        format!("ValenceTable(entries={{{entries}}})")
    }
}

impl ValenceTable {
    pub(crate) fn from_rust(table: &GraphValenceTable) -> Self {
        Self(table.clone())
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for ChemistryModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> &GraphValenceTable {
        &self.0
    }
}

/// Where valence candidate states come from, and the owned source data.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ValenceCandidateSource {
    /// The registry of atom patterns.
    #[pyo3(constructor = (*, registry))]
    AtomTyping { registry: AtomTypeRegistry },
    /// The per-element covalence table.
    #[pyo3(constructor = (*, table))]
    Counts { table: ValenceTable },
}

#[pymethods]
impl ValenceCandidateSource {
    pub(crate) fn __repr__(&self) -> String {
        match self {
            Self::AtomTyping { registry } => {
                format!(
                    "ValenceCandidateSource.AtomTyping(registry={})",
                    registry.__repr__()
                )
            }
            Self::Counts { table } => {
                format!("ValenceCandidateSource.Counts(table={})", table.__repr__())
            }
        }
    }
}

impl ValenceCandidateSource {
    pub(crate) fn from_rust(source: &GraphValenceCandidateSource) -> Self {
        match source {
            GraphValenceCandidateSource::AtomTyping { registry } => Self::AtomTyping {
                registry: AtomTypeRegistry::from_rust(registry.as_ref()),
            },
            GraphValenceCandidateSource::Counts { table } => Self::Counts {
                table: ValenceTable::from_rust(table.as_ref()),
            },
        }
    }

    pub(crate) fn to_rust(&self) -> GraphValenceCandidateSource {
        match self {
            Self::AtomTyping { registry } => GraphValenceCandidateSource::AtomTyping {
                registry: Cow::Owned(registry.to_rust().clone()),
            },
            Self::Counts { table } => GraphValenceCandidateSource::Counts {
                table: Cow::Owned(table.to_rust().clone()),
            },
        }
    }
}

/// Disposal policy for plural valence candidate survivors.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ValenceTieBreak {
    /// No selection: plural survivors stay in the report.
    Strict,
    /// Max implicit hydrogens, then max lone pairs, then min unpaired
    /// electrons — the closed-shell most-saturated reading.
    MostSaturated,
}

#[pymethods]
impl ValenceTieBreak {
    pub(crate) fn __repr__(&self) -> String {
        match self {
            Self::Strict => "ValenceTieBreak.Strict".to_owned(),
            Self::MostSaturated => "ValenceTieBreak.MostSaturated".to_owned(),
        }
    }
}

impl ValenceTieBreak {
    pub(crate) fn from_rust(tie_break: GraphValenceTieBreak) -> Self {
        match tie_break {
            GraphValenceTieBreak::Strict => Self::Strict,
            GraphValenceTieBreak::MostSaturated => Self::MostSaturated,
        }
    }

    pub(crate) fn to_rust(self) -> GraphValenceTieBreak {
        match self {
            Self::Strict => GraphValenceTieBreak::Strict,
            Self::MostSaturated => GraphValenceTieBreak::MostSaturated,
        }
    }
}

/// Valence model: the candidate source and the tie-break policy.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValenceModel {
    /// Source of admissible valence candidate states.
    #[pyo3(get)]
    pub(crate) candidates: ValenceCandidateSource,
    /// Policy for disposing of plural surviving valence candidates.
    #[pyo3(get)]
    pub(crate) tie_break: ValenceTieBreak,
}

#[pymethods]
impl ValenceModel {
    #[new]
    #[pyo3(signature = (*, candidates, tie_break=ValenceTieBreak::Strict))]
    fn new(candidates: ValenceCandidateSource, tie_break: ValenceTieBreak) -> Self {
        Self {
            candidates,
            tie_break,
        }
    }

    /// The atom-typing source with the `Strict` tie-break.
    #[staticmethod]
    pub(crate) fn atom_typing(registry: AtomTypeRegistry) -> Self {
        Self {
            candidates: ValenceCandidateSource::AtomTyping { registry },
            tie_break: ValenceTieBreak::Strict,
        }
    }

    /// The counts source with the `Strict` tie-break.
    #[staticmethod]
    pub(crate) fn counts(table: ValenceTable) -> Self {
        Self {
            candidates: ValenceCandidateSource::Counts { table },
            tie_break: ValenceTieBreak::Strict,
        }
    }

    /// The umol SMILES reading: the owned SMILES valence table with the
    /// `MostSaturated` tie-break.
    #[staticmethod]
    fn smiles() -> Self {
        Self::from_rust(&GraphValenceModel::smiles())
    }

    /// The MDL/CTfile reading: the frozen MDL valence table with the
    /// `MostSaturated` tie-break.
    #[staticmethod]
    fn mdl() -> Self {
        Self::from_rust(&GraphValenceModel::mdl())
    }

    pub(crate) fn __repr__(&self) -> String {
        format!(
            "ValenceModel(candidates={}, tie_break={})",
            self.candidates.__repr__(),
            self.tie_break.__repr__(),
        )
    }
}

impl ValenceModel {
    pub(crate) fn from_rust(model: &GraphValenceModel) -> Self {
        Self {
            candidates: ValenceCandidateSource::from_rust(&model.candidates),
            tie_break: ValenceTieBreak::from_rust(model.tie_break),
        }
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for ChemistryModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> GraphValenceModel {
        GraphValenceModel {
            candidates: self.candidates.to_rust(),
            tie_break: self.tie_break.to_rust(),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use pyo3::exceptions::PyValueError;
    use rstest::rstest;
    use umol_graph::{registry, valence_table};
    use umol_graph_ir::ir::AtomForm as GraphIrAtomForm;

    use super::*;

    #[rstest]
    fn test_atom_type_registry_default() {
        assert_eq!(
            AtomTypeRegistry::default().0,
            *GraphAtomTypeRegistry::default_registry()
        );
    }

    #[rstest]
    fn test_atom_type_registry_from_atoms() {
        Python::attach(|py| {
            let atoms = vec![
                "C#c0#v4".parse::<GraphIrAtomForm>().unwrap(),
                "O#c0#v2".parse::<GraphIrAtomForm>().unwrap(),
            ];
            let python_atoms = atoms
                .iter()
                .cloned()
                .map(|atom| Py::new(py, AtomForm::from_rust(atom)).unwrap())
                .collect();

            assert_eq!(
                AtomTypeRegistry::from_atoms(py, python_atoms).unwrap().0,
                GraphAtomTypeRegistry::from_atoms(atoms)
            );
        });
    }

    #[rstest]
    #[case::element(
        GraphIrAtomForm::default().with_charge(0),
        "invalid atom type registry: registry entries must have literal elements"
    )]
    #[case::charge(
        GraphIrAtomForm::from_element(ChemElement::C),
        "invalid atom type registry: registry entries must have literal charges"
    )]
    #[case::charge_range(
        GraphIrAtomForm::from_element(ChemElement::C).with_charge(128),
        "invalid atom type registry: registry entry charge 128 is outside -128..=127"
    )]
    #[case::natural(
        "C#i=#c0".parse::<GraphIrAtomForm>().unwrap(),
        "invalid atom type registry: registry entries must have undetermined isotopes"
    )]
    #[case::mass(
        "C#i13#c0".parse::<GraphIrAtomForm>().unwrap(),
        "invalid atom type registry: registry entries must have undetermined isotopes"
    )]
    #[case::set(
        "C#i{12,13}#c0".parse::<GraphIrAtomForm>().unwrap(),
        "invalid atom type registry: registry entries must have undetermined isotopes"
    )]
    #[case::variable(
        "C#i?mass#c0".parse::<GraphIrAtomForm>().unwrap(),
        "invalid atom type registry: registry entries must have undetermined isotopes"
    )]
    #[case::restricted_variable(
        "C#i?mass :: {12,13}#c0".parse::<GraphIrAtomForm>().unwrap(),
        "invalid atom type registry: registry entries must have undetermined isotopes"
    )]
    fn test_atom_type_registry_from_atoms_error(
        #[case] atom: GraphIrAtomForm,
        #[case] expected: &str,
    ) {
        Python::attach(|py| {
            let atom = Py::new(py, AtomForm::from_rust(atom)).unwrap();
            let error = AtomTypeRegistry::from_atoms(py, vec![atom]).unwrap_err();

            assert!(error.is_instance_of::<PyValueError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                expected
            );
        });
    }

    #[rstest]
    fn test_atom_type_registry_from_toml() {
        let input = "[C]\n4 = [\"C#c0#v4\"]\n[O]\n2 = [\"O#c0#v2\"]";

        assert_eq!(
            AtomTypeRegistry::from_toml(input).unwrap().0,
            GraphAtomTypeRegistry::from_toml_str(input).unwrap()
        );
    }

    #[rstest]
    fn test_atom_type_registry_from_toml_error() {
        Python::attach(|py| {
            let error = AtomTypeRegistry::from_toml("[X]\n0 = [\"X#c0\"]").unwrap_err();

            assert!(error.is_instance_of::<PyValueError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "invalid atom type registry: unknown element: X"
            );
        });
    }

    #[rstest]
    fn test_atom_type_registry_content_hash() {
        let registry = AtomTypeRegistry(registry!["C#c0#v4", "O#c0#v2"]);

        assert_eq!(registry.content_hash(), registry.0.content_hash());
        assert_eq!(registry.content_hash_hex(), registry.0.content_hash_hex());
        assert_eq!(
            registry.content_hash_hex(),
            format!("{:016x}", registry.content_hash())
        );
    }

    #[rstest]
    fn test_atom_type_registry_lookup_by_element() {
        let registry = AtomTypeRegistry(registry!["C#c0#v4", "C#c+#v3", "O#c0#v2"]);

        assert_eq!(
            registry
                .lookup_by_element(Element::from(ChemElement::C))
                .into_iter()
                .map(|atom| atom.to_rust().clone())
                .collect::<Vec<_>>(),
            registry.0.lookup_by_element(ChemElement::C)
        );
    }

    #[rstest]
    #[case::valence_four(4, vec!["C#c0#h0#n0#u0#s#v4#d0#t0#a!#m!".parse().unwrap()])]
    #[case::valence_three(3, vec!["C#c+#h0#n0#u0#s#v3#d0#t0#a!#m!".parse().unwrap()])]
    #[case::missing(0, Vec::new())]
    fn test_atom_type_registry_lookup(#[case] valence: u8, #[case] expected: Vec<GraphIrAtomForm>) {
        let registry = AtomTypeRegistry(registry!["C#c0#v4", "C#c+#v3", "O#c0#v2"]);

        assert_eq!(
            registry
                .lookup(Element::from(ChemElement::C), valence)
                .into_iter()
                .map(|atom| atom.to_rust().clone())
                .collect::<Vec<_>>(),
            expected
        );
    }

    #[rstest]
    #[case::default(AtomTypeRegistry::default(), "AtomTypeRegistry.default()")]
    #[case::empty(
        AtomTypeRegistry(GraphAtomTypeRegistry::new()),
        "AtomTypeRegistry.from_atoms([])"
    )]
    #[case::custom(
        AtomTypeRegistry(registry!["C#c0#v4", "O#c0#v2"]),
        "AtomTypeRegistry.from_atoms([AtomForm.parse(\"C#c0#h0#n0#u0#s#v4#d0#t0#a!#m!\"), AtomForm.parse(\"O#c0#h0#n0#u0#s#v2#d0#t0#a!#m!\")])"
    )]
    fn test_atom_type_registry_repr(#[case] registry: AtomTypeRegistry, #[case] expected: &str) {
        assert_eq!(registry.__repr__(), expected);
    }

    #[rstest]
    #[case::borrowed(Cow::Borrowed(GraphAtomTypeRegistry::default_registry()))]
    #[case::owned(Cow::Owned(registry!["C#c0#v4", "O#c0#v2"]))]
    fn test_atom_type_registry_from_rust(#[case] registry: Cow<'static, GraphAtomTypeRegistry>) {
        assert_eq!(AtomTypeRegistry::from_rust(registry.as_ref()).0, *registry);
    }

    #[rstest]
    #[case::default(AtomTypeRegistry::default())]
    #[case::custom(AtomTypeRegistry(registry!["C#c0#v4", "O#c0#v2"]))]
    fn test_atom_type_registry_to_rust(#[case] registry: AtomTypeRegistry) {
        assert_eq!(registry.to_rust(), &registry.0);
    }

    #[rstest]
    #[case::empty(Vec::new(), Vec::new(), Vec::new(), GraphValenceEntry {
        target_covalences: Vec::new(),
        aromatic_valences: Vec::new(),
        fallback_aromatic_valences: Vec::new(),
    })]
    #[case::multi_state(vec![6, 2, 4, 2], vec![4, 2], vec![1, 0], GraphValenceEntry {
        target_covalences: vec![2, 2, 4, 6],
        aromatic_valences: vec![2, 4],
        fallback_aromatic_valences: vec![0, 1],
    })]
    fn test_valence_entry_new(
        #[case] target_covalences: Vec<u8>,
        #[case] aromatic_valences: Vec<u8>,
        #[case] fallback_aromatic_valences: Vec<u8>,
        #[case] expected: GraphValenceEntry,
    ) {
        assert_eq!(
            ValenceEntry::new(
                target_covalences,
                aromatic_valences,
                fallback_aromatic_valences
            )
            .0,
            expected
        );
    }

    #[rstest]
    #[case::empty(ValenceEntry::new(Vec::new(), Vec::new(), Vec::new()), Vec::new())]
    #[case::multi_state(
        ValenceEntry::new(vec![6, 2, 4], vec![2], Vec::new()),
        vec![2, 4, 6]
    )]
    fn test_valence_entry_target_covalences(
        #[case] entry: ValenceEntry,
        #[case] expected: Vec<u8>,
    ) {
        Python::attach(|py| {
            assert_eq!(
                entry
                    .target_covalences(py)
                    .unwrap()
                    .extract::<Vec<u8>>()
                    .unwrap(),
                expected
            );
        });
    }

    #[rstest]
    #[case::empty(ValenceEntry::new(Vec::new(), Vec::new(), Vec::new()), Vec::new())]
    #[case::multi_state(
        ValenceEntry::new(vec![4], vec![4, 2], Vec::new()),
        vec![2, 4]
    )]
    fn test_valence_entry_aromatic_valences(
        #[case] entry: ValenceEntry,
        #[case] expected: Vec<u8>,
    ) {
        Python::attach(|py| {
            assert_eq!(
                entry
                    .aromatic_valences(py)
                    .unwrap()
                    .extract::<Vec<u8>>()
                    .unwrap(),
                expected
            );
        });
    }

    #[rstest]
    #[case::empty(ValenceEntry::new(Vec::new(), Vec::new(), Vec::new()), Vec::new())]
    #[case::multi_state(
        ValenceEntry::new(vec![4], vec![1], vec![1, 0]),
        vec![0, 1]
    )]
    fn test_valence_entry_fallback_aromatic_valences(
        #[case] entry: ValenceEntry,
        #[case] expected: Vec<u8>,
    ) {
        Python::attach(|py| {
            assert_eq!(
                entry
                    .fallback_aromatic_valences(py)
                    .unwrap()
                    .extract::<Vec<u8>>()
                    .unwrap(),
                expected
            );
        });
    }

    #[rstest]
    #[case::empty(
        ValenceEntry::new(Vec::new(), Vec::new(), Vec::new()),
        "ValenceEntry(target_covalences=[], aromatic_valences=[], fallback_aromatic_valences=[])"
    )]
    #[case::multi_state(
        ValenceEntry::new(vec![6, 2, 4], vec![4, 2], Vec::new()),
        "ValenceEntry(target_covalences=[2, 4, 6], aromatic_valences=[2, 4], fallback_aromatic_valences=[])"
    )]
    fn test_valence_entry_repr(#[case] entry: ValenceEntry, #[case] expected: &str) {
        assert_eq!(entry.__repr__(), expected);
    }

    #[rstest]
    #[case::empty(GraphValenceEntry {
        target_covalences: Vec::new(),
        aromatic_valences: Vec::new(),
        fallback_aromatic_valences: Vec::new(),
    })]
    #[case::multi_state(GraphValenceEntry {
        target_covalences: vec![2, 4, 6],
        aromatic_valences: vec![2, 4],
        fallback_aromatic_valences: Vec::new(),
    })]
    fn test_valence_entry_from_rust(#[case] entry: GraphValenceEntry) {
        assert_eq!(ValenceEntry::from_rust(&entry).0, entry);
    }

    #[rstest]
    #[case::empty(ValenceEntry::new(Vec::new(), Vec::new(), Vec::new()))]
    #[case::multi_state(ValenceEntry::new(vec![6, 2, 4], vec![4, 2], Vec::new()))]
    fn test_valence_entry_to_rust(#[case] entry: ValenceEntry) {
        assert_eq!(entry.to_rust(), &entry.0);
    }

    #[rstest]
    #[case::empty(BTreeMap::new(), GraphValenceTable::empty())]
    #[case::multi_state(
        BTreeMap::from([
            (
                Element::from(ChemElement::C),
                ValenceEntry::new(vec![6, 2, 4], vec![3, 2], Vec::new()),
            ),
            (
                Element::from(ChemElement::O),
                ValenceEntry::new(vec![2], Vec::new(), Vec::new()),
            ),
        ]),
        GraphValenceTable::from_toml_str(
            "[C]\ntarget_covalences = [2, 4, 6]\naromatic_valences = [2, 3]\n[O]\ntarget_covalences = [2]"
        ).unwrap()
    )]
    fn test_valence_table_new(
        #[case] entries: BTreeMap<Element, ValenceEntry>,
        #[case] expected: GraphValenceTable,
    ) {
        assert_eq!(ValenceTable::new(entries).0, expected);
    }

    #[rstest]
    fn test_valence_table_default() {
        assert_eq!(
            ValenceTable::default().0,
            *GraphValenceTable::default_table()
        );
    }

    #[rstest]
    fn test_valence_table_from_toml() {
        let input = "[C]\ntarget_covalences = [6, 2, 4]\naromatic_valences = [3, 2]";

        assert_eq!(
            ValenceTable::from_toml(input).unwrap().0,
            GraphValenceTable::from_toml_str(input).unwrap()
        );
    }

    #[rstest]
    fn test_valence_table_from_toml_error() {
        Python::attach(|py| {
            let error = ValenceTable::from_toml("[X]\ntarget_covalences = [1]").unwrap_err();

            assert!(error.is_instance_of::<PyValueError>(py));
            assert_eq!(
                error.value(py).str().unwrap().extract::<String>().unwrap(),
                "invalid valence table: unknown element: X"
            );
        });
    }

    #[rstest]
    fn test_valence_table_content_hash() {
        let table = ValenceTable(valence_table![C => [4, 2], O => [2]]);

        assert_eq!(table.content_hash(), table.0.content_hash());
        assert_eq!(table.content_hash_hex(), table.0.content_hash_hex());
        assert_eq!(
            table.content_hash_hex(),
            format!("{:016x}", table.content_hash())
        );
    }

    #[rstest]
    #[case::present(
        ChemElement::C,
        Some(ValenceEntry::new(vec![2, 4], Vec::new(), Vec::new()))
    )]
    #[case::missing(ChemElement::N, None)]
    fn test_valence_table_entry(
        #[case] element: ChemElement,
        #[case] expected: Option<ValenceEntry>,
    ) {
        let table = ValenceTable(valence_table![C => [4, 2], O => [2]]);

        assert_eq!(table.entry(Element::from(element)), expected);
    }

    #[rstest]
    #[case::default(ValenceTable::default(), "ValenceTable.default()")]
    #[case::empty(ValenceTable(GraphValenceTable::empty()), "ValenceTable(entries={})")]
    #[case::custom(
        ValenceTable(valence_table![C => [4, 2], O => [2]]),
        "ValenceTable(entries={Element('C'): ValenceEntry(target_covalences=[2, 4], aromatic_valences=[], fallback_aromatic_valences=[]), Element('O'): ValenceEntry(target_covalences=[2], aromatic_valences=[], fallback_aromatic_valences=[])})"
    )]
    fn test_valence_table_repr(#[case] table: ValenceTable, #[case] expected: &str) {
        assert_eq!(table.__repr__(), expected);
    }

    #[rstest]
    #[case::borrowed(Cow::Borrowed(GraphValenceTable::default_table()))]
    #[case::owned(Cow::Owned(valence_table![C => [4, 2], O => [2]]))]
    fn test_valence_table_from_rust(#[case] table: Cow<'static, GraphValenceTable>) {
        assert_eq!(ValenceTable::from_rust(table.as_ref()).0, *table);
    }

    #[rstest]
    #[case::default(ValenceTable::default())]
    #[case::custom(ValenceTable(valence_table![C => [4, 2], O => [2]]))]
    fn test_valence_table_to_rust(#[case] table: ValenceTable) {
        assert_eq!(table.to_rust(), &table.0);
    }

    #[rstest]
    #[case::atom_typing(
        GraphValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4", "O#c0#v2"])),
        ValenceModel::atom_typing(AtomTypeRegistry(registry!["C#c0#v4", "O#c0#v2"]))
    )]
    #[case::counts(
        GraphValenceModel::counts(Cow::Owned(valence_table![C => [4, 2], O => [2]])),
        ValenceModel::counts(ValenceTable(valence_table![C => [4, 2], O => [2]]))
    )]
    fn test_valence_model_from_rust(
        #[case] model: GraphValenceModel,
        #[case] expected: ValenceModel,
    ) {
        assert_eq!(ValenceModel::from_rust(&model), expected);
    }

    #[rstest]
    #[case::atom_typing(
        ValenceModel::atom_typing(AtomTypeRegistry(registry!["C#c0#v4", "O#c0#v2"])),
        GraphValenceModel::atom_typing(Cow::Owned(registry!["C#c0#v4", "O#c0#v2"]))
    )]
    #[case::counts(
        ValenceModel::counts(ValenceTable(valence_table![C => [4, 2], O => [2]])),
        GraphValenceModel::counts(Cow::Owned(valence_table![C => [4, 2], O => [2]]))
    )]
    fn test_valence_model_to_rust(
        #[case] model: ValenceModel,
        #[case] expected: GraphValenceModel,
    ) {
        let rust = model.to_rust();
        assert_eq!(rust, expected);
        match rust.candidates {
            GraphValenceCandidateSource::AtomTyping {
                registry: Cow::Owned(_),
            }
            | GraphValenceCandidateSource::Counts {
                table: Cow::Owned(_),
            } => {}
            other => panic!("expected owned valence source data, got {other:?}"),
        }
    }

    #[rstest]
    #[case::smiles(ValenceModel::smiles(), GraphValenceModel::smiles())]
    #[case::mdl(ValenceModel::mdl(), GraphValenceModel::mdl())]
    fn test_valence_model_presets(
        #[case] model: ValenceModel,
        #[case] expected: GraphValenceModel,
    ) {
        assert_eq!(
            model.candidates,
            ValenceCandidateSource::from_rust(&expected.candidates)
        );
        assert_eq!(
            model.tie_break,
            ValenceTieBreak::from_rust(expected.tie_break)
        );
    }

    #[rstest]
    #[case::atom_typing(
        ValenceModel::atom_typing(AtomTypeRegistry(registry!["C#c0#v4"])),
        "ValenceModel(candidates=ValenceCandidateSource.AtomTyping(registry=AtomTypeRegistry.from_atoms([AtomForm.parse(\"C#c0#h0#n0#u0#s#v4#d0#t0#a!#m!\")])), tie_break=ValenceTieBreak.Strict)"
    )]
    #[case::counts(
        ValenceModel::counts(ValenceTable(valence_table![C => [4, 2]])),
        "ValenceModel(candidates=ValenceCandidateSource.Counts(table=ValenceTable(entries={Element('C'): ValenceEntry(target_covalences=[2, 4], aromatic_valences=[], fallback_aromatic_valences=[])})), tie_break=ValenceTieBreak.Strict)"
    )]
    fn test_valence_model_repr(#[case] model: ValenceModel, #[case] expected: &str) {
        assert_eq!(model.__repr__(), expected);
    }
}
