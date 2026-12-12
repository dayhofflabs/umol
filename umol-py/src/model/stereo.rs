//! Python bindings for stereo-model values.

use std::array;
use std::collections::BTreeMap;

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyMapping, PyMappingProxy};
use umol_graph::ops::model::{
    StereoKindModel as GraphStereoKindModel, StereoModel as GraphStereoModel,
};

use super::ElementScope;
use crate::stereo::StereoKind;

/// Per-kind element eligibility settings.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StereoKindModel {
    element_scope: ElementScope,
    lone_pair_scope: ElementScope,
}

#[pymethods]
impl StereoKindModel {
    #[new]
    #[pyo3(signature = (*, element_scope, lone_pair_scope))]
    fn new(element_scope: ElementScope, lone_pair_scope: ElementScope) -> Self {
        Self {
            element_scope,
            lone_pair_scope,
        }
    }

    /// Elements eligible for this stereo kind.
    #[getter]
    fn element_scope(&self) -> ElementScope {
        self.element_scope.clone()
    }

    /// Elements eligible to use a lone pair as a stereo ligand during unasserted recognition.
    #[getter]
    fn lone_pair_scope(&self) -> ElementScope {
        self.lone_pair_scope.clone()
    }

    fn __repr__(&self) -> String {
        format!(
            "StereoKindModel(element_scope={}, lone_pair_scope={})",
            self.element_scope.__repr__(),
            self.lone_pair_scope.__repr__(),
        )
    }
}

impl StereoKindModel {
    pub(crate) fn from_rust(model: &GraphStereoKindModel) -> Self {
        Self {
            element_scope: ElementScope::from_rust(&model.element_scope),
            lone_pair_scope: ElementScope::from_rust(&model.lone_pair_scope),
        }
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for StereoModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> GraphStereoKindModel {
        GraphStereoKindModel {
            element_scope: self.element_scope.to_rust(),
            lone_pair_scope: self.lone_pair_scope.to_rust(),
        }
    }
}

const STEREO_KINDS: &[StereoKind] = &[
    StereoKind::Tetrahedral,
    StereoKind::CisTrans,
    StereoKind::Axial,
    StereoKind::SquarePlanar,
    StereoKind::TrigonalBipyramidal,
    StereoKind::Octahedral,
];

/// Stereo perception model with per-kind settings.
#[pyclass(eq, frozen, from_py_object, module = "umol")]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StereoModel {
    kind_models: BTreeMap<StereoKind, StereoKindModel>,
    stereo_bond_min_ring_size: u32,
    stereo_bond_e_min_ring_size: u32,
}

#[pymethods]
impl StereoModel {
    #[new]
    #[pyo3(signature = (*, kind_models, stereo_bond_min_ring_size, stereo_bond_e_min_ring_size))]
    fn new(
        kind_models: &Bound<'_, PyMapping>,
        stereo_bond_min_ring_size: u32,
        stereo_bond_e_min_ring_size: u32,
    ) -> PyResult<Self> {
        Ok(Self {
            kind_models: kind_models
                .try_iter()?
                .map(|key| {
                    let key = key?;
                    let value = kind_models.get_item(&key)?;
                    Ok((key.extract()?, value.extract()?))
                })
                .collect::<PyResult<_>>()?,
            stereo_bond_min_ring_size,
            stereo_bond_e_min_ring_size,
        })
    }

    /// Return the default stereochemistry model.
    #[staticmethod]
    fn default() -> Self {
        Self::from_rust(&GraphStereoModel::default())
    }

    /// Read-only mapping from supported `StereoKind` values to their `StereoKindModel`.
    #[getter]
    fn kind_models<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyMappingProxy>> {
        let values = PyDict::new(py);
        for (kind, model) in &self.kind_models {
            values.set_item(*kind, model.clone())?;
        }
        Ok(PyMappingProxy::new(py, values.as_mapping()))
    }

    /// Minimum ring size permitting cis/trans stereochemistry on an endocyclic double bond.
    #[getter]
    fn stereo_bond_min_ring_size(&self) -> u32 {
        self.stereo_bond_min_ring_size
    }

    /// Minimum ring size permitting the trans (*E*) configuration on an endocyclic double bond.
    #[getter]
    fn stereo_bond_e_min_ring_size(&self) -> u32 {
        self.stereo_bond_e_min_ring_size
    }

    pub(crate) fn __repr__(&self) -> String {
        if self == &Self::from_rust(&GraphStereoModel::default()) {
            return "StereoModel.default()".to_owned();
        }

        let kind_models = self
            .kind_models
            .iter()
            .map(|(kind, model)| format!("StereoKind.{kind:?}: {}", model.__repr__()))
            .collect::<Vec<_>>()
            .join(", ");
        format!(
            "StereoModel(kind_models={{{kind_models}}}, stereo_bond_min_ring_size={}, stereo_bond_e_min_ring_size={})",
            self.stereo_bond_min_ring_size,
            self.stereo_bond_e_min_ring_size,
        )
    }
}

impl StereoModel {
    pub(crate) fn from_rust(model: &GraphStereoModel) -> Self {
        let kind_models = STEREO_KINDS
            .iter()
            .copied()
            .filter_map(|kind| {
                model
                    .kind_model(kind.to_rust())
                    .map(|kind_model| (kind, StereoKindModel::from_rust(kind_model)))
            })
            .collect();
        Self {
            kind_models,
            stereo_bond_min_ring_size: model.stereo_bond_min_ring_size,
            stereo_bond_e_min_ring_size: model.stereo_bond_e_min_ring_size,
        }
    }

    #[allow(
        dead_code,
        reason = "Python-to-Rust conversion API for ChemistryModel configuration"
    )]
    pub(crate) fn to_rust(&self) -> GraphStereoModel {
        let mut kind_models = array::from_fn(|_| None);
        for (kind, model) in &self.kind_models {
            kind_models[kind.to_rust() as usize] = Some(model.to_rust());
        }
        GraphStereoModel {
            kind_models,
            stereo_bond_min_ring_size: self.stereo_bond_min_ring_size,
            stereo_bond_e_min_ring_size: self.stereo_bond_e_min_ring_size,
        }
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;
    use umol_chem::element::Element as ChemElement;
    use umol_graph::ops::model::ElementScope as GraphElementScope;

    use super::*;
    use crate::convert::TupleItems;

    #[rstest]
    #[case::any(
        ElementScope::Any {},
        ElementScope::Any {},
        StereoKindModel {
            element_scope: ElementScope::Any {},
            lone_pair_scope: ElementScope::Any {},
        }
    )]
    #[case::allow_list(
        ElementScope::AllowList {
            elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
        },
        ElementScope::AllowList {
            elements: TupleItems(vec![ChemElement::P.into(), ChemElement::S.into()]),
        },
        StereoKindModel {
            element_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            },
            lone_pair_scope: ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::P.into(), ChemElement::S.into()]),
            },
        }
    )]
    fn test_stereo_kind_model_new(
        #[case] element_scope: ElementScope,
        #[case] lone_pair_scope: ElementScope,
        #[case] expected: StereoKindModel,
    ) {
        assert_eq!(
            StereoKindModel::new(element_scope, lone_pair_scope),
            expected
        );
    }

    #[rstest]
    #[case::any(
        StereoKindModel::new(ElementScope::Any {}, ElementScope::Any {}),
        "StereoKindModel(element_scope=ElementScope.Any(), lone_pair_scope=ElementScope.Any())"
    )]
    #[case::allow_list(
        StereoKindModel::new(
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            },
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::P.into()]),
            },
        ),
        "StereoKindModel(element_scope=ElementScope.AllowList([Element('C'), Element('N')]), lone_pair_scope=ElementScope.AllowList([Element('P')]))"
    )]
    fn test_stereo_kind_model_repr(#[case] model: StereoKindModel, #[case] expected: &str) {
        assert_eq!(model.__repr__(), expected);
    }

    #[rstest]
    #[case::any(
        GraphStereoKindModel {
            element_scope: GraphElementScope::Any,
            lone_pair_scope: GraphElementScope::Any,
        },
        StereoKindModel::new(ElementScope::Any {}, ElementScope::Any {})
    )]
    #[case::allow_list(
        GraphStereoKindModel {
            element_scope: GraphElementScope::AllowList(vec![ChemElement::C, ChemElement::N]),
            lone_pair_scope: GraphElementScope::AllowList(vec![ChemElement::P, ChemElement::S]),
        },
        StereoKindModel::new(
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            },
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::P.into(), ChemElement::S.into()]),
            },
        )
    )]
    fn test_stereo_kind_model_from_rust(
        #[case] model: GraphStereoKindModel,
        #[case] expected: StereoKindModel,
    ) {
        assert_eq!(StereoKindModel::from_rust(&model), expected);
    }

    #[rstest]
    #[case::any(
        StereoKindModel::new(ElementScope::Any {}, ElementScope::Any {}),
        GraphStereoKindModel {
            element_scope: GraphElementScope::Any,
            lone_pair_scope: GraphElementScope::Any,
        }
    )]
    #[case::allow_list(
        StereoKindModel::new(
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::C.into(), ChemElement::N.into()]),
            },
            ElementScope::AllowList {
                elements: TupleItems(vec![ChemElement::P.into(), ChemElement::S.into()]),
            },
        ),
        GraphStereoKindModel {
            element_scope: GraphElementScope::AllowList(vec![ChemElement::C, ChemElement::N]),
            lone_pair_scope: GraphElementScope::AllowList(vec![ChemElement::P, ChemElement::S]),
        }
    )]
    fn test_stereo_kind_model_to_rust(
        #[case] model: StereoKindModel,
        #[case] expected: GraphStereoKindModel,
    ) {
        assert_eq!(model.to_rust(), expected);
    }

    #[rstest]
    fn test_stereo_model_default() {
        assert_eq!(
            StereoModel::default(),
            StereoModel {
                kind_models: BTreeMap::from([
                    (
                        StereoKind::Tetrahedral,
                        StereoKindModel::new(
                            ElementScope::Any {},
                            ElementScope::AllowList {
                                elements: TupleItems(vec![
                                    ChemElement::P.into(),
                                    ChemElement::As.into(),
                                    ChemElement::Sb.into(),
                                    ChemElement::Bi.into(),
                                    ChemElement::S.into(),
                                    ChemElement::Se.into(),
                                    ChemElement::Te.into(),
                                ]),
                            },
                        ),
                    ),
                    (
                        StereoKind::CisTrans,
                        StereoKindModel::new(ElementScope::Any {}, ElementScope::Any {}),
                    ),
                ]),
                stereo_bond_min_ring_size: 8,
                stereo_bond_e_min_ring_size: 8,
            }
        );
    }

    #[rstest]
    #[case::default(StereoModel::default(), "StereoModel.default()")]
    #[case::configured(
        StereoModel { kind_models: BTreeMap::from([
                (
                    StereoKind::Tetrahedral,
                    StereoKindModel::new(ElementScope::Any {}, ElementScope::Any {}),
                ),
                (
                    StereoKind::Octahedral,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::Fe.into()]),
                        },
                        ElementScope::AllowList {
                            elements: TupleItems(vec![]),
                        },
                    ),
                ),
            ]), stereo_bond_min_ring_size: 8, stereo_bond_e_min_ring_size: 8 },
        "StereoModel(kind_models={StereoKind.Tetrahedral: StereoKindModel(element_scope=ElementScope.Any(), lone_pair_scope=ElementScope.Any()), StereoKind.Octahedral: StereoKindModel(element_scope=ElementScope.AllowList([Element('Fe')]), lone_pair_scope=ElementScope.AllowList([]))}, stereo_bond_min_ring_size=8, stereo_bond_e_min_ring_size=8)"
    )]
    fn test_stereo_model_repr(#[case] model: StereoModel, #[case] expected: &str) {
        assert_eq!(model.__repr__(), expected);
    }

    #[rstest]
    fn test_stereo_model_from_rust() {
        let model = GraphStereoModel {
            kind_models: [
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::Any,
                    lone_pair_scope: GraphElementScope::AllowList(vec![ChemElement::P]),
                }),
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::AllowList(vec![ChemElement::C]),
                    lone_pair_scope: GraphElementScope::Any,
                }),
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::AllowList(vec![ChemElement::N]),
                    lone_pair_scope: GraphElementScope::Any,
                }),
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::AllowList(vec![ChemElement::O]),
                    lone_pair_scope: GraphElementScope::Any,
                }),
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::AllowList(vec![ChemElement::S]),
                    lone_pair_scope: GraphElementScope::Any,
                }),
                Some(GraphStereoKindModel {
                    element_scope: GraphElementScope::AllowList(vec![ChemElement::Fe]),
                    lone_pair_scope: GraphElementScope::AllowList(vec![]),
                }),
            ],
            stereo_bond_min_ring_size: 10,
            stereo_bond_e_min_ring_size: 12,
        };

        assert_eq!(
            StereoModel::from_rust(&model),
            StereoModel {
                kind_models: BTreeMap::from([
                    (
                        StereoKind::Tetrahedral,
                        StereoKindModel::new(
                            ElementScope::Any {},
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::P.into()]),
                            },
                        ),
                    ),
                    (
                        StereoKind::CisTrans,
                        StereoKindModel::new(
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::C.into()]),
                            },
                            ElementScope::Any {},
                        ),
                    ),
                    (
                        StereoKind::Axial,
                        StereoKindModel::new(
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::N.into()]),
                            },
                            ElementScope::Any {},
                        ),
                    ),
                    (
                        StereoKind::SquarePlanar,
                        StereoKindModel::new(
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::O.into()]),
                            },
                            ElementScope::Any {},
                        ),
                    ),
                    (
                        StereoKind::TrigonalBipyramidal,
                        StereoKindModel::new(
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::S.into()]),
                            },
                            ElementScope::Any {},
                        ),
                    ),
                    (
                        StereoKind::Octahedral,
                        StereoKindModel::new(
                            ElementScope::AllowList {
                                elements: TupleItems(vec![ChemElement::Fe.into()]),
                            },
                            ElementScope::AllowList {
                                elements: TupleItems(vec![]),
                            },
                        ),
                    ),
                ]),
                stereo_bond_min_ring_size: 10,
                stereo_bond_e_min_ring_size: 12,
            }
        );
    }

    #[rstest]
    fn test_stereo_model_to_rust() {
        let model = StereoModel {
            kind_models: BTreeMap::from([
                (
                    StereoKind::Tetrahedral,
                    StereoKindModel::new(
                        ElementScope::Any {},
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::P.into()]),
                        },
                    ),
                ),
                (
                    StereoKind::CisTrans,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::C.into()]),
                        },
                        ElementScope::Any {},
                    ),
                ),
                (
                    StereoKind::Axial,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::N.into()]),
                        },
                        ElementScope::Any {},
                    ),
                ),
                (
                    StereoKind::SquarePlanar,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::O.into()]),
                        },
                        ElementScope::Any {},
                    ),
                ),
                (
                    StereoKind::TrigonalBipyramidal,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::S.into()]),
                        },
                        ElementScope::Any {},
                    ),
                ),
                (
                    StereoKind::Octahedral,
                    StereoKindModel::new(
                        ElementScope::AllowList {
                            elements: TupleItems(vec![ChemElement::Fe.into()]),
                        },
                        ElementScope::AllowList {
                            elements: TupleItems(vec![]),
                        },
                    ),
                ),
            ]),
            stereo_bond_min_ring_size: 10,
            stereo_bond_e_min_ring_size: 12,
        };

        assert_eq!(
            model.to_rust(),
            GraphStereoModel {
                kind_models: [
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::Any,
                        lone_pair_scope: GraphElementScope::AllowList(vec![ChemElement::P]),
                    }),
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::AllowList(vec![ChemElement::C]),
                        lone_pair_scope: GraphElementScope::Any,
                    }),
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::AllowList(vec![ChemElement::N]),
                        lone_pair_scope: GraphElementScope::Any,
                    }),
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::AllowList(vec![ChemElement::O]),
                        lone_pair_scope: GraphElementScope::Any,
                    }),
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::AllowList(vec![ChemElement::S]),
                        lone_pair_scope: GraphElementScope::Any,
                    }),
                    Some(GraphStereoKindModel {
                        element_scope: GraphElementScope::AllowList(vec![ChemElement::Fe]),
                        lone_pair_scope: GraphElementScope::AllowList(vec![]),
                    }),
                ],
                stereo_bond_min_ring_size: 10,
                stereo_bond_e_min_ring_size: 12,
            }
        );
    }
}
