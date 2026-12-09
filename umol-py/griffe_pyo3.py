"""Griffe extension that exposes PyO3 ``#[new]`` signatures for mkdocstrings.

PyO3 attaches ``#[new]`` constructor signatures to ``cls.__text_signature__`` rather
than ``cls.__init__``. When ``merge_init_into_class`` is enabled, mkdocstrings looks
for a ``__init__`` member on the inspected class. This extension populates that
synthetic ``__init__`` from ``inspect.signature(cls)`` whenever a class exposes an
explicit ``__text_signature__``.
"""

from __future__ import annotations

import inspect
from typing import Any

import griffe

_KIND_MAP = {
    inspect.Parameter.POSITIONAL_ONLY: griffe.ParameterKind.positional_only,
    inspect.Parameter.POSITIONAL_OR_KEYWORD: griffe.ParameterKind.positional_or_keyword,
    inspect.Parameter.VAR_POSITIONAL: griffe.ParameterKind.var_positional,
    inspect.Parameter.KEYWORD_ONLY: griffe.ParameterKind.keyword_only,
    inspect.Parameter.VAR_KEYWORD: griffe.ParameterKind.var_keyword,
}


def _default_repr(default: Any) -> str | None:
    if default is inspect.Parameter.empty:
        return None
    if default is Ellipsis:
        return "..."
    return repr(default)


class Pyo3SignaturesExtension(griffe.Extension):
    """Attach PyO3 class constructor signatures as ``__init__`` for rendering."""

    def on_class_instance(
        self,
        *,
        node: griffe.ObjectNode,
        cls: griffe.Class,
        agent: griffe.Inspector,
        **kwargs: Any,
    ) -> None:
        obj = node.obj
        if not getattr(obj, "__text_signature__", None):
            return
        if "__init__" in cls.members:
            return
        try:
            sig = inspect.signature(obj)
        except (TypeError, ValueError):
            return

        params = [griffe.Parameter("self", kind=griffe.ParameterKind.positional_or_keyword)]
        for param in sig.parameters.values():
            params.append(
                griffe.Parameter(
                    param.name,
                    kind=_KIND_MAP[param.kind],
                    default=_default_repr(param.default),
                )
            )
        cls.set_member(
            "__init__",
            griffe.Function(
                "__init__",
                parameters=griffe.Parameters(*params),
                parent=cls,
            ),
        )
