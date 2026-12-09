from pathlib import Path
import re

import pytest
import umol
import umol._native as native


DOCS_DIR = Path(__file__).resolve().parent.parent / "docs"
if not DOCS_DIR.is_dir():
    pytest.skip("documentation sources not present", allow_module_level=True)

API_DIR = DOCS_DIR / "api"
GUIDE_PAGES = [DOCS_DIR / "index.md", *sorted((DOCS_DIR / "guides").glob("*.md"))]
DIRECTIVE_RE = re.compile(r"^:::\s+umol\.([A-Za-z_][A-Za-z0-9_]*)\s*$", re.MULTILINE)
PYTHON_BLOCK_RE = re.compile(r"```python\n(.*?)```", re.DOTALL)
DEPICTION_EXPORTS = frozenset(
    {
        "MoleculeLayoutAlgorithm",
        "MoleculeLayout",
        "ReactionLayout",
        "DepictConfig",
        "SvgConfig",
        "Depiction",
    }
)


def test_api_pages_cover_public_exports():
    documented = []
    for page in sorted(API_DIR.glob("*.md")):
        documented.extend(DIRECTIVE_RE.findall(page.read_text(encoding="utf-8")))

    assert len(documented) == len(set(documented))

    expected = frozenset(umol.__all__) - {"__version__"}
    documented_set = frozenset(documented)
    if not hasattr(native, "Depiction"):
        documented_set -= DEPICTION_EXPORTS

    assert documented_set == expected


@pytest.mark.parametrize(
    "page",
    GUIDE_PAGES,
    ids=[str(page.relative_to(DOCS_DIR)) for page in GUIDE_PAGES],
)
def test_guide_code_blocks_execute(page, tmp_path, monkeypatch):
    if page.name == "depiction.md" and not hasattr(native, "Depiction"):
        pytest.skip("depiction feature not enabled")

    blocks = PYTHON_BLOCK_RE.findall(page.read_text(encoding="utf-8"))
    assert blocks

    monkeypatch.chdir(tmp_path)
    for index, code in enumerate(blocks, start=1):
        exec(compile(code, f"{page.relative_to(DOCS_DIR)}#block-{index}", "exec"), {})
