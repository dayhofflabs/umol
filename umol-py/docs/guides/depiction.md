# Depiction

`depict()` generates a 2D molecular layout using the vendored
[CoordGen](https://github.com/schrodinger/coordgenlibs) engine and returns a
`Depiction` object that renders to SVG and displays directly in Jupyter
notebooks (`_repr_svg_`).

```python
from pathlib import Path
from umol import Molecule

adenine = Molecule.from_smiles("NC1=NC=NC2=C1N=CN2")  # 9H-adenine, Kekule form
drawing = adenine.depict()
svg = drawing.render_svg()
Path("adenine.svg").write_text(svg, encoding="utf-8")
```

![9H-adenine in Kekule form](../assets/adenine.svg){ width="240" }

The monochrome renderer follows IUPAC/ACS conventions, including atom
annotations, tetrahedral wedges and hashes, cis/trans geometry, bridged rings,
and aromatic-system contours.

## Customizing layout and SVG rendering

- Pass a `DepictConfig` to `depict(config=...)` to adjust depiction layout
  options, or compute coordinates separately via `mol.layout()` (`MoleculeLayout`).
- Pass an `SvgConfig` to `drawing.render_svg(config=...)` to adjust canvas size,
  padding, stroke width, or typography.
- `Reaction` provides matching `layout()` and `depict()` methods.
