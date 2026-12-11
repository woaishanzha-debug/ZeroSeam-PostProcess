# Benchmark Test Model (`test_cylinder_20x20.stl`)

- **Dimensions**: Ø20 mm × H20 mm watertight cylinder (180 radial segments)
- **Estimated print time**: ~10–18 minutes (~3 g filament, depending on profile and layer height)
- **Recommended test settings**:
  - Nozzle: 0.4 mm (or your standard nozzle)
  - Layer height: 0.16 mm or 0.20 mm
  - Wall loops: `2` (or `3`)
  - Seam position: `Aligned` (makes before/after comparison unmistakable)
  - Disable native Scarf Seam & Wipe on loops for a clean A/B comparison

Print one baseline cylinder and one `zeroseam.py`-processed cylinder with the exact same filament, then share your side-by-side photo in a [Test Report Issue](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml)!
