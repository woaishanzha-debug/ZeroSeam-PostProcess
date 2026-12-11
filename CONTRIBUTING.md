# Contributing to ZeroSeam-PostProcess

Thank you for helping test and improve **ZeroSeam-PostProcess**!

## 1. Submit a Real-World Print Test Report (Most Valuable!)
You don't need to write code to make a huge impact:
1. Print [`examples/test_cylinder_20x20.stl`](examples/test_cylinder_20x20.stl) (or your own model) **with and without** `zeroseam.py`.
2. Open a **[Test Report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml)** with your printer, slicer, filament, `--audit` JSON output, and a side-by-side photo.

## 2. Reporting Edge Cases or Bugs
If a specific model fails a safety gate or produces unexpected toolpaths:
- Open a **[Bug Report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=bug_report.yml)**.
- Attach a **minimal `.gcode` or `.3mf`** (or the `--audit` JSON output and slicer version) so we can reproduce it deterministically.

## 3. Running Tests Locally
The project intentionally uses **Python 3.9+ standard library only** (zero third-party dependencies).
Before opening a Pull Request, please run:
```bash
python3 tests/test_smoke.py
```
Ensure all unit tests pass and keep `zeroseam.py` and `gcode_core.py` free of external dependencies.
