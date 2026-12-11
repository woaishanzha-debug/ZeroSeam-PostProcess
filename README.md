# ZeroSeam-PostProcess

**Coupled 2-Wall Volumetric-Conserving Zero-Z-Seam Post-Processor for Bambu Studio & OrcaSlicer**

[English](README.md) | [简体中文](README_ZH.md)

**ZeroSeam-PostProcess** is a zero-dependency pure-Python post-processing tool for **Bambu Studio** and **OrcaSlicer** (supporting Bambu Lab, Klipper/Voron, and Marlin G-code with Bambu/Orca `; CHANGE_LAYER` markers). It removes visible FDM Z-seams without altering your infill, supports, bridges, or native slicer motion parameters.

*(PrusaSlicer `;LAYER_CHANGE` syntax is not supported yet — PrusaSlicer files are automatically left untouched without crashing. See the Compatibility Matrix below.)*

Instead of stopping and retracting on the outer perimeter (standard Z-seam) or ramping Z up and down (Scarf Seam), it **topologically couples each closed `Inner wall` + `Outer wall` pair** into a single continuous C2 quintic-smoothstep handoff with exact per-step volumetric mass conservation.

## Real Print Comparison (Ø20×20 mm Benchmark Cylinder)

Printed on **Bambu Lab P2S** with **PLA Matte (Yellow)**, 0.4 mm nozzle, 0.20 mm layer height, identical slicer profile — the only difference is enabling `zeroseam.py`:

| Stock Slicer Z-Seam (Before) | ZeroSeam-PostProcess (After) |
| :---: | :---: |
| ![Stock Z-Seam](docs/images/seam_before.jpg) | ![ZeroSeam Result](docs/images/seam_after.jpg) |
| Visible zipper seam, top blobbing, micro-stringing | Continuous closed layer lines, zero blobs/stringing, only a faint transition band under raking light |

## ⚠️ Safety & Hardware Disclaimer

> **READ BEFORE PRINTING:**
> This software is an **experimental G-code post-processor** provided **"AS IS"** without warranty of any kind, express or implied (see [LICENSE](LICENSE)).
>
> 1. **Always preview first**: Open the processed `.gcode` or `.gcode.3mf` in Bambu Studio / OrcaSlicer and inspect travel moves, layer heights, and wall paths before sending it to a printer.
> 2. **Supervise your first print**: Watch the first few layers closely and stay ready to pause or power off when testing a new printer, nozzle, or filament profile.
> 3. **Built-in safety gates are not a guarantee**: Although ZeroSeam enforces automated checks (zero Z-drops, exact retraction balance, auto-skip on unsupported formats / `M82` absolute extrusion / disabled retraction, full passthrough on AMS/tool-change/`M600`/`G91`/`G10` layers), G-code modification always carries a risk of failed prints, clogs, or hardware damage.
> 4. **User responsibility**: By running this tool or printing its output, **you assume full responsibility** for verifying toolpath safety on your machine. The author and contributors are not liable for any printer damage, nozzle/bed crashes, wasted filament, or other losses.

## Why This Is Different (vs. Standard Seam & Scarf Seam)

| Feature | Standard Z-Seam | Scarf Joint Seam | **ZeroSeam-PostProcess** |
| :--- | :---: | :---: | :---: |
| Stops / retracts on outer perimeter | Yes (visible zipper) | Reduced | **No** (entry & exit tucked inside inner-wall shoulder) |
| Requires Z-axis ramping during extrusion | No | Yes (can show diagonal scar) | **No** (planar constant Z by default) |
| Volumetric conservation in overlap | N/A | Approximate | **Exact per-step Jacobian** (`de_A + de_C + de_D === ds_in * e_in + dsig * e_out`) |
| Preserves native infill, supports, bridges | Yes | Yes | **Yes** (100% native passthrough for all non-paired features) |
| Works on arbitrary closed 2D contours & holes | Yes | Yes | **Yes** (adaptive window `6.5 → 5.0 → 3.6 → 2.6 → 1.6 mm`, auto-fallback on sharp corners) |

### Key Safety & Fidelity Guarantees
- **Zero pip dependencies**: Pure Python 3.9+ standard library (`zeroseam.py` + `gcode_core.py`), or standalone single-file binaries via [GitHub Releases](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/releases).
- **Handles both `.gcode` and sliced `.gcode.3mf`**: Automatically processes all `Metadata/plate_*.gcode` entries in a `.gcode.3mf`, recalculates uppercase MD5 checksums, and keeps `slice_info.config` ordering valid.
- **Native interior passthrough**: Sparse infill, solid infill, top/bottom surfaces, bridges, supports, brims, skirts, and single-wall islands pass through untouched with original speeds, accelerations, `G2/G3`, `M73`, `M900`, `M104`, `M140`, `M624`, `M625`.
- **Automatic safety gates**:
  - Auto-skips unsupported formats (e.g. PrusaSlicer), `M82` (absolute extrusion), or `retraction_length == 0` with exit code `0` and leaves your file unchanged.
  - Passes through any layer containing AMS/tool changes (`M620`/`M621`/`M628`/`M629`/`T<n>`), `M600`, `G91`, `G10/G11`, or cross-Z sequential sublayers.
  - Hard-blocks output if `z_drops > 0` or final retraction balance drifts by `> 0.015 mm`.
  - Idempotent: safe if invoked twice on the same file (marks processed headers with `; ZEROSEAM_APPLIED`).

## Quick Start (2 Minutes)

### 1. Slicer Prerequisites
In **Bambu Studio** or **OrcaSlicer**, verify these 4 settings:
1. **Wall loops**: `>= 2` (3 walls recommended on glossy PLA Silk to hide sparse infill overlap marks).
2. **Relative extrusion (`M83`)**: Enabled (default).
3. **Disable native Scarf Seam & Wipe on loops** on the test profile so they do not conflict with the coupled handoff.
4. **Wall printing order**: `Inner/Outer` (default).

### 2. Hook Into Your Slicer (`Process` → `Others` → `Post-processing Scripts`)

#### Option A: Standalone Executable (No Python Required — Recommended)
Download the binary for your OS from [GitHub Releases](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/releases):
- **Windows (x64)**: `zeroseam-windows-x64.exe`
  ```bat
  "C:\Path\To\zeroseam-windows-x64.exe"
  ```
- **macOS (Apple Silicon `arm64`)**: `zeroseam-macos-arm64` *(Intel Macs: use Option B below)*.
  Because the binary is unsigned, allow it once in Terminal before slicing:
  ```bash
  chmod +x "/path/to/zeroseam-macos-arm64"
  xattr -d com.apple.quarantine "/path/to/zeroseam-macos-arm64"
  ```
  Then paste `"/path/to/zeroseam-macos-arm64"` into `Post-processing Scripts`.
- **Linux (x64)**: `chmod +x /path/to/zeroseam-linux-x64`, then paste `"/path/to/zeroseam-linux-x64"`.

#### Option B: Run From Source (Python 3.9+)
Clone or download this repository (keep `zeroseam.py` and `gcode_core.py` in the same folder). **Always paste the full absolute path to your Python interpreter**, because GUI slicers often do not inherit Homebrew or user `PATH`:
- **macOS / Linux** — run `which python3` in Terminal, then paste:
  ```bash
  "/opt/homebrew/bin/python3" "/path/to/ZeroSeam-PostProcess/zeroseam.py"
  ```
- **Windows** — run `where python` in Command Prompt (avoid the empty `WindowsApps\python.exe` Microsoft Store stub), then paste:
  ```bat
  "C:\Users\YourName\AppData\Local\Programs\Python\Python312\python.exe" "C:\path\to\ZeroSeam-PostProcess\zeroseam.py"
  ```

### 3. Verify It Worked (10 Seconds)
After clicking **Slice plate** in the GUI:
1. Enable the **Seams** checkbox in the preview overlay — the vertical line of white seam dots should disappear on all paired 2-wall+ layers (a single-wall top layer, if `Only one wall on top surfaces` is enabled, naturally keeps 1 native seam).
2. Or export `.gcode` and confirm `; ZEROSEAM_APPLIED` appears inside the header block.

> **Note**: Bambu Studio's **CLI** (`--slice`) refuses projects with `post_process` configured. Slice inside the **GUI**, or slice without the hook and run ZeroSeam standalone below.

### 4. Standalone CLI Usage (`.gcode` or Sliced `.gcode.3mf`)
Process an exported file without overwriting the original and inspect the JSON audit summary:
```bash
python3 zeroseam.py input.gcode -o output/input_zeroseam.gcode --audit
python3 zeroseam.py model.gcode.3mf -o output/model_zeroseam.gcode.3mf --audit
```
*(Geometry-only unsliced `.3mf` project files are rejected cleanly with a clear error message — export a sliced `.gcode.3mf` or `.gcode` first.)*

Example `--audit` output for `.gcode`:
```json
{
  "version": "0.1.0-beta",
  "format": "gcode",
  "input": "cylinder.gcode",
  "output": "cylinder_zeroseam.gcode",
  "skipped_reason": null,
  "coupled_islands": 124,
  "passthrough_islands": 2,
  "bambu_viewer_seam_count": 1,
  "z_drops": 0,
  "retract_dist": 0.5,
  "retract_end_balance": -0.5,
  "total_e_m": 0.9411
}
```

## 🧪 Call for Community Testers — Benchmark Cylinder Challenge!

Verified on **Bambu Lab P2S + PLA Matte**, and we welcome real-world test reports across more printers, nozzles, filaments, and geometries!

### How to Join (~10–18 min, ~3 g filament)
1. Download [`examples/test_cylinder_20x20.stl`](examples/test_cylinder_20x20.stl) (Ø20 × 20 mm).
2. Slice and print one **baseline** cylinder with your normal profile (Aligned Z-seam).
3. Enable ZeroSeam and print a second cylinder with the **exact same filament & slicer profile**.
4. Take a side-by-side photo under raking light and submit a **[Test Report Issue](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml)**!

### Community Compatibility & Test Matrix

| Printer / Firmware | Slicer | Filament | Nozzle | Status | Notes / Tester |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Bambu Lab P2S** | Bambu Studio | PLA Matte | 0.4 mm | ✅ Verified | Author baseline (`0` seams on all paired layers, gentle `6.5 mm` ramp) |
| **Bambu Lab X1C / P1S / P1P** | Bambu Studio / OrcaSlicer | PLA / PLA Silk / PETG / ABS | 0.4 mm | 🧪 Testers Wanted | [Submit report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Bambu Lab A1 / A1 Mini** | Bambu Studio / OrcaSlicer | PLA / Matte PLA | 0.4 mm | 🧪 Testers Wanted | [Submit report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Voron / Klipper / RatRig** | OrcaSlicer | ABS / ASA / PLA | 0.4 / 0.6 mm | 🧪 Testers Wanted | Supports `PRINT_END` / `END_PRINT` & `bed_shape` — [Submit report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |
| **Prusa MK4 / CORE One** | PrusaSlicer | — | — | 🗓️ Planned | Auto-skipped unchanged for now (or test via OrcaSlicer) |
| **Multi-island / Organic / Holes** | Bambu Studio / OrcaSlicer | Any | Any | 🧪 Testers Wanted | [Submit report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) |

## CLI Parameters & Fine-Tuning

Default parameters (`--kiss-len 6.50 --seam-flush 0.0 --seam-boost 0.0`) are the verified flattest baseline on P2S and work out of the box for most prints. Optional flags:

| Flag | Default | Description |
| :--- | :--- | :--- |
| `-o, --output <path>` | *(in-place)* | Write output to a separate path (missing parent directories are created automatically) |
| `--audit` | `off` | Print JSON safety & coupling statistics to stdout |
| `--version` | — | Print tool version and exit |
| `--kiss-len <mm>` | `6.50` | Preferred coupled handoff window length (auto-steps down `6.5 → 5.0 → 3.6 → 2.6 → 1.6 mm` on tight curves) |
| `--seam-flush <mm>` | `0.0` | Normal micro-offset at peel center (`-0.12` to `+0.12` mm; use `=` for negatives, e.g. `--seam-flush=-0.015`) |
| `--seam-boost <ratio>` | `0.0` | Smooth local flow tweak at peel center (`-0.15` to `+0.20`) |
| `--hole-flush-scale <k>` | `0.5` | Scales `--seam-flush` on inner holes (`0.0` keeps precision bores unshifted) |
| `--flush-schedule <spec>` | `off` | Z-height calibration table `z_max:flush_mm:boost,...` (e.g. `--flush-schedule=6.7:0:0,13.3:0.015:0.02,999:0.03:0.04`) |
| `--dither <mm>` | `0.0` | Sub-mm golden-angle circumferential micro-dither amplitude (`0.0`–`0.35`) |
| `--micro-saddle` | `off` | Enable 32 μm Z micro-saddle dip during transition (default off for planar Z) |
| `--isolate-interior` | `off` | Experimental: offset sparse infill slightly away from inner wall & prime deeper inside cavity |
| `--keep-aux-fan` | `off` | Keep `M106 P2/P10` auxiliary fan commands on Bambu P2S + PLA Silk |

## Running Automated Tests

```bash
python3 tests/test_smoke.py
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines on submitting edge-case G-code samples and PRs.

## Support This Project

If ZeroSeam-PostProcess saved you hours of sanding or made your prints cleaner, please **Star ⭐** this repo and submit a [Test Report](https://github.com/woaishanzha-debug/ZeroSeam-PostProcess/issues/new?template=test_report.yml) to help more makers discover and test it!

If you'd like to buy me a cup of coffee (or a spool of test filament), you can tip via Alipay:

<p align="center">
  <img src="docs/images/alipay_qr.jpg" alt="Alipay Tip QR Code" width="240" />
</p>

## License

Licensed under the **MIT License** ([LICENSE](LICENSE)).
