#!/usr/bin/env python3
"""
Automated unit & integration smoke tests for ZeroSeam-PostProcess.
Runs with Python 3.9+ standard library only (`python3 tests/test_smoke.py`).
"""

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
import warnings
import zipfile

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_DIR not in sys.path:
    sys.path.insert(0, REPO_DIR)

import zeroseam as zs


def make_synthetic_cylinder_gcode(
    *,
    num_layers: int = 3,
    r_out: float = 10.0,
    r_in: float = 9.56,
    cx: float = 128.0,
    cy: float = 128.0,
    retract: float = 0.5,
    absolute_e: bool = False,
    inject_ams_layer_idx: int = -1,
) -> str:
    """Generates a valid minimal Bambu/Orca-style 2-wall cylinder G-code for testing."""
    lines = [
        "; HEADER_BLOCK_START",
        "; BambuStudio 02.00.00.00",
        f"; total layer number: {num_layers}",
        "; model printing time: 1m 0s; total estimated time: 2m 0s",
        "; total filament length [mm] : 100.00",
        "; total filament volume [cm^3] : 0.24",
        "; total filament weight [g] : 0.30",
        "; HEADER_BLOCK_END",
        "; CONFIG_BLOCK_START",
        "; printer_model = Bambu Lab X1 Carbon",
        "; filament_type = PLA",
        f"; retraction_length = {retract}",
        "; retraction_speed = 30",
        "; z_hop = 0.4",
        "; travel_speed = 500",
        "; travel_acceleration = 10000",
        "; outer_wall_acceleration = 2000",
        "; inner_wall_acceleration = 3000",
        "; initial_layer_acceleration = 500",
        "; printable_area = 0x0,256x0,256x256,0x256",
        "; filament_diameter = 1.75",
        f"; use_relative_e_distances = {0 if absolute_e else 1}",
        "; CONFIG_BLOCK_END",
        "G90",
        "M82" if absolute_e else "M83",
        f"G1 X{cx:.3f} Y{cy:.3f} Z0.200 F18000",
    ]
    if retract > 0 and not absolute_e:
        lines.append(f"G1 E-{retract:g} F1800")

    n_segs = 120
    e_per_mm = 0.032
    for ly in range(num_layers):
        z = round(0.20 + ly * 0.16, 3)
        lh = 0.20 if ly == 0 else 0.16
        lines.append("; CHANGE_LAYER")
        lines.append(f"; Z_HEIGHT: {z:.3f}")
        lines.append(f"; LAYER_HEIGHT: {lh:g}")
        for role, rad, feed, lw in (
            ("Inner wall", r_in, 4800, 0.45),
            ("Outer wall", r_out, 2700, 0.42),
        ):
            if ly == inject_ams_layer_idx and role == "Outer wall":
                lines.append("M620 S0A")
                lines.append("T0")
                lines.append("M621 S0A")
            sx = cx + rad
            sy = cy
            lines.append("M204 S10000")
            lines.append(f"G1 Z{z + 0.4:.3f} F18000")
            lines.append(f"G1 X{sx:.3f} Y{sy:.3f} F30000")
            lines.append(f"G1 Z{z:.3f} F12000")
            if retract > 0 and not absolute_e:
                lines.append(f"G1 E{retract:g} F1800")
            lines.append(f"; FEATURE: {role}")
            lines.append(f"; LAYER_HEIGHT: {lh:g}")
            lines.append(f"; LINE_WIDTH: {lw:g}")
            lines.append("M204 S2000")
            step_len = (2.0 * math.pi * rad) / n_segs
            de = step_len * e_per_mm
            for k in range(1, n_segs + 1):
                ang = 2.0 * math.pi * (k / float(n_segs))
                nx = sx if k == n_segs else (cx + rad * math.cos(ang))
                ny = sy if k == n_segs else (cy + rad * math.sin(ang))
                ftok = f" F{feed}" if k == 1 else ""
                lines.append(f"G1 X{nx:.3f} Y{ny:.3f} E{de:.5f}{ftok}")
            if retract > 0 and not absolute_e:
                lines.append(f"G1 E-{retract:g} F1800")

    lines.append("; MACHINE_END_GCODE_START")
    lines.append("M106 P2 S255")
    lines.append("M84")
    return "\n".join(lines) + "\n"


class TestZeroSeamPostProcess(unittest.TestCase):
    def test_coupled_2wall_basic_and_safety_gates(self):
        raw = make_synthetic_cylinder_gcode(num_layers=3, retract=0.5)
        out, audit = zs.process_native_bambu_gcode_text(raw)
        self.assertIsNone(audit.get("skipped_reason"))
        self.assertEqual(audit["coupled_islands"], 3)
        self.assertEqual(audit["z_drops"], 0)
        self.assertEqual(audit["bambu_viewer_seam_count"], 0)
        self.assertAlmostEqual(audit["retract_end_balance"], -0.5, places=3)
        self.assertIn("M106 P2 S255", out)

    def test_m82_absolute_extrusion_auto_skip(self):
        raw = make_synthetic_cylinder_gcode(num_layers=2, absolute_e=True)
        out, audit = zs.process_native_bambu_gcode_text(raw)
        self.assertEqual(audit.get("skipped_reason"), "absolute_extrusion_M82")
        self.assertEqual(out, raw)

    def test_zero_retraction_auto_skip(self):
        raw = make_synthetic_cylinder_gcode(num_layers=2, retract=0.0)
        out, audit = zs.process_native_bambu_gcode_text(raw)
        self.assertEqual(audit.get("skipped_reason"), "retraction_disabled")
        self.assertEqual(audit["coupled_islands"], 0)

    def test_ams_toolchange_layer_passthrough(self):
        raw = make_synthetic_cylinder_gcode(num_layers=3, inject_ams_layer_idx=1)
        out, audit = zs.process_native_bambu_gcode_text(raw)
        self.assertEqual(audit["coupled_islands"], 2)
        self.assertGreaterEqual(audit["passthrough_islands"], 1)
        self.assertIn("M620 S0A", out)
        self.assertIn("M621 S0A", out)

    def test_cli_output_audit_and_idempotency(self):
        raw = make_synthetic_cylinder_gcode(num_layers=2, retract=0.5)
        with tempfile.TemporaryDirectory() as td:
            in_path = os.path.join(td, "in.gcode")
            out_path = os.path.join(td, "out.gcode")
            with open(in_path, "w", encoding="utf-8") as f:
                f.write(raw)

            proc1 = subprocess.run(
                [sys.executable, os.path.join(REPO_DIR, "zeroseam.py"), in_path, "-o", out_path, "--audit"],
                capture_output=True,
                text=True,
                check=True,
            )
            data1 = json.loads(proc1.stdout)
            self.assertEqual(data1["coupled_islands"], 2)
            self.assertEqual(data1["z_drops"], 0)
            self.assertEqual(data1["bambu_viewer_seam_count"], 0)

            with open(in_path, "r", encoding="utf-8") as f:
                self.assertEqual(f.read(), raw)

            proc2 = subprocess.run(
                [sys.executable, os.path.join(REPO_DIR, "zeroseam.py"), out_path, "--audit"],
                capture_output=True,
                text=True,
                check=True,
            )
            data2 = json.loads(proc2.stdout)
            self.assertEqual(data2["status"], "already_applied")

            # -o into a non-existent parent dir when already applied must still produce the output copy
            copy_path = os.path.join(td, "nested", "dir", "copied.gcode")
            proc3 = subprocess.run(
                [sys.executable, os.path.join(REPO_DIR, "zeroseam.py"), out_path, "-o", copy_path, "--audit"],
                capture_output=True,
                text=True,
                check=True,
            )
            self.assertTrue(os.path.isfile(copy_path))
            self.assertEqual(json.loads(proc3.stdout)["status"], "already_applied")
            with open(out_path, "rb") as f1, open(copy_path, "rb") as f2:
                self.assertEqual(f1.read(), f2.read())

    def test_legacy_marker_idempotency(self):
        raw = "; HEADER_BLOCK_START\n; V7_PURE_COUPLED_2WALL_APPLIED\n; HEADER_BLOCK_END\n"
        self.assertTrue(zs._has_applied_marker(raw))

    def test_orca_klipper_print_end_and_bed_shape(self):
        raw = make_synthetic_cylinder_gcode(num_layers=2, cx=175.0, cy=175.0, retract=0.6)
        raw = raw.replace("printable_area = 0x0,256x0,256x256,0x256", "bed_shape = 0x0,350x0,350x350,0x350")
        raw = raw.replace("; MACHINE_END_GCODE_START", "PRINT_END")
        out, audit = zs.process_native_bambu_gcode_text(raw)
        self.assertIsNone(audit.get("skipped_reason"))
        self.assertEqual(audit["coupled_islands"], 2)
        self.assertEqual(audit["z_drops"], 0)
        self.assertIn("PRINT_END", out)

    def test_prusa_format_graceful_skip(self):
        prusa = (
            "; generated by PrusaSlicer 2.8.1\n"
            "M83\n"
            ";LAYER_CHANGE\n"
            ";Z:0.2\n"
            ";TYPE:External perimeter\n"
            "G1 X10 Y10 E0.1 F1800\n"
        )
        with tempfile.TemporaryDirectory() as td:
            src = os.path.join(td, "prusa.gcode")
            dst = os.path.join(td, "sub", "prusa_out.gcode")
            with open(src, "w", encoding="utf-8", newline="") as f:
                f.write(prusa)
            proc = subprocess.run(
                [sys.executable, os.path.join(REPO_DIR, "zeroseam.py"), src, "-o", dst, "--audit"],
                capture_output=True,
                text=True,
                check=True,
            )
            info = json.loads(proc.stdout)
            self.assertEqual(info["skipped_reason"], "unsupported_gcode_format")
            with open(dst, "r", encoding="utf-8", newline="") as f:
                self.assertEqual(f.read(), prusa)

    def test_crlf_preserved(self):
        raw_crlf = make_synthetic_cylinder_gcode(num_layers=2, retract=0.5).replace("\n", "\r\n")
        out, audit = zs.process_native_bambu_gcode_text(raw_crlf)
        self.assertEqual(audit["coupled_islands"], 2)
        self.assertIn("\r\n", out)
        self.assertNotIn("\n", out.replace("\r\n", ""))

    def test_gcode_3mf_and_unsliced_3mf(self):
        raw = make_synthetic_cylinder_gcode(num_layers=2, retract=0.5).replace(
            "printer_model = Bambu Lab X1 Carbon", "printer_model = Bambu Lab P2S"
        )
        slice_info = (
            '<?xml version="1.0" encoding="UTF-8"?><config><plate>'
            '<metadata key="index" value="1"/>'
            '<metadata key="printer_model_id" value=""/>'
            '<metadata key="weight" value="1.00"/>'
            '<filament id="1" used_m="0.10" used_g="1.00"/>'
            "</plate></config>"
        )
        with tempfile.TemporaryDirectory() as td:
            in_3mf = os.path.join(td, "plate.gcode.3mf")
            out_3mf = os.path.join(td, "out", "plate_zs.gcode.3mf")
            with zipfile.ZipFile(in_3mf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                zf.writestr("Metadata/model_settings.config", "<config/>")
                zf.writestr("Metadata/slice_info.config", slice_info)
                zf.writestr("Metadata/plate_1.gcode", raw.encode("utf-8"))
                zf.writestr("Metadata/plate_1.gcode.md5", b"OLDMD5")

            proc = subprocess.run(
                [
                    sys.executable,
                    os.path.join(REPO_DIR, "zeroseam.py"),
                    in_3mf,
                    "-o",
                    out_3mf,
                    "--flush-schedule=0.3:0.0:0.0,99:0.02:0.03",
                    "--audit",
                ],
                capture_output=True,
                text=True,
                check=True,
            )
            info = json.loads(proc.stdout)
            self.assertEqual(info["format"], "gcode.3mf")
            self.assertEqual(info["coupled_islands"], 2)
            with zipfile.ZipFile(out_3mf, "r") as zf:
                names = zf.namelist()
                self.assertLess(names.index("Metadata/model_settings.config"), names.index("Metadata/slice_info.config"))
                gc_bytes = zf.read("Metadata/plate_1.gcode")
                self.assertEqual(hashlib.md5(gc_bytes).hexdigest().upper(), zf.read("Metadata/plate_1.gcode.md5").decode("ascii"))
                self.assertIn(b"; ZEROSEAM_APPLIED", gc_bytes[:4000])
                self.assertIn('key="printer_model_id" value="N7"', zf.read("Metadata/slice_info.config").decode("utf-8"))

            unsliced = os.path.join(td, "geometry_only.3mf")
            with zipfile.ZipFile(unsliced, "w") as zf:
                zf.writestr("3D/3dmodel.model", "<model/>")
            proc_u = subprocess.run(
                [sys.executable, os.path.join(REPO_DIR, "zeroseam.py"), unsliced],
                capture_output=True,
                text=True,
            )
            self.assertEqual(proc_u.returncode, 2)
            self.assertIn("does not contain sliced G-code", proc_u.stderr)

    def test_no_compile_syntax_warnings(self):
        for fn in ("zeroseam.py", "gcode_core.py"):
            full = os.path.join(REPO_DIR, fn)
            with open(full, "r", encoding="utf-8") as f:
                src = f.read()
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", SyntaxWarning)
                compile(src, full, "exec")
            self.assertEqual(caught, [], f"SyntaxWarning in {fn}: {[str(w.message) for w in caught]}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
