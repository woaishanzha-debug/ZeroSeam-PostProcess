#!/usr/bin/env python3
r"""
zeroseam.py — Coupled 2-Wall Volumetric-Conserving Zero-Z-Seam Post-Processor
=============================================================================
Standalone post-processing script for Bambu Studio and OrcaSlicer
(Bambu Lab, Voron/Klipper, and Marlin profiles using Bambu/Orca layer markers).
Requires Python 3.9+ standard library only (zero third-party dependencies).

How it works:
  - Leaves all non-wall paths (infill, top/bottom surfaces, bridges, supports,
    brims/skirts, single-wall islands) and native slicer parameters untouched by default.
  - Rewrites topologically paired closed Inner wall + Outer wall loops into a
    single continuous C2 quintic-smoothstep coupled handoff with exact per-step
    volumetric mass conservation:
        de_A(k) + de_C(k) + de_D(k) === ds_in_k * e_in + dsig_step * e_out
  - Enforces built-in hardware safety gates: auto-skips unsupported formats
    (e.g. PrusaSlicer), M82 absolute extrusion, and disabled retraction; passes
    through AMS/tool-change/pause/G91/G10 layers; verifies zero Z-drops and exact
    retraction balance before writing output.

Usage (Slicer Post-Processing Script — use full interpreter path):
  macOS/Linux: "/usr/bin/python3" "/path/to/ZeroSeam-PostProcess/zeroseam.py"
  Windows:     "C:\Path\To\python.exe" "C:\Path\To\ZeroSeam-PostProcess\zeroseam.py"

Usage (Standalone CLI — supports .gcode and sliced .gcode.3mf):
  python3 zeroseam.py input.gcode -o output_zeroseam.gcode --audit
  python3 zeroseam.py model.gcode.3mf -o model_zeroseam.gcode.3mf --audit
"""

from __future__ import annotations

__version__ = "0.1.0-beta"

import argparse
import bisect
import hashlib
import json
import math
import os
import re
import sys
import zipfile
from collections import OrderedDict
from typing import Dict, List, Optional, Set, Tuple

WORKSPACE_DIR = os.path.dirname(os.path.abspath(__file__))
if WORKSPACE_DIR not in sys.path:
    sys.path.insert(0, WORKSPACE_DIR)

import gcode_core as bs

GOLDEN_ANGLE_RAD = 2.399963229728653
APPLIED_MARKER = "; ZEROSEAM_APPLIED"
APPLIED_MARKERS = (APPLIED_MARKER, "; V7_PURE_COUPLED_2WALL_APPLIED")


def _has_applied_marker(gcode_text: str) -> bool:
    head = gcode_text[:4000]
    return any(m in head for m in APPLIED_MARKERS)

RE_AUX_P2_P10_NONZERO = re.compile(r"(\bM106\s+P(?:2|10)\s+S)(?!0(?:\.0+)?(?:\s|$))[0-9.]+")
RE_M106_P = re.compile(r"\bP(\d+)\b")
RE_M106_S = re.compile(r"\bS([0-9.]+)\b")
RE_M204_VAL = re.compile(r"\b[SP]([0-9.]+)\b")
RE_TOOL_CMD = re.compile(r"^T\d+\b")
RE_UNSAFE_LAYER_CMD = re.compile(r"^(?:M600|M620|M621|M628|M629|M82|G91|G10|G11)\b")
RE_CTRL_GENERAL_CMD = re.compile(r"^(?:M104|M109|M140|M190|M141|M191|M900|M1003|M981|M73)\b")
RE_AUX_FAN_ANY = re.compile(r"^M106\s+P(?:2|3|10)\b")
RE_MOTION_CMD = re.compile(r"^(G[0-3])\b")
RE_IJ_PARAM = re.compile(r"\b[IJ][-+]?[0-9.]")


def s5(t: float) -> float:
    """五次平滑阶跃函数: S5(0)=S5'(0)=S5''(0)=0, S5(1)=1, S5'(1)=S5''(1)=0。"""
    t = max(0.0, min(1.0, t))
    return (t ** 3) * (10.0 - 15.0 * t + 6.0 * t * t)


def _strip_gcode_comment(ln: str) -> str:
    """去除分号后的注释并返回首尾裁剪后的纯指令段。"""
    semi = ln.find(";")
    return (ln[:semi] if semi >= 0 else ln).strip()


def _clamp_aux_fan_line(ln: str) -> str:
    """仅改写指令段中的 M106 P2/P10 非零转速为 0，原样保留通道号（P2/P10）与分号后注释。"""
    semi = ln.find(";")
    code = ln[:semi] if semi >= 0 else ln
    comment = ln[semi:] if semi >= 0 else ""
    new_code = RE_AUX_P2_P10_NONZERO.sub(r"\g<1>0", code)
    return new_code + comment


def _clamp_aux_fan_block(text: str) -> str:
    """逐行安全压零文本块内的 M106 P2/P10 非零指令，保留换行风格与注释。"""
    if "M106" not in text:
        return text
    return "".join(
        _clamp_aux_fan_line(part) if "M106" in part else part
        for part in text.splitlines(keepends=True)
    )


def _parse_part_fan_s(code: str) -> Optional[int]:
    """解析模型冷却主风扇转速（M106 / M106 P0 / M107）；辅扇/排风或非风扇行返回 None。"""
    if code.startswith("M106") and (len(code) == 4 or code[4].isspace()):
        pm = RE_M106_P.search(code[4:])
        if pm is not None and pm.group(1) != "0":
            return None
        sm = RE_M106_S.search(code[4:])
        if sm is not None:
            return int(round(float(sm.group(1))))
        return None
    if code.startswith("M107") and (len(code) == 4 or code[4].isspace()):
        pm = RE_M106_P.search(code[4:])
        if pm is not None and pm.group(1) != "0":
            return None
        return 0
    return None


def _parse_m204_accel(code: str) -> Optional[float]:
    """解析 comment-stripped M204 中的目标加速度值。"""
    if code.startswith("M204") and (len(code) == 4 or code[4].isspace()):
        m = RE_M204_VAL.search(code[4:])
        if m is not None:
            return float(m.group(1))
    return None


def _clean_lh_for_role(val: float, fallback: float, role: str = "") -> float:
    """保留原生有效层高；过滤 Bridge 虚高层高，同时兼容大喷嘴（>0.36mm）原生层高。"""
    if role == "Bridge":
        return bs._clean_extrusion_lh(val, fallback)
    if val >= 0.038 and val <= max(0.36, fallback + 0.12):
        for ref in (0.08, 0.12, 0.16, 0.2, 0.24, 0.28, 0.32, 0.36, 0.4):
            if abs(val - ref) < 1e-4:
                return ref
        return round(val, 6)
    return bs._clean_extrusion_lh(fallback, fallback if fallback >= 0.038 else 0.16)


def _extract_config_block(raw_gcode: str) -> str:
    """提取全部 `; CONFIG_BLOCK_START .. ; CONFIG_BLOCK_END` 区块（兼容头置或尾置），缺失时退回大窗口。"""
    blocks: List[str] = []
    pos = 0
    start_tag = "; CONFIG_BLOCK_START"
    end_tag = "; CONFIG_BLOCK_END"
    while True:
        s_idx = raw_gcode.find(start_tag, pos)
        if s_idx < 0:
            break
        e_idx = raw_gcode.find(end_tag, s_idx)
        if e_idx < 0:
            blocks.append(raw_gcode[s_idx : s_idx + 120000])
            break
        blocks.append(raw_gcode[s_idx : e_idx + len(end_tag)])
        pos = e_idx + len(end_tag)
    if blocks:
        return "\n".join(blocks)
    if len(raw_gcode) <= 200000:
        return raw_gcode
    return raw_gcode[:120000] + "\n" + raw_gcode[-80000:]


def _cfg_get_str(cfg_block: str, key: str) -> Optional[str]:
    m = re.search(rf"^;\s*{re.escape(key)}\s*=\s*(.+?)\s*$", cfg_block, flags=re.M)
    return m.group(1).strip() if m else None


def _cfg_get_first_float(cfg_block: str, key: str) -> Optional[float]:
    raw = _cfg_get_str(cfg_block, key)
    if not raw:
        return None
    token = re.split(r"[,;]", raw, maxsplit=1)[0].strip().strip('"').strip("'").rstrip("%")
    if not token or token.lower() == "nil":
        return None
    try:
        return float(token)
    except ValueError:
        return None


def _has_negative_pure_e_retract(raw_gcode: str) -> bool:
    """判断核心打印区内是否真实存在纯 E 负向回抽指令。"""
    c_start = raw_gcode.find("; CHANGE_LAYER")
    c_end = raw_gcode.rfind("; MACHINE_END_GCODE_START")
    slice_txt = raw_gcode[c_start if c_start >= 0 else 0 : c_end if c_end > c_start else len(raw_gcode)]
    for ln in slice_txt.splitlines():
        code = _strip_gcode_comment(ln)
        if not code:
            continue
        is_p, ev = bs._is_pure_e_cmd(code)
        if is_p and ev < -0.02:
            return True
    return False


def _detect_silk_and_p2s(raw_gcode: str) -> Tuple[bool, bool]:
    """从完整 CONFIG_BLOCK 或 Bambu 环境变量识别是否为 P2S 机型与 Silk 丝绸耗材。"""
    cfg_block = _extract_config_block(raw_gcode)
    env_model = os.environ.get("SLIC3R_PRINTER_MODEL", "")
    env_fil = (
        os.environ.get("SLIC3R_FILAMENT_SETTINGS_ID", "")
        + " "
        + os.environ.get("SLIC3R_FILAMENT_TYPE", "")
    )
    is_p2s = ("p2s" in env_model.lower()) or bool(
        re.search(r"^;\s*(?:printer_model|machine_model|printer_settings_id)\s*=\s*.*\bP2S\b", cfg_block, re.I | re.M)
    )
    is_silk = ("silk" in env_fil.lower()) or bool(
        re.search(r"^;\s*(?:filament_settings_id|filament_type)\s*=\s*.*Silk", cfg_block, re.I | re.M)
    )
    return is_p2s, is_silk


def _parse_bed_bounds(cfg_block: str) -> Tuple[float, float, float, float]:
    raw = _cfg_get_str(cfg_block, "printable_area") or _cfg_get_str(cfg_block, "bed_shape")
    if raw:
        xs: List[float] = []
        ys: List[float] = []
        for pair in re.split(r"[,;\s]+", raw.strip()):
            if "x" not in pair.lower():
                continue
            parts = pair.lower().split("x", 1)
            try:
                xs.append(float(parts[0]))
                ys.append(float(parts[1]))
            except ValueError:
                continue
        if xs and ys and max(xs) > min(xs) + 10.0 and max(ys) > min(ys) + 10.0:
            return (min(xs), min(ys), max(xs), max(ys))
    return (0.0, 0.0, 256.0, 256.0)


def _parse_native_slicer_config(raw_gcode: str) -> dict:
    """读取完整 CONFIG_BLOCK 中的关键原生切片与运动学参数。"""
    cfg_block = _extract_config_block(raw_gcode)
    is_p2s, is_silk = _detect_silk_and_p2s(raw_gcode)

    cfg_ret = _cfg_get_first_float(cfg_block, "filament_retraction_length")
    if cfg_ret is None:
        cfg_ret = _cfg_get_first_float(cfg_block, "retraction_length")
    if cfg_ret is None:
        cfg_ret = _cfg_get_first_float(cfg_block, "retract_length")

    if cfg_ret is not None and cfg_ret <= 1e-6:
        retract_dist = 0.0
    elif _has_negative_pure_e_retract(raw_gcode):
        fb = cfg_ret if (cfg_ret is not None and cfg_ret > 1e-6) else 0.80
        retract_dist = bs.infer_retract_dist_from_gcode(raw_gcode, fallback=fb)
    elif cfg_ret is not None:
        retract_dist = max(0.0, cfg_ret)
    else:
        retract_dist = 0.0

    restart_extra = _cfg_get_first_float(cfg_block, "filament_retract_restart_extra")
    if restart_extra is None:
        restart_extra = _cfg_get_first_float(cfg_block, "retract_restart_extra")
    restart_extra = float(restart_extra) if restart_extra is not None else 0.0

    ret_spd_mms = _cfg_get_first_float(cfg_block, "filament_retraction_speed")
    if ret_spd_mms is None:
        ret_spd_mms = _cfg_get_first_float(cfg_block, "retraction_speed")
    if ret_spd_mms is None:
        ret_spd_mms = _cfg_get_first_float(cfg_block, "retract_speed")
    retract_speed_f = max(300.0, min(9000.0, (ret_spd_mms if (ret_spd_mms and ret_spd_mms > 0) else 30.0) * 60.0))

    deret_spd_mms = _cfg_get_first_float(cfg_block, "filament_deretraction_speed")
    if deret_spd_mms is None:
        deret_spd_mms = _cfg_get_first_float(cfg_block, "deretraction_speed")
    deretract_speed_f = (
        max(300.0, min(9000.0, deret_spd_mms * 60.0))
        if (deret_spd_mms is not None and deret_spd_mms > 0.0)
        else retract_speed_f
    )

    z_hop = _cfg_get_first_float(cfg_block, "filament_z_hop")
    if z_hop is None:
        z_hop = _cfg_get_first_float(cfg_block, "z_hop")
    z_hop = max(0.0, min(5.0, z_hop)) if z_hop is not None else 0.20

    travel_spd_mms = _cfg_get_first_float(cfg_block, "travel_speed")
    travel_speed_f = (
        max(1800.0, min(60000.0, travel_spd_mms * 60.0))
        if (travel_spd_mms is not None and travel_spd_mms > 0.0)
        else 30000.0
    )

    z_spd_mms = _cfg_get_first_float(cfg_block, "travel_speed_z")
    z_hop_up_f = (
        max(300.0, min(24000.0, z_spd_mms * 60.0))
        if (z_spd_mms is not None and z_spd_mms > 0.0)
        else 18000.0
    )
    z_hop_dn_f = min(z_hop_up_f, 12000.0)

    travel_accel = _cfg_get_first_float(cfg_block, "travel_acceleration")
    travel_accel = max(500.0, min(30000.0, travel_accel)) if (travel_accel and travel_accel > 0) else 10000.0

    init_accel = _cfg_get_first_float(cfg_block, "initial_layer_acceleration")
    init_accel = max(100.0, min(20000.0, init_accel)) if (init_accel and init_accel > 0) else 500.0

    outer_accel = _cfg_get_first_float(cfg_block, "outer_wall_acceleration")
    outer_accel = max(200.0, min(20000.0, outer_accel)) if (outer_accel and outer_accel > 0) else 2000.0

    inner_accel = _cfg_get_first_float(cfg_block, "inner_wall_acceleration")
    inner_accel = max(200.0, min(25000.0, inner_accel)) if (inner_accel and inner_accel > 0) else 3000.0

    fil_diam = _cfg_get_first_float(cfg_block, "filament_diameter")
    fil_diam = fil_diam if (fil_diam is not None and 0.5 <= fil_diam <= 4.0) else 1.75

    use_rel_e = _cfg_get_str(cfg_block, "use_relative_e_distances")
    return {
        "is_p2s": is_p2s,
        "is_silk": is_silk,
        "retract_dist": retract_dist,
        "retract_restart_extra": restart_extra,
        "retract_speed_f": retract_speed_f,
        "deretract_speed_f": deretract_speed_f,
        "z_hop": z_hop,
        "z_hop_up_f": z_hop_up_f,
        "z_hop_dn_f": z_hop_dn_f,
        "travel_speed_f": travel_speed_f,
        "travel_accel": travel_accel,
        "initial_layer_accel": init_accel,
        "outer_wall_accel": outer_accel,
        "inner_wall_accel": inner_accel,
        "filament_diameter": fil_diam,
        "bed_bounds": _parse_bed_bounds(cfg_block),
        "cfg_relative_e": None if use_rel_e is None else (use_rel_e.strip() != "0"),
    }


def _detect_absolute_extrusion_core(start_macro: str, cfg_relative_e: Optional[bool]) -> bool:
    """判断进入核心切片区时的挤出模式是否为 M82 绝对挤出。"""
    mode_abs: Optional[bool] = None
    for ln in start_macro.splitlines():
        code = _strip_gcode_comment(ln)
        if not code:
            continue
        if code.startswith("M82") and (len(code) == 3 or code[3].isspace()):
            mode_abs = True
        elif code.startswith("M83") and (len(code) == 3 or code[3].isspace()):
            mode_abs = False
    if mode_abs is not None:
        return mode_abs
    if cfg_relative_e is False:
        return True
    return False


def _layer_has_unsafe_commands(lines: List[str], layer_z: Optional[float] = None) -> bool:
    """检测层内是否含 AMS 换料、暂停、绝对挤出、相对定位、固件回抽或跨 Z 顺序子层 `; Z_HEIGHT:`。"""
    for ln in lines:
        if layer_z is not None:
            st = ln.strip()
            if st.startswith("; Z_HEIGHT:"):
                try:
                    if abs(float(st.split(":", 1)[1].strip()) - layer_z) > 0.01:
                        return True
                except ValueError:
                    pass
        code = _strip_gcode_comment(ln)
        if not code:
            continue
        if RE_UNSAFE_LAYER_CMD.match(code) or RE_TOOL_CMD.match(code):
            return True
    return False


def _segs_attr_compatible(a: bs.GSeg, b: bs.GSeg) -> bool:
    """仅当角色、风扇、线宽、层高与加速度一致时才允许合并超短微段。"""
    return (
        a.role == b.role
        and a.fan_s == b.fan_s
        and abs(a.lw - b.lw) <= 1e-3
        and abs(a.lh - b.lh) <= 1e-4
        and abs(a.accel - b.accel) <= 1.0
    )


def _coalesce_micro_end_segs(segs: List[bs.GSeg], min_len: float = 0.055) -> List[bs.GSeg]:
    """合并子链首尾属性兼容且长度 <0.055mm 的超短微段，严格 100% 守恒 de 且不跨属性边界。"""
    if len(segs) < 2:
        return segs
    out_s = list(segs)
    while len(out_s) >= 2 and math.hypot(out_s[0].x1 - out_s[0].x0, out_s[0].y1 - out_s[0].y0) < min_len:
        s0, s1 = out_s[0], out_s[1]
        if not _segs_attr_compatible(s0, s1):
            break
        out_s[1] = bs.GSeg(
            x0=s0.x0, y0=s0.y0, x1=s1.x1, y1=s1.y1,
            de=s0.de + s1.de, f=s1.f, role=s1.role, lw=s1.lw,
            accel=s1.accel, fan_s=s1.fan_s, lh=s1.lh,
        )
        out_s.pop(0)
    while len(out_s) >= 2 and math.hypot(out_s[-1].x1 - out_s[-1].x0, out_s[-1].y1 - out_s[-1].y0) < min_len:
        sp, sl = out_s[-2], out_s[-1]
        if not _segs_attr_compatible(sp, sl):
            break
        out_s[-2] = bs.GSeg(
            x0=sp.x0, y0=sp.y0, x1=sl.x1, y1=sl.y1,
            de=sp.de + sl.de, f=sp.f, role=sp.role, lw=sp.lw,
            accel=sp.accel, fan_s=sp.fan_s, lh=sp.lh,
        )
        out_s.pop()
    return out_s


def _loop_inside_poly(pts: List[Tuple[float, float]], container: List[Tuple[float, float]]) -> bool:
    """多点投票判定闭合环 pts 是否位于 container 内，避开单顶点恰好压边导致的射线法翻转。"""
    n = len(pts)
    if n == 0 or len(container) < 3:
        return False
    step = max(1, n // 5)
    cands: List[Tuple[float, float]] = [pts[i] for i in range(0, n, step)][:5]
    inside = 0
    tested = 0
    for p in cands:
        if bs._min_dist_to_poly(p, container) > 1e-4:
            tested += 1
            if bs._point_in_poly(p, container):
                inside += 1
    if tested == 0:
        for i in range(0, n, step):
            a = pts[i]
            b = pts[(i + 1) % n]
            mid = (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]))
            if bs._min_dist_to_poly(mid, container) > 1e-4:
                tested += 1
                if bs._point_in_poly(mid, container):
                    inside += 1
                if tested >= 5:
                    break
    if tested == 0:
        return bs._point_in_poly(pts[0], container)
    return inside * 2 > tested


def _segs_intersect(
    a: Tuple[float, float],
    b: Tuple[float, float],
    c: Tuple[float, float],
    d: Tuple[float, float],
) -> bool:
    """判定闭线段 ab 与 cd 是否相交（含快速包围盒剔除）。"""
    if max(a[0], b[0]) < min(c[0], d[0]) or max(c[0], d[0]) < min(a[0], b[0]):
        return False
    if max(a[1], b[1]) < min(c[1], d[1]) or max(c[1], d[1]) < min(a[1], b[1]):
        return False

    def _orient(p: Tuple[float, float], q: Tuple[float, float], r: Tuple[float, float]) -> float:
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    o1 = _orient(a, b, c)
    o2 = _orient(a, b, d)
    o3 = _orient(c, d, a)
    o4 = _orient(c, d, b)
    return (o1 * o2 < 0.0) and (o3 * o4 < 0.0)


def _seg_hits_poly(a: Tuple[float, float], b: Tuple[float, float], poly: List[Tuple[float, float]]) -> bool:
    if len(poly) < 3:
        return False
    mid = (0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]))
    if bs._point_in_poly(mid, poly):
        return True
    n = len(poly)
    for i in range(n):
        if _segs_intersect(a, b, poly[i], poly[(i + 1) % n]):
            return True
    return False


def _pt_in_bed(pt: Tuple[float, float], bed_bounds: Tuple[float, float, float, float], margin: float = 0.5) -> bool:
    return (
        bed_bounds[0] + margin <= pt[0] <= bed_bounds[2] - margin
        and bed_bounds[1] + margin <= pt[1] <= bed_bounds[3] - margin
    )


def _route_travel_safe(
    p0: Tuple[float, float],
    p1: Tuple[float, float],
    hole_polys: List[List[Tuple[float, float]]],
    bed_bounds: Tuple[float, float, float, float],
    clearance: float = 0.45,
) -> List[Tuple[float, float]]:
    """
    多孔迭代绕障空驶规划（使用包围盒中心替代顶点均值，并做床面边界与路径长度校验）。
    若绕行点越出打印床、落入其他孔内或经 4 轮仍受阻，安全退回直线 Z-hop 空驶 `[p1]`。
    """
    direct_d = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
    if not hole_polys or direct_d < 1.0:
        return [p1]

    pts = [p0, p1]
    hole_circles: List[Tuple[float, float, float, List[Tuple[float, float]]]] = []
    for hp in hole_polys:
        if len(hp) < 3:
            continue
        xs = [p[0] for p in hp]
        ys = [p[1] for p in hp]
        hx = 0.5 * (min(xs) + max(xs))
        hy = 0.5 * (min(ys) + max(ys))
        hr = max(math.hypot(p[0] - hx, p[1] - hy) for p in hp)
        hole_circles.append((hx, hy, hr, hp))
    if not hole_circles:
        return [p1]

    max_path_len = 3.5 * direct_d + 20.0
    for _ in range(4):
        if len(pts) >= 8:
            break
        inserted = False
        for seg_i in range(len(pts) - 1):
            a, b = pts[seg_i], pts[seg_i + 1]
            ab_len = math.hypot(b[0] - a[0], b[1] - a[1])
            if ab_len < 0.8:
                continue
            tx = (b[0] - a[0]) / ab_len
            ty = (b[1] - a[1]) / ab_len
            for hx, hy, hr, hp in hole_circles:
                if bs._point_in_poly(a, hp) or bs._point_in_poly(b, hp):
                    continue
                if not _seg_hits_poly(a, b, hp):
                    continue
                r_det = hr + clearance
                best_cand: Optional[Tuple[float, float]] = None
                best_len = 1e18
                for sgn in (1.0, -1.0):
                    cand = (hx - sgn * ty * r_det, hy + sgn * tx * r_det)
                    if not _pt_in_bed(cand, bed_bounds):
                        continue
                    if any(bs._point_in_poly(cand, ohp) for _, _, _, ohp in hole_circles):
                        continue
                    clen = math.hypot(cand[0] - a[0], cand[1] - a[1]) + math.hypot(b[0] - cand[0], b[1] - cand[1])
                    if clen < best_len:
                        best_len = clen
                        best_cand = cand
                if best_cand is None:
                    return [p1]
                pts.insert(seg_i + 1, best_cand)
                inserted = True
                break
            if inserted:
                break
        if not inserted:
            break

    total_len = sum(math.hypot(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1]) for i in range(len(pts) - 1))
    if total_len > max_path_len:
        return [p1]
    for i in range(len(pts) - 1):
        a, b = pts[i], pts[i + 1]
        for _, _, _, hp in hole_circles:
            if bs._point_in_poly(a, hp) or bs._point_in_poly(b, hp):
                continue
            if _seg_hits_poly(a, b, hp):
                return [p1]
    return pts[1:]


def _interp_piecewise(u: float, u_knots: List[float], s_knots: List[float]) -> float:
    """在严格单调节点表 u_knots ∈ [0, 1] 上对 s_knots 做分段线性插值。"""
    if u <= u_knots[0]:
        return s_knots[0]
    if u >= u_knots[-1]:
        return s_knots[-1]
    hi = bisect.bisect_right(u_knots, u)
    hi = max(1, min(len(u_knots) - 1, hi))
    lo = hi - 1
    du = u_knots[hi] - u_knots[lo]
    if du <= 1e-12:
        return s_knots[lo]
    t = (u - u_knots[lo]) / du
    return s_knots[lo] + t * (s_knots[hi] - s_knots[lo])


def _validate_and_project_handoff(
    o_samp_0: bs._ClosedLoopSampler,
    ic_segs: List[bs.GSeg],
    *,
    s_anchor: float,
    is_hole_shell: bool,
    outer_poly: List[Tuple[float, float]],
    parent_poly: Optional[List[Tuple[float, float]]],
    hole_polys: List[List[Tuple[float, float]]],
    max_kiss_len: float = 6.50,
) -> Optional[dict]:
    """
    在外壁候选锚点 s_anchor 处对候选内壁执行严格拓扑包含 + 转向角门禁 + 换道/擦嘴全窗口法向投影校验，
    并保存真实单调投影节点表 `(proj_u_knots, proj_s_knots)` 供耦合器逐微步计算局部雅可比。
    """
    p_out = o_samp_0.perim
    if p_out < 8.0 or not ic_segs:
        return None

    o_area = o_samp_0.signed_area
    i_use = list(ic_segs)
    i_pts_raw = [(s.x0, s.y0) for s in i_use]
    if bs._poly_signed_area(i_pts_raw) * o_area < 0.0:
        i_use = bs._reverse_chain_segs(i_use)
        i_pts_raw = [(s.x0, s.y0) for s in i_use]

    # 1. 多点拓扑包含关系校验
    if not is_hole_shell:
        if not _loop_inside_poly(i_pts_raw, outer_poly):
            return None
        if any(_loop_inside_poly(i_pts_raw, hp) for hp in hole_polys):
            return None
    else:
        if not _loop_inside_poly(outer_poly, i_pts_raw):
            return None
        if parent_poly is not None and not _loop_inside_poly(i_pts_raw, parent_poly):
            return None

    i_samp_0 = bs._ClosedLoopSampler(i_use)
    p_in = i_samp_0.perim
    if p_in < 5.5:
        return None

    s_anc_mod = s_anchor % p_out
    o_rot = o_samp_0.extract_subchain(s_anc_mod, s_anc_mod + p_out)
    o_samp = bs._ClosedLoopSampler(o_rot)

    ox0, oy0, _, _, _, _, lw_out_0, _ = o_samp.eval_at(0.0)
    lw_in_0 = i_samp_0.eval_at(0.0)[6]
    max_wall_gap = max(1.15, 1.45 * (lw_out_0 + lw_in_0))

    # 2. 锚点紧邻该内壁
    _, _, si0_raw, d0 = i_samp_0.closest_arc_near((ox0, oy0), s_hint=None)
    if not (0.12 <= d0 <= max_wall_gap):
        return None

    i_rot = i_samp_0.extract_subchain(si0_raw, si0_raw + p_in)
    i_samp = bs._ClosedLoopSampler(i_rot)
    l_wipe = min(0.65, 0.08 * p_in)

    def _in_wall_annulus(mx: float, my: float) -> bool:
        if not is_hole_shell:
            if not bs._point_in_poly((mx, my), outer_poly):
                return False
            if any(bs._point_in_poly((mx, my), hp) for hp in hole_polys):
                return False
            return True
        if bs._point_in_poly((mx, my), outer_poly):
            return False
        if parent_poly is not None and not bs._point_in_poly((mx, my), parent_poly):
            return False
        if any(bs._point_in_poly((mx, my), hp) for hp in hole_polys):
            return False
        return True

    # 3. 自适应换道窗口寻优（含全档位转向角门禁与最小斜跨纵横比保护；默认优选 6.50mm 缓角切入，遇急弯自动逐档回退）
    kiss_cap = max(1.20, min(8.50, max_kiss_len))
    min_kiss_len = max(0.90, 2.2 * d0)
    max_perim_cap = 0.15 * min(p_out, p_in)
    cand_windows: List[float] = []
    for raw_l in (kiss_cap, 5.00, 3.60, 2.60, 1.60):
        if raw_l > kiss_cap + 1e-6:
            continue
        lc = min(raw_l, max_perim_cap)
        if lc >= min_kiss_len and (not cand_windows or abs(lc - cand_windows[-1]) > 0.08):
            cand_windows.append(lc)
    if not cand_windows:
        return None

    for l_kiss in cand_windows:
        turn_limit = 30.0 if l_kiss > 4.20 else (38.0 if l_kiss > 2.65 else 50.0)
        turn_win = min(2.4 if l_kiss > 2.65 else 1.6, 0.5 * l_kiss)
        n_turn = max(7, int(math.ceil(l_kiss / 0.60)) + 1)
        max_turn = max(
            o_samp.turn_angle_deg(p_out - l_kiss * (qt / float(n_turn - 1)), window=turn_win)
            for qt in range(n_turn)
        )
        if max_turn > turn_limit:
            continue

        n_chk = max(8, int(math.ceil(l_kiss / 0.35)))
        step_mag = l_kiss / float(n_chk)
        prev_s_rel = 0.0
        max_d_seen = d0
        rev_pairs: List[Tuple[float, float]] = [(1.0, 0.0)]
        proj_ok = True
        for q in range(1, n_chk + 1):
            u_q = 1.0 - (q / float(n_chk))
            sig_rel = -l_kiss * (q / float(n_chk))
            ox_q, oy_q = o_samp.eval_at(p_out + sig_rel)[:2]
            ix_q, iy_q, s_unw, d_q = i_samp.closest_arc_near(
                (ox_q, oy_q),
                s_hint=prev_s_rel - step_mag,
                half_win=max(1.25, 2.5 * step_mag),
            )
            ds_step_in = prev_s_rel - s_unw
            step_jac = ds_step_in / step_mag
            if not (0.12 <= d_q <= max_wall_gap) or ds_step_in <= 1e-3 or not (0.25 <= step_jac <= 2.20):
                proj_ok = False
                break
            if not _in_wall_annulus(0.5 * (ox_q + ix_q), 0.5 * (oy_q + iy_q)):
                proj_ok = False
                break
            rev_pairs.append((u_q, s_unw))
            prev_s_rel = s_unw
            if d_q > max_d_seen:
                max_d_seen = d_q
        if not proj_ok:
            continue

        l_kiss_in = -prev_s_rel
        jac_loc = l_kiss_in / l_kiss
        if not (0.40 <= jac_loc <= 1.65) or l_kiss_in >= 0.45 * p_in:
            continue

        # 4. 校验正向擦嘴窗口 [0, +l_wipe]
        prev_w_rel = 0.0
        wipe_ok = True
        for qw in (1, 2, 3):
            sig_w = l_wipe * (qw / 3.0)
            ox_w, oy_w = o_samp.eval_at(sig_w)[:2]
            step_w = l_wipe / 3.0
            ix_w, iy_w, sw_unw, dw = i_samp.closest_arc_near(
                (ox_w, oy_w),
                s_hint=prev_w_rel + step_w * jac_loc,
                half_win=max(1.0, 2.5 * step_w),
            )
            if not (0.12 <= dw <= max_wall_gap) or not _in_wall_annulus(0.5 * (ox_w + ix_w), 0.5 * (oy_w + iy_w)):
                wipe_ok = False
                break
            prev_w_rel = sw_unw
            if dw > max_d_seen:
                max_d_seen = dw
        if not wipe_ok:
            continue

        rev_pairs.reverse()
        return {
            "o_samp": o_samp,
            "i_samp": i_samp,
            "p_out": p_out,
            "p_in": p_in,
            "l_kiss": l_kiss,
            "l_kiss_in": l_kiss_in,
            "l_wipe": l_wipe,
            "jac_loc": jac_loc,
            "proj_u_knots": [pt[0] for pt in rev_pairs],
            "proj_s_knots": [pt[1] for pt in rev_pairs],
            "max_wall_gap": max_wall_gap,
            "d0": d0,
            "max_d": max_d_seen,
        }

    return None


def _parse_flush_schedule(spec: str) -> List[Tuple[float, float, float]]:
    """解析分段共面标定表，格式如 `4:0:0,8:0.03:0.04,12:0.05:0.06,16:0.07:0.08,999:0.095:0.10`。"""
    out: List[Tuple[float, float, float]] = []
    for item in spec.split(","):
        tok = item.strip()
        if not tok:
            continue
        parts = [p.strip() for p in tok.split(":")]
        if len(parts) != 3:
            raise ValueError(f"Invalid --flush-schedule segment: {tok!r} (expected z_max:flush_mm:boost)")
        z_max = float(parts[0])
        flush_mm = max(-0.12, min(0.12, float(parts[1])))
        boost = max(-0.15, min(0.20, float(parts[2])))
        out.append((z_max, flush_mm, boost))
    out.sort(key=lambda x: x[0])
    return out


def _emit_coupled_2wall_island_arbitrary(
    proj: dict,
    *,
    z_val: float,
    lh_val: float,
    is_first_layer: bool,
    is_hole_shell: bool,
    parent_poly: Optional[List[Tuple[float, float]]],
    retract_dist: float,
    retract_restart_extra: float,
    init_live_ret_bal: float,
    retract_speed_f: float,
    deretract_speed_f: float,
    z_hop: float,
    z_hop_up_f: float,
    z_hop_dn_f: float,
    travel_speed_f: float,
    travel_accel: float,
    initial_layer_accel: float,
    outer_wall_accel: float,
    inner_wall_accel: float,
    local_holes: List[List[Tuple[float, float]]],
    travel_hole_polys: List[List[Tuple[float, float]]],
    bed_bounds: Tuple[float, float, float, float],
    cur_xy: Tuple[float, float],
    init_fan_s: int,
    first_move_in_layer: bool,
    hop_z: float,
    planar_z: bool = True,
    seam_flush_max: float = 0.0,
    seam_fill_boost: float = 0.0,
    hole_flush_scale: float = 0.5,
) -> Optional[Tuple[List[str], Tuple[float, float], Tuple[float, float], int]]:
    """
    面向任意闭合二维轮廓的纯净等体积双墙耦合器：
    - 换道窗口外原样输出原生外壁/内壁子链 GSeg（保留原生坐标、E、F、加速度、层高与逐段模型风扇）；
    - 换道窗口内按真实单调法向投影表 s_in(u) 分段插值并计算逐微步 ds_in_k，保证
      de_A(k) + de_C(k) + de_D(k) === ds_in_k * e_in + dsig_step * e_out；
    - 全程校验 Stage E 退刀中间点位于合法实体环带/内腔内；超限时返回 None 交由上层无损回退。
    """
    o_samp: bs._ClosedLoopSampler = proj["o_samp"]
    i_samp: bs._ClosedLoopSampler = proj["i_samp"]
    p_out: float = proj["p_out"]
    p_in: float = proj["p_in"]
    l_kiss: float = proj["l_kiss"]
    l_kiss_in: float = proj["l_kiss_in"]
    l_wipe: float = proj["l_wipe"]
    jac_loc: float = proj["jac_loc"]
    u_knots: List[float] = proj["proj_u_knots"]
    s_knots: List[float] = proj["proj_s_knots"]
    max_wall_gap: float = proj["max_wall_gap"]

    def _s_in_at_u(u_val: float) -> float:
        return p_in + _interp_piecewise(u_val, u_knots, s_knots)

    _, _, _, _, _, f_out_0, lw_out_0, _ = o_samp.eval_at(0.0)
    _, _, _, _, e_in_0, _, lw_in_0, _ = i_samp.eval_at(0.0)

    dz_saddle = 0.0 if planar_z else (0.026 if is_first_layer else min(0.032, 0.22 * lh_val))

    def _is_valid_cavity_pt(cand: Tuple[float, float]) -> bool:
        if not is_hole_shell:
            return bs._point_in_poly(cand, i_samp.pts) and not any(bs._point_in_poly(cand, hp) for hp in local_holes)
        if bs._point_in_poly(cand, i_samp.pts):
            return False
        if parent_poly is not None and not bs._point_in_poly(cand, parent_poly):
            return False
        if any(bs._point_in_poly(cand, hp) for hp in local_holes):
            return False
        return True

    def _in_annulus_or_cavity(cand: Tuple[float, float], edge_tol: float = 0.025) -> bool:
        if not is_hole_shell:
            in_out = bs._point_in_poly(cand, o_samp.pts) or bs._min_dist_to_poly(cand, o_samp.pts) <= edge_tol
            if not in_out:
                return False
            return not any(
                bs._point_in_poly(cand, hp) and bs._min_dist_to_poly(cand, hp) > edge_tol
                for hp in local_holes
            )
        if bs._point_in_poly(cand, o_samp.pts) and bs._min_dist_to_poly(cand, o_samp.pts) > edge_tol:
            return False
        if parent_poly is not None:
            in_par = bs._point_in_poly(cand, parent_poly) or bs._min_dist_to_poly(cand, parent_poly) <= edge_tol
            if not in_par:
                return False
        return not any(
            bs._point_in_poly(cand, hp) and bs._min_dist_to_poly(cand, hp) > edge_tol
            for hp in local_holes
        )

    def _ray_fits_cavity(wx: float, wy: float, ux: float, uy: float, dist_cand: float) -> bool:
        for t_ray in (0.35, 0.70, 1.0):
            if not _is_valid_cavity_pt((wx + t_ray * dist_cand * ux, wy + t_ray * dist_cand * uy)):
                return False
        end_pt = (wx + dist_cand * ux, wy + dist_cand * uy)
        if dist_cand > 0.36:
            min_clear_req = min(0.68, 0.52 * dist_cand)
            if bs._min_dist_to_poly(end_pt, i_samp.pts) < min_clear_req:
                return False
            if is_hole_shell and parent_poly is not None and bs._min_dist_to_poly(end_pt, parent_poly) < min_clear_req:
                return False
            for hp in local_holes:
                if bs._min_dist_to_poly(end_pt, hp) < min_clear_req:
                    return False
        return True

    def _inward_unit_vec(s_in_arc: float) -> Tuple[float, float, float, float]:
        wx, wy, tx_i, ty_i, *_ = i_samp.eval_at(s_in_arc)
        s_in_rel = ((s_in_arc + 0.5 * p_in) % p_in) - 0.5 * p_in
        s_out_hint = (s_in_rel / max(0.35, jac_loc)) % p_out
        ox_m, oy_m, _, _ = o_samp.closest_arc_near((wx, wy), s_hint=s_out_hint, half_win=2.8)
        dx, dy = wx - ox_m, wy - oy_m
        d = math.hypot(dx, dy)
        if 0.06 <= d <= max_wall_gap + 0.35:
            ux, uy = dx / d, dy / d
            if _is_valid_cavity_pt((wx + 0.16 * ux, wy + 0.16 * uy)):
                return wx, wy, ux, uy
        sgn = 1.0 if i_samp.signed_area > 0 else -1.0
        nx_i, ny_i = -sgn * ty_i, sgn * tx_i
        if _is_valid_cavity_pt((wx + 0.16 * nx_i, wy + 0.16 * ny_i)):
            return wx, wy, nx_i, ny_i
        if _is_valid_cavity_pt((wx - 0.16 * nx_i, wy - 0.16 * ny_i)):
            return wx, wy, -nx_i, -ny_i
        return wx, wy, nx_i, ny_i

    def _pick_uniform_tuck_depth(s_samples: Tuple[float, ...], cands: Tuple[float, ...], fallback_d: float) -> float:
        for d_c in cands:
            if all(_ray_fits_cavity(*_inward_unit_vec(s_chk), d_c) for s_chk in s_samples):
                return d_c
        return fallback_d

    # 装填点与收刀擦嘴点踩在下层 Inner wall 实体内唇台肩 (offset <= 0.22mm)
    d_tuck_entry = _pick_uniform_tuck_depth(
        (p_in - l_kiss_in - 0.45, p_in - l_kiss_in, p_in - 0.5 * l_kiss_in),
        (0.20, 0.14),
        min(0.18, 0.42 * lw_in_0),
    )
    d_tuck_exit = _pick_uniform_tuck_depth(
        (p_in - 0.28 * l_kiss_in, 0.0, 0.5 * l_wipe * jac_loc),
        (0.22, 0.16),
        min(0.20, 0.45 * lw_in_0),
    )

    def cavity_pt_at(s_in_arc: float, offset_inward: float) -> Tuple[float, float]:
        wx, wy, ux, uy = _inward_unit_vec(s_in_arc)
        if offset_inward <= 1e-5:
            return (wx, wy)
        for shrink in (1.0, 0.65, 0.35):
            cand = (wx + shrink * offset_inward * ux, wy + shrink * offset_inward * uy)
            if _is_valid_cavity_pt(cand):
                return cand
        return (wx, wy)

    out: List[str] = []
    cx, cy = cur_xy
    cur_f = -1.0
    cur_role = ""
    cur_lw = -1.0
    cur_lh = -1.0
    cur_a = -1.0
    cur_fan = int(init_fan_s)
    pending_de = 0.0
    max_transition_step_limit = max(1.15, 1.85 * max_wall_gap)

    def set_fan(fan_val: float) -> None:
        nonlocal cur_fan
        fi = int(round(fan_val))
        if fi >= 0 and fi != cur_fan:
            out.append(f"M106 S{fi}")
            cur_fan = fi

    def set_role_lw_accel(role: str, lw: float, accel_pref: float, lh_seg: float) -> None:
        nonlocal cur_role, cur_lw, cur_lh, cur_a, cur_f
        fallback_a = initial_layer_accel if is_first_layer else (
            outer_wall_accel if role in ("Outer wall", "Overhang wall") else inner_wall_accel
        )
        use_a = accel_pref if accel_pref > 0.0 else fallback_a
        lh_use = _clean_lh_for_role(lh_seg, lh_val, role)
        if role != cur_role:
            out.append(f"; FEATURE: {role}")
            out.append(f"; LAYER_HEIGHT: {bs._fmt_lh_tag(lh_use)}")
            cur_role = role
            cur_lh = lh_use
            cur_f = -1.0
        elif abs(lh_use - cur_lh) > 1e-4:
            out.append(f"; LAYER_HEIGHT: {bs._fmt_lh_tag(lh_use)}")
            cur_lh = lh_use
        if abs(use_a - cur_a) > 1.0:
            out.append(f"M204 S{int(round(use_a))}")
            cur_a = use_a
        if abs(lw - cur_lw) > 1e-3:
            out.append(f"; LINE_WIDTH: {lw:g}")
            cur_lw = lw

    def emit_g1(
        nx: float,
        ny: float,
        de: float,
        f_val: float,
        z_opt: Optional[float] = None,
        check_step_cap: bool = False,
    ) -> bool:
        nonlocal cx, cy, cur_f, pending_de
        ds = math.hypot(nx - cx, ny - cy)
        if check_step_cap and ds > max_transition_step_limit:
            return False
        if ds < 1e-6 and z_opt is None:
            if de > 0.0:
                pending_de += de
            return True
        de_emit = de
        if de_emit > 0.0 and pending_de > 0.0:
            de_emit += pending_de
            pending_de = 0.0
        ftok = ""
        if abs(f_val - cur_f) > 1.0:
            ftok = f" F{f_val:.0f}"
            cur_f = f_val
        ztok = f" Z{z_opt:.3f}" if z_opt is not None else ""
        out.append(f"G1 X{nx:.3f} Y{ny:.3f}{ztok} E{de_emit:.5f}{ftok}")
        cx, cy = nx, ny
        return True

    # 0. 空驶落刀在下层 Inner wall 实体内唇台肩 p_pre（沿用原生 z_hop / travel_speed / travel_accel）
    l_pre_ramp = min(0.48, 0.08 * p_in)
    tuck_at_u0 = min(0.06, 0.30 * d_tuck_entry)
    p_pre = cavity_pt_at(p_in - l_kiss_in - l_pre_ramp, d_tuck_entry)
    p_a0 = cavity_pt_at(p_in - l_kiss_in, tuck_at_u0)
    if math.hypot(p_a0[0] - p_pre[0], p_a0[1] - p_pre[1]) > 1.20:
        p_pre = p_a0
        l_pre_ramp = 0.0

    out.append(f"M204 S{int(round(travel_accel))}")
    cur_a = travel_accel
    z_lift = hop_z if first_move_in_layer else (z_val + z_hop)
    if z_lift > z_val + 1e-4:
        out.append(f"G1 Z{z_lift:.3f} F{z_hop_up_f:.0f}")
    for wx, wy in _route_travel_safe((cx, cy), p_pre, travel_hole_polys, bed_bounds):
        if math.hypot(wx - cx, wy - cy) > 1e-5:
            out.append(f"G1 X{wx:.3f} Y{wy:.3f} F{travel_speed_f:.0f}")
            cx, cy = wx, wy
    out.append(f"G1 Z{z_val:.3f} F{z_hop_dn_f:.0f}")

    if init_live_ret_bal < -1e-4:
        deret_amt = round(max(0.0, -init_live_ret_bal + retract_restart_extra), 5)
        if deret_amt > 1e-6:
            out.append(f"G1 E{deret_amt:.5f} F{deretract_speed_f:.0f}")
            cur_f = deretract_speed_f

    s_pre_start = p_in - l_kiss_in - l_pre_ramp
    a_in_0, fan_in_0 = i_samp.eval_motion_at(s_pre_start)
    lh_in_0 = i_samp.eval_lh_at(s_pre_start)
    a_out_0, _ = o_samp.eval_motion_at(0.0)
    set_fan(fan_in_0)
    set_role_lw_accel("Internal solid infill", lw_in_0, a_in_0, lh_in_0)
    pre_ramp_e_used = 0.0
    if l_pre_ramp > 0.05:
        for kp in (1, 2):
            up = kp / 2.0
            s_pre_k = s_pre_start + up * l_pre_ramp
            tuck_p = d_tuck_entry + (tuck_at_u0 - d_tuck_entry) * s5(up)
            qpx, qpy = cavity_pt_at(s_pre_k, tuck_p)
            d_kp = math.hypot(qpx - cx, qpy - cy)
            if d_kp > 0.010:
                de_pre_k = max(0.00018, 0.22 * d_kp * e_in_0)
                if not emit_g1(qpx, qpy, de_pre_k, f_out_0, check_step_cap=True):
                    return None
                pre_ramp_e_used += de_pre_k

    # === 预计算耦合窗口：真实法向投影 s_in(u) + 严格锚定剥离缝心 (u ≈ u_peel..1.0) 的 C2 共面补偿 ===
    # 实测表明上游双线重叠区 (u <= 0.72) 受内侧 Stage C 充分侧推已自然齐平，Stage D_tail 保持严格贴合原生 r_out；
    # 仅在真正收刀剥离缝心 sig_center = -0.5 * (1 - u_peel) * l_kiss 附近 ±hw_seam 内对满压的 Stage C -> Stage D_main 起始段做平滑补偿。
    n_kiss = max(18, int(round(l_kiss / 0.14)))
    peel_tail_frac = min(0.10, 0.50 / max(1.0, l_kiss))
    k_peel = max(12, min(n_kiss - 2, int(round((1.0 - peel_tail_frac) * n_kiss))))
    u_peel = k_peel / float(n_kiss)
    l_tag_hide = max(0.48, (1.0 - u_peel) * l_kiss + 0.22)
    dsig_step = l_kiss / float(n_kiss)
    eff_flush = max(-0.12, min(0.12, seam_flush_max * (max(0.0, hole_flush_scale) if is_hole_shell else 1.0)))
    eff_boost = max(-0.15, min(0.20, seam_fill_boost))
    has_seam_comp = (abs(eff_flush) > 1e-6) or (abs(eff_boost) > 1e-6)
    sig_center_rel = -0.5 * (1.0 - u_peel) * l_kiss
    hw_seam = min(0.75, 0.24 * l_kiss)

    def _peel_weight(sig_rel_v: float) -> float:
        t_w = abs(sig_rel_v - sig_center_rel) / max(1e-5, hw_seam)
        return 0.0 if t_w >= 1.0 else (1.0 - s5(t_w))

    def _peel_shift_mm(sig_rel_v: float, lw_ref: float, d_ref: float) -> float:
        if abs(eff_flush) <= 1e-6:
            return 0.0
        wt = _peel_weight(sig_rel_v)
        if wt <= 1e-6:
            return 0.0
        cap = min(0.30 * lw_ref, 0.45 * d_ref if eff_flush < 0.0 else 0.30 * lw_ref)
        mag = min(cap, abs(eff_flush) * wt)
        return mag if eff_flush > 0.0 else -mag

    de_a_cmd_list: List[float] = []
    a_step_info: List[Tuple[float, float, float]] = []
    de_c_cmd_list: List[float] = []
    c_geom_step_info: List[Tuple[float, float, float, float, float, float]] = []
    de_d_cmd_list: List[float] = []
    d_geom_step_info: List[Tuple[float, float, float, str, float, float, float, float]] = []

    for k in range(1, n_kiss + 1):
        u0 = (k - 1) / float(n_kiss)
        u1 = k / float(n_kiss)
        um = (k - 0.5) / float(n_kiss)
        wm = s5(um)
        w1 = s5(u1)
        sig1_rel = (u1 - 1.0) * l_kiss
        sigm_rel = (um - 1.0) * l_kiss
        sig1 = p_out + sig1_rel
        sigm = p_out + sigm_rel
        s_in0 = _s_in_at_u(u0)
        s_in1 = _s_in_at_u(u1)
        s_inm = _s_in_at_u(um)
        ds_in_k = max(0.0, s_in1 - s_in0)

        e_in_m = i_samp.eval_at(s_inm)[4]
        _, fan_in_m = i_samp.eval_motion_at(s_inm)
        lh_in_m = i_samp.eval_lh_at(s_inm)
        a_step_info.append((s_in1, fan_in_m, lh_in_m))

        e_om, f_om = o_samp.eval_at(sigm)[4:6]
        a_om, fan_om = o_samp.eval_motion_at(sigm)
        lh_om = o_samp.eval_lh_at(sigm)
        ox1, oy1, _, _, _, _, lw_ok, role_ok = o_samp.eval_at(sig1)
        a_ok, fan_ok = o_samp.eval_motion_at(sig1)
        lh_ok = o_samp.eval_lh_at(sig1)
        ix1, iy1 = i_samp.eval_at(s_in1)[:2]
        vx_air, vy_air = ox1 - ix1, oy1 - iy1
        d_io = math.hypot(vx_air, vy_air)
        if d_io > max_wall_gap + 0.25:
            return None

        cx_c1 = ix1 + vx_air * w1
        cy_c1 = iy1 + vy_air * w1
        if d_io > 1e-5 and has_seam_comp:
            sh_c = _peel_shift_mm(sig1_rel, lw_ok, d_io)
            if sh_c != 0.0:
                cand_x = cx_c1 + sh_c * (vx_air / d_io)
                cand_y = cy_c1 + sh_c * (vy_air / d_io)
                if _pt_in_bed((cand_x, cand_y), bed_bounds, margin=0.0):
                    cx_c1, cy_c1 = cand_x, cand_y

        de_a_cmd_list.append(max(0.00004, ds_in_k * wm * e_in_m))
        de_d_g = dsig_step * (1.0 - wm) * e_om
        de_boost_c = (eff_boost * _peel_weight(sigm_rel) * dsig_step * e_om) if has_seam_comp else 0.0
        c_geom_step_info.append((cx_c1, cy_c1, f_om, a_om, fan_om, lh_om))
        if k <= k_peel:
            de_c_cmd_list.append(max(0.00005, ds_in_k * (1.0 - wm) * e_in_m + dsig_step * wm * e_om + de_boost_c))
            de_d_cmd_list.append(max(0.00004, de_d_g))
            d_geom_step_info.append((ox1, oy1, lw_ok, role_ok, f_om, a_ok, fan_ok, lh_ok))
        else:
            # 末 10% 微尾流量由同位置 Stage C 原地承接
            de_c_cmd_list.append(max(0.00005, ds_in_k * (1.0 - wm) * e_in_m + dsig_step * e_om + de_boost_c))

    # 1. Stage A ([-L_kiss_in, 0])
    for k in range(1, n_kiss + 1):
        u1 = k / float(n_kiss)
        s_in_k, fan_in_m, lh_in_m = a_step_info[k - 1]
        set_fan(fan_in_m)
        if k == 2:
            set_role_lw_accel("Inner wall", lw_in_0, a_in_0, lh_in_m)
        tuck_a = tuck_at_u0 * (1.0 - s5(min(1.0, u1 / 0.35)))
        px, py = cavity_pt_at(s_in_k, tuck_a)
        if not emit_g1(px, py, de_a_cmd_list[k - 1], f_out_0, check_step_cap=True):
            return None

    # 2. Stage B ([0, P_in - L_kiss_in]): 连续原生内墙，末端 1:1 扣减 pre_ramp_e_used
    a_b0, fan_b0 = i_samp.eval_motion_at(0.0)
    set_fan(fan_b0)
    set_role_lw_accel("Inner wall", lw_in_0, a_b0, i_samp.eval_lh_at(0.0))
    b_segs = _coalesce_micro_end_segs(i_samp.extract_subchain(0.0, p_in - l_kiss_in))
    b_total = bs._chain_len(b_segs)
    deduct_win_l = min(l_pre_ramp, 0.25 * b_total) if (pre_ramp_e_used > 1e-6 and l_pre_ramp > 0.05) else 0.0
    ramp_up_l = min(2.20, 0.20 * b_total)
    ramp_dn_l = min(3.50, 0.30 * b_total)
    cum_b = 0.0
    switched_pre_outer_accel = False
    for sg in b_segs:
        set_fan(sg.fan_s)
        sl = math.hypot(sg.x1 - sg.x0, sg.y1 - sg.y0)
        smid = cum_b + 0.5 * sl
        rem_b = b_total - smid
        f_use = sg.f
        if not is_first_layer:
            if smid < ramp_up_l and ramp_up_l > 0.1:
                ur = s5(smid / ramp_up_l)
                f_use = f_out_0 + (sg.f - f_out_0) * ur
            elif rem_b < ramp_dn_l and ramp_dn_l > 0.1:
                if not switched_pre_outer_accel:
                    set_role_lw_accel("Inner wall", sg.lw, a_out_0 if a_out_0 > 0 else outer_wall_accel, sg.lh)
                    switched_pre_outer_accel = True
                ur = s5(1.0 - rem_b / ramp_dn_l)
                f_use = sg.f + (f_out_0 - sg.f) * ur
        if (
            sg.role != cur_role
            or abs(sg.lw - cur_lw) > 1e-3
            or (not switched_pre_outer_accel and sg.accel > 0 and abs(sg.accel - cur_a) > 1.0)
        ):
            target_a = (a_out_0 if a_out_0 > 0 else outer_wall_accel) if switched_pre_outer_accel else sg.accel
            set_role_lw_accel(sg.role, sg.lw, target_a, sg.lh)
        de_b_use = sg.de
        if deduct_win_l > 1e-5:
            ov_0 = max(cum_b, b_total - deduct_win_l)
            ov_1 = min(cum_b + sl, b_total)
            if ov_1 > ov_0:
                ded_share = pre_ramp_e_used * ((ov_1 - ov_0) / deduct_win_l)
                de_b_use = max(0.00005, sg.de - min(0.75 * sg.de, ded_share))
        emit_g1(sg.x1, sg.y1, de_b_use, f_use)
        cum_b += sl

    # 3. Stage C ([-L_kiss, 0]): 平面恒 Z C2 跨壁耦合桥（逐微步继承原生风扇与层高）
    set_role_lw_accel(
        "Inner wall",
        lw_out_0,
        a_out_0 if a_out_0 > 0 else outer_wall_accel,
        c_geom_step_info[0][5] if c_geom_step_info else lh_val,
    )
    prev_z_c = z_val
    for k in range(1, n_kiss + 1):
        u1 = k / float(n_kiss)
        px, py, f_om, a_om, fan_om, lh_om = c_geom_step_info[k - 1]
        set_fan(fan_om)
        if a_om > 0 and abs(a_om - cur_a) > 1.0:
            set_role_lw_accel("Inner wall", lw_out_0, a_om, lh_om)
        z_emit: Optional[float] = None
        if dz_saddle > 1e-5:
            zk = z_val if k == n_kiss else (z_val - dz_saddle * (math.sin(math.pi * u1) ** 2))
            if abs(zk - prev_z_c) > 1e-4 or k == n_kiss:
                z_emit = zk
                prev_z_c = zk
        if not emit_g1(px, py, de_c_cmd_list[k - 1], f_om if not is_first_layer else f_out_0, z_opt=z_emit, check_step_cap=True):
            return None

    # 4. Stage D_main ([0, P_out - L_kiss]): 若开启缝心补偿则平滑淡出前 hw_post (~0.54mm)，其余 99% 原生外墙直通
    hw_post = min(hw_seam + sig_center_rel, 0.25 * max(0.0, p_out - l_kiss)) if has_seam_comp else 0.0
    d_main_start = 0.0
    if hw_post > 0.05:
        n_post = max(3, int(round(hw_post / 0.14)))
        dp_step = hw_post / float(n_post)
        for kp in range(1, n_post + 1):
            sp1 = kp * dp_step
            spm = (kp - 0.5) * dp_step
            ox_p, oy_p, _, _, _, _, lw_p, role_p = o_samp.eval_at(sp1)
            e_pm, f_pm = o_samp.eval_at(spm)[4:6]
            a_pm, fan_pm = o_samp.eval_motion_at(spm)
            lh_pm = o_samp.eval_lh_at(spm)
            ix_p, iy_p, _, d_p = i_samp.closest_arc_near((ox_p, oy_p), s_hint=(sp1 * jac_loc) % p_in, half_win=max(1.0, 2.0 * hw_post))
            if kp < n_post and 0.06 <= d_p <= max_wall_gap + 0.25:
                sh_p = _peel_shift_mm(sp1, lw_p, d_p)
                if sh_p != 0.0:
                    cand_x = ox_p + sh_p * ((ox_p - ix_p) / d_p)
                    cand_y = oy_p + sh_p * ((oy_p - iy_p) / d_p)
                    if _pt_in_bed((cand_x, cand_y), bed_bounds, margin=0.0):
                        ox_p, oy_p = cand_x, cand_y
            set_fan(fan_pm)
            if role_p != cur_role or abs(lw_p - cur_lw) > 1e-3 or (a_pm > 0 and abs(a_pm - cur_a) > 1.0):
                set_role_lw_accel(role_p, lw_p, a_pm if a_pm > 0 else outer_wall_accel, lh_pm)
            de_p = max(0.00004, dp_step * e_pm * (1.0 + eff_boost * _peel_weight(spm)))
            if not emit_g1(ox_p, oy_p, de_p, f_pm, check_step_cap=True):
                return None
        d_main_start = hw_post

    d_main_segs = _coalesce_micro_end_segs(o_samp.extract_subchain(d_main_start, p_out - l_kiss))
    for sg in d_main_segs:
        set_fan(sg.fan_s)
        if (
            sg.role != cur_role
            or abs(sg.lw - cur_lw) > 1e-3
            or (sg.accel > 0 and abs(sg.accel - cur_a) > 1.0)
        ):
            set_role_lw_accel(sg.role, sg.lw, sg.accel if sg.accel > 0 else outer_wall_accel, sg.lh)
        emit_g1(sg.x1, sg.y1, sg.de, sg.f)

    # 5. Stage D_tail ([P_out - L_kiss, P_out - (1 - u_peel)*L_kiss]): 严格锁死原生外壁轨迹收口
    switched_hide_tag = False
    last_f_d = f_out_0
    for k in range(1, k_peel + 1):
        u1 = k / float(n_kiss)
        rem_arc = l_kiss * (1.0 - u1)
        px_d, py_d, lw_ok, role_ok, f_om, a_ok, fan_ok, lh_ok = d_geom_step_info[k - 1]
        set_fan(fan_ok)
        last_f_d = f_om if not is_first_layer else f_out_0
        use_a_d = a_ok if a_ok > 0 else (a_out_0 if a_out_0 > 0 else outer_wall_accel)
        if (not switched_hide_tag) and rem_arc <= l_tag_hide:
            set_role_lw_accel("Inner wall", lw_ok, use_a_d, lh_ok)
            switched_hide_tag = True
        elif not switched_hide_tag and (role_ok != cur_role or abs(lw_ok - cur_lw) > 1e-3 or abs(use_a_d - cur_a) > 1.0):
            set_role_lw_accel(role_ok, lw_ok, use_a_d, lh_ok)
        elif switched_hide_tag and abs(use_a_d - cur_a) > 1.0:
            set_role_lw_accel("Inner wall", lw_ok, use_a_d, lh_ok)
        if not emit_g1(px_d, py_d, de_d_cmd_list[k - 1], last_f_d, check_step_cap=True):
            return None

    # 6. Stage E: 切向脱离外壁（前 ~0.18mm 内切先零挤出离面防止贴壁抽吸出细沟，退入内侧后再负压擦嘴回抽）
    p_peel_xy = (cx, cy)
    sig_peel = (p_out - l_kiss) + u_peel * l_kiss
    s_in_peel = _s_in_at_u(u_peel)
    l_peel_fwd = min(1.10, (1.0 - u_peel) * l_kiss + l_wipe)
    l_peel_arc_in = l_peel_fwd * jac_loc
    n_wipe = 5
    wipe_e_total = min(0.08000, 0.25 * retract_dist)
    set_role_lw_accel("Internal solid infill", lw_in_0, a_out_0 if a_out_0 > 0 else outer_wall_accel, lh_val)
    wipe_coords: List[Tuple[float, float, float]] = []
    sim_x, sim_y = cx, cy
    for kw in range(1, n_wipe + 1):
        uw = kw / float(n_wipe)
        ox_w, oy_w = o_samp.eval_at((sig_peel + uw * l_peel_fwd) % p_out)[:2]
        tx_in, ty_in = cavity_pt_at(s_in_peel + uw * l_peel_arc_in, d_tuck_exit)
        if math.hypot(tx_in - p_peel_xy[0], ty_in - p_peel_xy[1]) > max_wall_gap + d_tuck_exit + l_peel_fwd + 0.85:
            return None
        al_w = uw ** 1.35
        qx = ox_w + (tx_in - ox_w) * al_w
        qy = oy_w + (ty_in - oy_w) * al_w
        mid_ok = _in_annulus_or_cavity((0.5 * (sim_x + qx), 0.5 * (sim_y + qy)))
        if not (_in_annulus_or_cavity((qx, qy)) and mid_ok):
            snapped = False
            for pull in (0.70, 0.88, 1.0):
                sx_q = qx + (tx_in - qx) * pull
                sy_q = qy + (ty_in - qy) * pull
                if _in_annulus_or_cavity((sx_q, sy_q)) and _in_annulus_or_cavity((0.5 * (sim_x + sx_q), 0.5 * (sim_y + sy_q))):
                    qx, qy = sx_q, sy_q
                    snapped = True
                    break
            if not snapped:
                return None
        ds_w = math.hypot(qx - sim_x, qy - sim_y)
        if ds_w > max_transition_step_limit:
            return None
        if ds_w > 1e-6:
            wipe_coords.append((qx, qy, math.hypot(qx - ox_w, qy - oy_w)))
            sim_x, sim_y = qx, qy

    clear_thresh = min(0.18, 0.42 * proj["d0"])
    suction_mask = [d_inw >= clear_thresh for _, _, d_inw in wipe_coords]
    n_suction = sum(1 for flag in suction_mask if flag)
    if wipe_coords and n_suction == 0:
        suction_mask[-1] = True
        n_suction = 1
    wipe_step = round(wipe_e_total / float(n_suction), 5) if n_suction > 0 else 0.0
    wiped_acc = 0.0
    p_exit_tuck = (cx, cy)
    for (qx, qy, _), do_suction in zip(wipe_coords, suction_mask):
        if do_suction and wipe_step > 1e-6:
            if not emit_g1(qx, qy, -wipe_step, last_f_d, check_step_cap=True):
                return None
            wiped_acc += wipe_step
        else:
            ftok_p = ""
            if abs(last_f_d - cur_f) > 1.0:
                ftok_p = f" F{last_f_d:.0f}"
                cur_f = last_f_d
            out.append(f"G1 X{qx:.3f} Y{qy:.3f}{ftok_p}")
            cx, cy = qx, qy
        p_exit_tuck = (qx, qy)

    rem_ret = round(max(0.0, retract_dist - wiped_acc), 5)
    if rem_ret > 1e-6:
        out.append(f"G1 E-{rem_ret:.5f} F{retract_speed_f:.0f}")
        cur_f = retract_speed_f

    return out, (cx, cy), p_exit_tuck, cur_fan


def _classify_control_line(ln: str) -> Optional[str]:
    """区分需在被消费壁单元中保留的控制指令：'m624' / 'm625' / 'obj' / 'ctrl'。"""
    s = ln.strip()
    if s.startswith("; OBJECT_ID:"):
        return "obj"
    code = _strip_gcode_comment(ln)
    if not code:
        return None
    if code.startswith("M624") and (len(code) == 4 or code[4].isspace()):
        return "m624"
    if code.startswith("M625") and (len(code) == 4 or code[4].isspace()):
        return "m625"
    if RE_CTRL_GENERAL_CMD.match(code) or RE_AUX_FAN_ANY.match(code):
        return "ctrl"
    return None


def _has_balanced_only_m624(items: List[Tuple[str, str]]) -> bool:
    depth = 0
    saw = False
    for kind, _ in items:
        if kind == "m624":
            depth += 1
            saw = True
        elif kind == "m625":
            if depth == 0:
                return False
            depth -= 1
            saw = True
    return saw and depth == 0


def _format_duration_hms(total_s: int) -> str:
    sec = max(0, int(round(total_s)))
    h = sec // 3600
    m = (sec % 3600) // 60
    s = sec % 60
    return f"{h}h {m}m {s}s" if h else f"{m}m {s}s"


def _parse_prep_seconds(raw_gcode: str) -> int:
    prep_m = re.search(r";\s*total estimated time:\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+)s", raw_gcode)
    mod_m = re.search(r";\s*model printing time:\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+)s", raw_gcode)
    if not (prep_m and mod_m):
        return 0
    t_tot = int(prep_m.group(1) or 0) * 3600 + int(prep_m.group(2) or 0) * 60 + int(prep_m.group(3) or 0)
    t_mod = int(mod_m.group(1) or 0) * 3600 + int(mod_m.group(2) or 0) * 60 + int(mod_m.group(3) or 0)
    return max(0, t_tot - t_mod)


def _update_gcode_header_meta(
    raw_gcode: str,
    new_gcode: str,
    total_e_mm: float,
    *,
    filament_diameter: float = 1.75,
    layer_count: Optional[int] = None,
    update_time: bool = False,
    init_xy: Tuple[float, float] = (bs.PLATE_CX, bs.PLATE_CY),
) -> Tuple[str, dict]:
    """Update header filament length [mm], volume [cm^3], weight [g], and optional print time."""
    core_start, core_end = bs._find_core_bounds(new_gcode)
    core_only = new_gcode[core_start if core_start >= 0 else 0 : core_end if core_end > core_start else len(new_gcode)]
    est_total_sec, filament_mm, weight_g = bs._estimate_motion_and_scale_meta(raw_gcode, core_only, total_e_mm, init_xy=init_xy)
    area_mm2 = math.pi * ((0.5 * filament_diameter) ** 2)
    volume_cm3 = (filament_mm * area_mm2) / 1000.0
    prep_s = _parse_prep_seconds(raw_gcode)
    model_s = max(5, est_total_sec - prep_s)
    total_s = model_s + prep_s
    model_str = _format_duration_hms(model_s)
    total_str = _format_duration_hms(total_s)

    out_gc = new_gcode
    if layer_count is not None:
        out_gc = re.sub(r"(;\s*total layer number:\s*)\d+", rf"\g<1>{layer_count}", out_gc, count=1)
    if update_time:
        out_gc = re.sub(
            r"(;\s*model printing time:\s*)[^\n]+",
            rf"\g<1>{model_str}; total estimated time: {total_str}",
            out_gc,
            count=1,
        )
    out_gc = re.sub(
        r"(;\s*total filament length \[mm\]\s*:\s*)[0-9.]+(?!\s*,)",
        rf"\g<1>{filament_mm:.2f}",
        out_gc,
        count=1,
    )
    out_gc = re.sub(
        r"(;\s*total filament volume \[cm\^3\]\s*:\s*)[0-9.]+(?!\s*,)",
        rf"\g<1>{volume_cm3:.2f}",
        out_gc,
        count=1,
    )
    out_gc = re.sub(
        r"(;\s*total filament weight \[g\]\s*:\s*)[0-9.]+(?!\s*,)",
        rf"\g<1>{weight_g:.2f}",
        out_gc,
        count=1,
    )
    return out_gc, {
        "model_sec": model_s,
        "total_sec": total_s,
        "model_str": model_str,
        "total_str": total_str,
        "filament_mm": filament_mm,
        "volume_cm3": volume_cm3,
        "weight_g": weight_g,
    }


def _insert_applied_marker(gcode_text: str) -> str:
    """Insert APPLIED_MARKER right before '; HEADER_BLOCK_END' to preserve slicer header lines 1-2."""
    eol = "\r\n" if "\r\n" in gcode_text[:4000] else "\n"
    end_tag = "; HEADER_BLOCK_END"
    end_idx = gcode_text.find(end_tag, 0, 3800)
    if end_idx >= 0:
        return gcode_text[:end_idx] + APPLIED_MARKER + eol + gcode_text[end_idx:]
    start_tag = "; HEADER_BLOCK_START"
    s_idx = gcode_text.find(start_tag, 0, 2000)
    if s_idx >= 0:
        nl = gcode_text.find("\n", s_idx)
        if nl >= 0:
            return gcode_text[: nl + 1] + APPLIED_MARKER + eol + gcode_text[nl + 1 :]
    return APPLIED_MARKER + eol + gcode_text


def _median_float(vals: List[float], fallback: float) -> float:
    if not vals:
        return fallback
    s = sorted(vals)
    return s[len(s) // 2]


def process_native_bambu_gcode_text(
    raw_gcode: str,
    *,
    micro_dither_amp: float = 0.0,
    clamp_silk_aux_fan: bool = True,
    planar_z: bool = True,
    preserve_native_interior: bool = True,
    seam_flush_max: float = 0.0,
    seam_fill_boost: float = 0.0,
    hole_flush_scale: float = 0.5,
    seam_z_schedule: Optional[List[Tuple[float, float, float]]] = None,
    max_kiss_len: float = 6.50,
) -> Tuple[str, dict]:
    """
    对 Bambu Studio 原生切片 G-code 执行纯净双墙等体积耦合无 Z 缝后处理。
    - 默认 `preserve_native_interior=True`：仅替换可拓扑配对的闭合内外墙环，其余填充、桥接、顶底面、
      支撑与未配对单壁单元按官方原生指令逐行直通，保留全部原切片运动/温度/挤出/风扇参数。
    - `clamp_silk_aux_fan=True` 时，仅对 P2S + PLA Silk 将 `start_macro` 及层体内的 `M106 P2/P10`
      原通道置零，绝不改写 `P3` 或 `end_macro` 结束冷却吹风。
    """
    cfg = _parse_native_slicer_config(raw_gcode)
    is_p2s: bool = cfg["is_p2s"]
    is_silk: bool = cfg["is_silk"]
    do_clamp_aux = bool(clamp_silk_aux_fan and is_p2s and is_silk)
    retract_dist: float = cfg["retract_dist"]
    retract_restart_extra: float = cfg["retract_restart_extra"]
    retract_speed_f: float = cfg["retract_speed_f"]
    deretract_speed_f: float = cfg["deretract_speed_f"]
    z_hop: float = cfg["z_hop"]
    z_hop_up_f: float = cfg["z_hop_up_f"]
    z_hop_dn_f: float = cfg["z_hop_dn_f"]
    travel_speed_f: float = cfg["travel_speed_f"]
    travel_accel: float = cfg["travel_accel"]
    initial_layer_accel: float = cfg["initial_layer_accel"]
    outer_wall_accel: float = cfg["outer_wall_accel"]
    inner_wall_accel: float = cfg["inner_wall_accel"]
    bed_bounds: Tuple[float, float, float, float] = cfg["bed_bounds"]
    init_xy = (0.5 * (bed_bounds[0] + bed_bounds[2]), 0.5 * (bed_bounds[1] + bed_bounds[3]))

    had_crlf = "\r\n" in raw_gcode[:4000]
    work_gc = raw_gcode.replace("\r\n", "\n") if had_crlf else raw_gcode

    def _restore_eol(txt: str) -> str:
        return txt.replace("\n", "\r\n") if had_crlf else txt

    core_start, core_end = bs._find_core_bounds(work_gc)
    if core_start < 0 or core_end < 0:
        return raw_gcode, {
            "coupled_islands": 0,
            "passthrough_islands": 0,
            "skipped_reason": "unsupported_gcode_format",
            "is_p2s": is_p2s,
            "is_silk": is_silk,
            "retract_dist": retract_dist,
        }

    pre_core = work_gc[:core_start] if core_start >= 0 else work_gc[:40000]
    if _detect_absolute_extrusion_core(pre_core, cfg["cfg_relative_e"]):
        return raw_gcode, {
            "coupled_islands": 0,
            "passthrough_islands": 0,
            "skipped_reason": "absolute_extrusion_M82",
            "is_p2s": is_p2s,
            "is_silk": is_silk,
            "retract_dist": retract_dist,
        }

    if retract_dist <= 1e-6:
        out_txt = work_gc
        if do_clamp_aux:
            out_txt = _clamp_aux_fan_block(work_gc[:core_end]) + work_gc[core_end:]
        return _restore_eol(out_txt), {
            "coupled_islands": 0,
            "passthrough_islands": 0,
            "skipped_reason": "retraction_disabled",
            "is_p2s": is_p2s,
            "is_silk": is_silk,
            "retract_dist": 0.0,
        }

    start_macro, layers, end_macro = bs.parse_native_gcode_layers(work_gc, retract_dist=retract_dist, init_xy=init_xy)
    if do_clamp_aux:
        start_macro = _clamp_aux_fan_block(start_macro)
    # 绝不篡改 end_macro 中的结束冷却吹风（如 M106 P2 S255）

    start_clean = start_macro.replace("; LAYER_HEIGHT:", "; purge_layer_height:")
    end_clean = end_macro.replace("; LAYER_HEIGHT:", "; end_layer_height:")

    out_core: List[str] = []
    coupled_islands = 0
    passthrough_islands = 0

    # 打印机实际输出状态（emitted_*）与原生输入扫描状态（nat_*）严格解耦
    cx, cy = init_xy
    emitted_z = 0.2
    emitted_f = 3000.0
    emitted_accel = outer_wall_accel
    emitted_fan = -1
    emitted_rel_xyz = False
    live_ret_bal = 0.0  # 相对已建压 0.0 的腔压状态（范围通常 [-retract_dist, 0.0]）
    raw_ret_bal = 0.0   # 精确纯 E 与负 E 擦嘴代数和（用于校验 compute_core_audit_stats）
    raw_total_e_mm = 0.0
    restart_extra_acc = 0.0
    active_m624 = False

    nat_x, nat_y = init_xy
    nat_z = 0.2
    nat_f = 3000.0
    nat_accel = outer_wall_accel
    nat_fan = -1
    nat_lh = 0.16
    nat_sup_lh = 0.16
    nat_role = ""
    nat_lw = 0.42
    nat_obj_id: Optional[int] = None
    nat_rel_xyz = False
    nat_ret_bal = 0.0

    # 仅在显式开启 --isolate-interior 时构建 O(1) 空间哈希支撑网格
    grid_cell = 0.26
    inv_grid_cell = 1.0 / grid_cell
    prev_ext_grid: Dict[Tuple[int, int], List[Tuple[float, float]]] = {}
    cur_ext_grid: Dict[Tuple[int, int], List[Tuple[float, float]]] = {}

    def _add_grid_pt(px_g: float, py_g: float) -> None:
        key = (int(math.floor(px_g * inv_grid_cell)), int(math.floor(py_g * inv_grid_cell)))
        bucket = cur_ext_grid.get(key)
        if bucket is None:
            cur_ext_grid[key] = [(px_g, py_g)]
        else:
            bucket.append((px_g, py_g))

    def _filter_aux(ln_in: str) -> str:
        return _clamp_aux_fan_line(ln_in) if (do_clamp_aux and "M106" in ln_in) else ln_in

    def _update_ret_pair(cur_live: float, ev: float) -> float:
        if retract_restart_extra > 1e-6 and ev > 0.0:
            return min(0.0, cur_live + ev)
        return cur_live + ev

    def _advance_native_state(ln_in: str) -> None:
        nonlocal nat_x, nat_y, nat_z, nat_f, nat_accel, nat_fan
        nonlocal nat_lh, nat_sup_lh, nat_role, nat_lw, nat_obj_id, nat_rel_xyz, nat_ret_bal
        st = ln_in.strip()
        if st.startswith("; FEATURE:"):
            nat_role = st.split(":", 1)[1].strip()
            return
        if st.startswith("; LINE_WIDTH:"):
            try:
                nat_lw = float(st.split(":", 1)[1].strip())
            except ValueError:
                pass
            return
        if st.startswith("; LAYER_HEIGHT:"):
            try:
                raw_v = float(st.split(":", 1)[1].strip())
                cl_v = _clean_lh_for_role(raw_v, nat_lh, nat_role)
                if cl_v >= 0.038:
                    nat_lh = cl_v
                    if nat_role in ("Support", "Support interface", "Support transition"):
                        nat_sup_lh = cl_v
            except ValueError:
                pass
            return
        if st.startswith("; OBJECT_ID:"):
            try:
                nat_obj_id = int(st.split(":", 1)[1].strip())
            except ValueError:
                pass
            return

        code = _strip_gcode_comment(ln_in)
        if not code:
            return
        if code.startswith("G91") and (len(code) == 3 or code[3].isspace()):
            nat_rel_xyz = True
            return
        if code.startswith("G90") and (len(code) == 3 or code[3].isspace()):
            nat_rel_xyz = False
            return
        fs = _parse_part_fan_s(code)
        if fs is not None:
            nat_fan = fs
            return
        acc = _parse_m204_accel(code)
        if acc is not None:
            nat_accel = acc
            return
        is_p, ev_p = bs._is_pure_e_cmd(code)
        if is_p:
            nat_ret_bal = _update_ret_pair(nat_ret_bal, ev_p)
            fm_e = bs.RE_F.search(code)
            if fm_e:
                nat_f = float(fm_e.group(1))
            return
        if RE_MOTION_CMD.match(code):
            fm_m = bs.RE_F.search(code)
            if fm_m:
                nat_f = float(fm_m.group(1))
            xm_m = bs.RE_X.search(code)
            ym_m = bs.RE_Y.search(code)
            zm_m = bs.RE_Z.search(code)
            if xm_m:
                vx = float(xm_m.group(1))
                nat_x = (nat_x + vx) if nat_rel_xyz else vx
            if ym_m:
                vy = float(ym_m.group(1))
                nat_y = (nat_y + vy) if nat_rel_xyz else vy
            if zm_m:
                vz = float(zm_m.group(1))
                nat_z = (nat_z + vz) if nat_rel_xyz else vz
            if xm_m or ym_m:
                em_m = bs.RE_E.search(code)
                if em_m:
                    ev_xy = float(em_m.group(1))
                    if ev_xy < 0.0:
                        nat_ret_bal = _update_ret_pair(nat_ret_bal, ev_xy)

    def _append_and_track_line(ln_in: str) -> None:
        nonlocal cx, cy, emitted_z, emitted_f, emitted_accel, emitted_fan
        nonlocal emitted_rel_xyz, live_ret_bal, raw_ret_bal, raw_total_e_mm, restart_extra_acc, active_m624
        out_core.append(ln_in)
        code = _strip_gcode_comment(ln_in)
        if not code:
            return
        if code.startswith("M624") and (len(code) == 4 or code[4].isspace()):
            active_m624 = True
            return
        if code.startswith("M625") and (len(code) == 4 or code[4].isspace()):
            active_m624 = False
            return
        if code.startswith("G91") and (len(code) == 3 or code[3].isspace()):
            emitted_rel_xyz = True
            return
        if code.startswith("G90") and (len(code) == 3 or code[3].isspace()):
            emitted_rel_xyz = False
            return
        fs = _parse_part_fan_s(code)
        if fs is not None:
            emitted_fan = fs
            return
        acc = _parse_m204_accel(code)
        if acc is not None:
            emitted_accel = acc
            return
        is_p, ev_t = bs._is_pure_e_cmd(code)
        if is_p:
            if retract_restart_extra > 1e-6 and ev_t > 0.0 and (live_ret_bal + ev_t) > 1e-5:
                restart_extra_acc += (live_ret_bal + ev_t)
            live_ret_bal = _update_ret_pair(live_ret_bal, ev_t)
            raw_ret_bal += ev_t
            raw_total_e_mm += ev_t
            fm_e = bs.RE_F.search(code)
            if fm_e:
                emitted_f = float(fm_e.group(1))
            return
        if RE_MOTION_CMD.match(code):
            fm_t = bs.RE_F.search(code)
            if fm_t:
                emitted_f = float(fm_t.group(1))
            xm_t = bs.RE_X.search(code)
            ym_t = bs.RE_Y.search(code)
            zm_t = bs.RE_Z.search(code)
            nx_t = ((cx + float(xm_t.group(1))) if emitted_rel_xyz else float(xm_t.group(1))) if xm_t else cx
            ny_t = ((cy + float(ym_t.group(1))) if emitted_rel_xyz else float(ym_t.group(1))) if ym_t else cy
            nz_t = ((emitted_z + float(zm_t.group(1))) if emitted_rel_xyz else float(zm_t.group(1))) if zm_t else emitted_z
            if xm_t or ym_t:
                em_t = bs.RE_E.search(code)
                if em_t:
                    ev_xy = float(em_t.group(1))
                    raw_total_e_mm += ev_xy
                    if ev_xy < 0.0:
                        live_ret_bal = _update_ret_pair(live_ret_bal, ev_xy)
                        raw_ret_bal += ev_xy
                    elif ev_xy > 0.0 and not preserve_native_interior:
                        ds_t = math.hypot(nx_t - cx, ny_t - cy)
                        ns_t = max(1, int(math.ceil(ds_t / 0.25)))
                        for qt in range(1, ns_t + 1):
                            ut = qt / float(ns_t)
                            _add_grid_pt(cx + ut * (nx_t - cx), cy + ut * (ny_t - cy))
            cx, cy, emitted_z = nx_t, ny_t, nz_t

    def _emit_deretract() -> None:
        if live_ret_bal < -1e-4:
            amt = round(max(0.0, -live_ret_bal + retract_restart_extra), 5)
            if amt > 1e-6:
                _append_and_track_line(f"G1 E{amt:.5f} F{deretract_speed_f:.0f}")

    def _emit_retract(target_bal: Optional[float] = None) -> None:
        tgt = -retract_dist if target_bal is None else target_bal
        deficit = round(live_ret_bal - tgt, 5)
        if deficit > 0.001:
            _append_and_track_line(f"G1 E-{deficit:.5f} F{retract_speed_f:.0f}")

    def _sync_retract_to(target_bal: float) -> None:
        # 放宽同步死区至 0.002mm，避免拓竹原生 WIPE 舍入尾差（如 0.0002mm）插入多余微回抽停顿行
        diff = round(target_bal - live_ret_bal, 5)
        if diff > 0.002:
            extra = retract_restart_extra if (live_ret_bal < -0.002 and target_bal >= -0.002) else 0.0
            _append_and_track_line(f"G1 E{round(diff + extra, 5):.5f} F{deretract_speed_f:.0f}")
        elif diff < -0.002:
            _append_and_track_line(f"G1 E-{round(-diff, 5):.5f} F{retract_speed_f:.0f}")

    def _ensure_closed_layer_retract() -> None:
        _emit_retract(-retract_dist)

    def _emit_tail_lines(tail_lines: List[str], *, is_last_layer: bool) -> None:
        if not tail_lines:
            return
        for tln in tail_lines:
            code_t = _strip_gcode_comment(tln)
            if not is_last_layer:
                isp_t, ev_t = bs._is_pure_e_cmd(code_t)
                if isp_t and ev_t < 0.0 and live_ret_bal <= -(retract_dist - 1e-4):
                    continue
            clean_t = _filter_aux(tln)
            _append_and_track_line(clean_t)
            _advance_native_state(clean_t)

    def _emit_passthrough_lines(lines: List[str]) -> None:
        for ln in lines:
            clean_ln = _filter_aux(ln)
            _append_and_track_line(clean_ln)

    for idx_ly, ly in enumerate(layers):
        if not preserve_native_interior and cur_ext_grid:
            prev_ext_grid = cur_ext_grid
            cur_ext_grid = {}

        z_val = ly.z_height
        lh_val = ly.layer_height
        nat_lh = _clean_lh_for_role(lh_val, nat_lh)
        is_first_layer = idx_ly == 0
        is_last_layer = idx_ly == len(layers) - 1
        hop_z = z_val + (max(z_hop, 0.35) if (is_first_layer and z_hop > 0.0) else z_hop)

        for pln in ly.preamble_lines:
            code_p = _strip_gcode_comment(pln)
            isp_pre, ev_pre = bs._is_pure_e_cmd(code_p)
            if isp_pre and idx_ly > 0 and ev_pre < 0.0 and live_ret_bal <= -(retract_dist - 1e-4):
                continue
            clean_p = _filter_aux(pln)
            _append_and_track_line(clean_p)
            _advance_native_state(clean_p)

        raw_unit_lines = [ln for u in ly.units for ln in u.lines]
        if not raw_unit_lines:
            _ensure_closed_layer_retract()
            _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)
            continue

        if _layer_has_unsafe_commands(raw_unit_lines, layer_z=z_val):
            passthrough_islands += len(ly.units)
            for ln in raw_unit_lines:
                clean_ln = _filter_aux(ln)
                _append_and_track_line(clean_ln)
                _advance_native_state(clean_ln)
            _ensure_closed_layer_retract()
            _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)
            continue

        # 逐 ExtrudeUnit 扫描原生模态快照并提取链，保持原生扫描状态与输出状态完全独立
        chains: List[bs.GChain] = []
        chain_unit_idx: List[int] = []
        unit_metas: List[dict] = []
        unit_chain_ids: List[List[int]] = []

        for u_idx, unit in enumerate(ly.units):
            entry_xy = (nat_x, nat_y)
            entry_z = nat_z
            entry_f = nat_f
            entry_accel = nat_accel
            entry_fan = nat_fan
            entry_lh = nat_lh
            entry_role = nat_role
            entry_lw = nat_lw
            entry_obj_id = nat_obj_id
            entry_ret_bal = nat_ret_bal

            first_move_is_arc = False
            first_move_lacks_f = False
            saw_motion = False
            ext_before_feature = False
            saw_feature = False
            ctrl_before: List[Tuple[str, str]] = []
            ctrl_after: List[Tuple[str, str]] = []
            saw_extrusion = False

            for ln in unit.lines:
                st = ln.strip()
                if st.startswith("; FEATURE:"):
                    saw_feature = True
                ck = _classify_control_line(ln)
                if ck is not None:
                    (ctrl_after if saw_extrusion else ctrl_before).append((ck, _filter_aux(ln)))
                code = _strip_gcode_comment(ln)
                if code:
                    mm = RE_MOTION_CMD.match(code)
                    if mm:
                        has_xy = ("X" in code) or ("Y" in code)
                        has_z = "Z" in code
                        has_ij = bool(RE_IJ_PARAM.search(code))
                        if (not saw_motion) and (has_xy or has_z or has_ij):
                            saw_motion = True
                            first_move_is_arc = mm.group(1) in ("G2", "G3")
                            first_move_lacks_f = bs.RE_F.search(code) is None
                        if has_xy and "E" in code:
                            em = bs.RE_E.search(code)
                            if em and float(em.group(1)) > 0.0:
                                if not saw_extrusion and not saw_feature:
                                    ext_before_feature = True
                                saw_extrusion = True
                _advance_native_state(ln)

            v_prefix: List[str] = []
            if entry_obj_id is not None:
                v_prefix.append(f"; OBJECT_ID: {entry_obj_id}")
            if entry_role:
                v_prefix.append(f"; FEATURE: {entry_role}")
            if entry_lw > 0.0:
                v_prefix.append(f"; LINE_WIDTH: {entry_lw:g}")
            v_prefix.append(f"; LAYER_HEIGHT: {bs._fmt_lh_tag(entry_lh)}")
            if entry_f > 0.0:
                v_prefix.append(f"G1 F{entry_f:g}")

            chord_u = bs._chordalize_section_lines(unit.lines, entry_xy, z_val, step_mm=0.22)
            u_chains, _, _, _, _, _, nat_sup_lh = bs._extract_chains_from_section(
                v_prefix + chord_u,
                entry_xy,
                init_accel=entry_accel,
                init_fan_s=entry_fan,
                init_lh=entry_lh,
                init_sup_lh=nat_sup_lh,
            )
            cids: List[int] = []
            for ch in u_chains:
                cid = len(chains)
                chains.append(ch)
                chain_unit_idx.append(u_idx)
                cids.append(cid)
            unit_chain_ids.append(cids)
            unit_metas.append({
                "entry_xy": entry_xy,
                "entry_z": entry_z,
                "entry_f": entry_f,
                "entry_accel": entry_accel,
                "entry_fan": entry_fan,
                "entry_lh": entry_lh,
                "entry_role": entry_role,
                "entry_lw": entry_lw,
                "entry_ret_bal": entry_ret_bal,
                "first_move_is_arc": first_move_is_arc,
                "first_move_lacks_f": first_move_lacks_f,
                "ext_before_feature": ext_before_feature,
                "ctrl_before": ctrl_before,
                "ctrl_after": ctrl_after,
            })

        outer_cids = [i for i, c in enumerate(chains) if c.group == "OUTER" and c.is_closed]
        inner_cids = [i for i, c in enumerate(chains) if c.group == "INNER" and c.is_closed]
        outer_closed = [chains[i] for i in outer_cids]
        inner_closed = [chains[i] for i in inner_cids]

        can_pair_any = bool(
            outer_closed and inner_closed and any(bs._chain_len(oc.segs) >= 8.0 for oc in outer_closed)
        )
        if not can_pair_any:
            passthrough_islands += len(ly.units)
            _emit_passthrough_lines(raw_unit_lines)
            _ensure_closed_layer_retract()
            _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)
            continue

        # 识别外壳与内孔嵌套树（多点包含判定 + 记录父壳 parent_idx）
        outer_polys = [[(s.x0, s.y0) for s in oc.segs] for oc in outer_closed]
        outer_areas = [abs(bs._poly_signed_area(p)) for p in outer_polys]
        hole_polys: List[List[Tuple[float, float]]] = []
        shell_holes_map: Dict[int, List[List[Tuple[float, float]]]] = {i: [] for i in range(len(outer_closed))}
        for i_o, oc in enumerate(outer_closed):
            enclosing = [
                j_o
                for j_o in range(len(outer_closed))
                if i_o != j_o and outer_areas[j_o] > outer_areas[i_o] and _loop_inside_poly(outer_polys[i_o], outer_polys[j_o])
            ]
            depth = len(enclosing)
            oc.is_hole = (depth % 2 == 1)
            oc.parent_idx = min(enclosing, key=lambda j_o: outer_areas[j_o]) if enclosing else -1
            if oc.is_hole:
                hole_polys.append(outer_polys[i_o])
                if oc.parent_idx >= 0:
                    shell_holes_map[oc.parent_idx].append(outer_polys[i_o])

        def _local_holes_for_shell(oi_q: int) -> List[List[Tuple[float, float]]]:
            oc_q = outer_closed[oi_q]
            if not oc_q.is_hole:
                return shell_holes_map.get(oi_q, [])
            return [
                outer_polys[h_i]
                for h_i in range(len(outer_closed))
                if h_i != oi_q and outer_closed[h_i].is_hole and outer_closed[h_i].parent_idx == oc_q.parent_idx
            ]

        used_inner: Set[int] = set()
        dither_s = micro_dither_amp * math.sin(GOLDEN_ANGLE_RAD * idx_ly) if micro_dither_amp > 0 else 0.0
        order_o = sorted(range(len(outer_closed)), key=lambda i: -outer_areas[i])
        paired_proj_map: Dict[int, Tuple[int, dict]] = {}

        for oi in order_o:
            oc = outer_closed[oi]
            if bs._chain_len(oc.segs) < 8.0:
                continue
            o_samp_0 = bs._ClosedLoopSampler(oc.segs)
            parent_p = outer_polys[oc.parent_idx] if (oc.is_hole and oc.parent_idx >= 0) else None
            local_holes = _local_holes_for_shell(oi)
            anchor_shifts = (0.0, -1.2, 1.2, -2.4, 2.4, -3.6, 3.6)
            best_ii = -1
            best_proj = None
            best_cost = 1e18
            for shift in anchor_shifts:
                s_try = dither_s + shift
                for ii, ic in enumerate(inner_closed):
                    if ii in used_inner:
                        continue
                    if oc.obj_id is not None and ic.obj_id is not None and oc.obj_id != ic.obj_id:
                        continue
                    proj = _validate_and_project_handoff(
                        o_samp_0,
                        ic.segs,
                        s_anchor=s_try,
                        is_hole_shell=oc.is_hole,
                        outer_poly=outer_polys[oi],
                        parent_poly=parent_p,
                        hole_polys=local_holes,
                        max_kiss_len=max_kiss_len,
                    )
                    if proj is not None:
                        cost = abs(shift) * 10.0 + proj["d0"] + 0.5 * proj["max_d"]
                        if cost < best_cost:
                            best_cost = cost
                            best_ii = ii
                            best_proj = proj
                if best_proj is not None and shift == 0.0:
                    break
            if best_ii >= 0 and best_proj is not None:
                paired_proj_map[oi] = (best_ii, best_proj)
                used_inner.add(best_ii)

        if not paired_proj_map:
            passthrough_islands += len(ly.units)
            _emit_passthrough_lines(raw_unit_lines)
            _ensure_closed_layer_retract()
            _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)
            continue

        first_move = True

        def _emit_chain_segs_only(ch: bs.GChain, init_role: str = "", init_lw: float = -1.0) -> None:
            c_role, c_lw, c_lh, c_a, c_f = init_role, init_lw, -1.0, emitted_accel, -1.0
            for sg in ch.segs:
                if sg.fan_s >= 0 and sg.fan_s != emitted_fan:
                    _append_and_track_line(f"M106 S{int(round(sg.fan_s))}")
                lh_use = _clean_lh_for_role(sg.lh, lh_val, sg.role)
                if sg.role != c_role:
                    _append_and_track_line(f"; FEATURE: {sg.role}")
                    _append_and_track_line(f"; LAYER_HEIGHT: {bs._fmt_lh_tag(lh_use)}")
                    c_role = sg.role
                    c_lh = lh_use
                    c_f = -1.0
                elif abs(lh_use - c_lh) > 1e-4:
                    _append_and_track_line(f"; LAYER_HEIGHT: {bs._fmt_lh_tag(lh_use)}")
                    c_lh = lh_use
                fallback_a = initial_layer_accel if is_first_layer else (
                    outer_wall_accel if sg.role in ("Outer wall", "Overhang wall") else (
                        inner_wall_accel if sg.role == "Inner wall" else 4000.0
                    )
                )
                use_a = sg.accel if sg.accel > 0.0 else fallback_a
                if abs(use_a - c_a) > 1.0:
                    _append_and_track_line(f"M204 S{int(round(use_a))}")
                    c_a = use_a
                if abs(sg.lw - c_lw) > 1e-3:
                    _append_and_track_line(f"; LINE_WIDTH: {sg.lw:g}")
                    c_lw = sg.lw
                ftok = f" F{sg.f:g}" if abs(sg.f - c_f) > 1.0 else ""
                if ftok:
                    c_f = sg.f
                _append_and_track_line(f"G1 X{sg.x1:.3f} Y{sg.y1:.3f} E{sg.de:.5f}{ftok}")

        def _travel_with_hop(dest_xy: Tuple[float, float]) -> None:
            nonlocal first_move
            _append_and_track_line(f"M204 S{int(round(travel_accel))}")
            zl = hop_z if first_move else (z_val + z_hop)
            first_move = False
            if zl > z_val + 1e-4 and abs(emitted_z - zl) > 1e-4:
                _append_and_track_line(f"G1 Z{zl:.3f} F{z_hop_up_f:.0f}")
            for wx, wy in _route_travel_safe((cx, cy), dest_xy, hole_polys, bed_bounds):
                if math.hypot(wx - cx, wy - cy) > 1e-5:
                    _append_and_track_line(f"G1 X{wx:.3f} Y{wy:.3f} F{travel_speed_f:.0f}")
            if abs(emitted_z - z_val) > 1e-4:
                _append_and_track_line(f"G1 Z{z_val:.3f} F{z_hop_dn_f:.0f}")

        def emit_raw_chain(ch: bs.GChain) -> None:
            if not ch.segs:
                return
            s0 = ch.segs[0]
            _travel_with_hop((s0.x0, s0.y0))
            _emit_deretract()
            _emit_chain_segs_only(ch)
            _emit_retract()

        def _emit_paired_shell(oi_p: int) -> None:
            nonlocal first_move, coupled_islands, passthrough_islands
            ii_paired, proj = paired_proj_map[oi_p]
            oc = outer_closed[oi_p]
            ic = inner_closed[ii_paired]
            parent_p = outer_polys[oc.parent_idx] if (oc.is_hole and oc.parent_idx >= 0) else None
            layer_flush = seam_flush_max
            layer_boost = seam_fill_boost
            if seam_z_schedule:
                for z_max_b, fl_b, bo_b in seam_z_schedule:
                    layer_flush, layer_boost = fl_b, bo_b
                    if z_val <= z_max_b + 1e-4:
                        break
            res_coupled = _emit_coupled_2wall_island_arbitrary(
                proj,
                z_val=z_val,
                lh_val=lh_val,
                is_first_layer=is_first_layer,
                is_hole_shell=oc.is_hole,
                parent_poly=parent_p,
                retract_dist=retract_dist,
                retract_restart_extra=retract_restart_extra,
                init_live_ret_bal=live_ret_bal,
                retract_speed_f=retract_speed_f,
                deretract_speed_f=deretract_speed_f,
                z_hop=z_hop,
                z_hop_up_f=z_hop_up_f,
                z_hop_dn_f=z_hop_dn_f,
                travel_speed_f=travel_speed_f,
                travel_accel=travel_accel,
                initial_layer_accel=initial_layer_accel,
                outer_wall_accel=outer_wall_accel,
                inner_wall_accel=inner_wall_accel,
                local_holes=_local_holes_for_shell(oi_p),
                travel_hole_polys=hole_polys,
                bed_bounds=bed_bounds,
                cur_xy=(cx, cy),
                init_fan_s=emitted_fan,
                first_move_in_layer=first_move,
                hop_z=hop_z,
                planar_z=planar_z,
                seam_flush_max=layer_flush,
                seam_fill_boost=layer_boost,
                hole_flush_scale=hole_flush_scale,
            )
            if res_coupled is not None:
                coupled_lines, _, _, _ = res_coupled
                first_move = False
                for cln in coupled_lines:
                    _append_and_track_line(cln)
                coupled_islands += 1
            else:
                passthrough_islands += 1
                emit_raw_chain(ic)
                emit_raw_chain(oc)

        if preserve_native_interior:
            # 仅替换包含配对内外墙的 ExtrudeUnit；所有其余单元按原生顺序原样直通
            cid_to_oi = {outer_cids[oi]: oi for oi in paired_proj_map}
            paired_inner_cids = {inner_cids[ii] for ii, _ in paired_proj_map.values()}
            consumed_units: Set[int] = {
                chain_unit_idx[cid] for cid in (set(cid_to_oi.keys()) | paired_inner_cids)
            }
            need_modal_resync = False

            for u_idx, unit in enumerate(ly.units):
                meta = unit_metas[u_idx]
                if u_idx not in consumed_units:
                    if need_modal_resync:
                        _sync_retract_to(meta["entry_ret_bal"])
                        if meta["first_move_is_arc"] and math.hypot(meta["entry_xy"][0] - cx, meta["entry_xy"][1] - cy) > 1e-4:
                            safe_z = max(emitted_z, z_val + z_hop, meta["entry_z"])
                            if safe_z > emitted_z + 1e-4:
                                _append_and_track_line(f"G1 Z{safe_z:.3f} F{z_hop_up_f:.0f}")
                            _append_and_track_line(f"M204 S{int(round(travel_accel))}")
                            _append_and_track_line(
                                f"G1 X{meta['entry_xy'][0]:.3f} Y{meta['entry_xy'][1]:.3f} F{travel_speed_f:.0f}"
                            )
                        if abs(emitted_z - meta["entry_z"]) > 1e-4:
                            zf = z_hop_up_f if meta["entry_z"] > emitted_z else z_hop_dn_f
                            _append_and_track_line(f"G1 Z{meta['entry_z']:.3f} F{zf:.0f}")
                        if meta["entry_fan"] >= 0 and emitted_fan != meta["entry_fan"]:
                            _append_and_track_line(f"M106 S{meta['entry_fan']}")
                        if meta["entry_accel"] > 0.0 and abs(emitted_accel - meta["entry_accel"]) > 1.0:
                            _append_and_track_line(f"M204 S{int(round(meta['entry_accel']))}")
                        if meta["ext_before_feature"] and meta["entry_role"]:
                            _append_and_track_line(f"; FEATURE: {meta['entry_role']}")
                            _append_and_track_line(
                                f"; LAYER_HEIGHT: {bs._fmt_lh_tag(_clean_lh_for_role(meta['entry_lh'], lh_val, meta['entry_role']))}"
                            )
                            _append_and_track_line(f"; LINE_WIDTH: {meta['entry_lw']:g}")
                        if meta["first_move_lacks_f"] and meta["entry_f"] > 0.0 and abs(emitted_f - meta["entry_f"]) > 1.0:
                            _append_and_track_line(f"G1 F{meta['entry_f']:g}")
                        need_modal_resync = False
                    _emit_passthrough_lines(unit.lines)
                    first_move = False
                    continue

                cids_u = unit_chain_ids[u_idx]
                will_emit_geom = any((cid not in paired_inner_cids) and bool(chains[cid].segs) for cid in cids_u)
                all_ctrl = meta["ctrl_before"] + meta["ctrl_after"]
                skip_empty_obj_wrap = (not will_emit_geom) and (not active_m624) and (
                    _has_balanced_only_m624(all_ctrl) or all(k in ("obj", "ctrl") for k, _ in all_ctrl)
                )

                for kind, cln in meta["ctrl_before"]:
                    if skip_empty_obj_wrap and kind in ("m624", "m625", "obj"):
                        continue
                    _append_and_track_line(cln)

                if will_emit_geom:
                    # 单元内若同时含未配对内壁与配对壁，仍维持原始顺序
                    for cid in cids_u:
                        if cid in paired_inner_cids:
                            continue
                        if cid in cid_to_oi:
                            _emit_paired_shell(cid_to_oi[cid])
                        else:
                            emit_raw_chain(chains[cid])

                for kind, cln in meta["ctrl_after"]:
                    if skip_empty_obj_wrap and kind in ("m624", "m625", "obj"):
                        continue
                    _append_and_track_line(cln)

                need_modal_resync = True

            _ensure_closed_layer_retract()
            _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)
            continue

        # === 可选模式（--isolate-interior / preserve_native_interior=False）：保留非挤出控制行 + 按壳离壁隔离 ===
        for meta in unit_metas:
            for kind, cln in meta["ctrl_before"] + meta["ctrl_after"]:
                if kind == "ctrl":
                    _append_and_track_line(cln)

        interiors_and_support = [c for c in chains if c.group in ("INTERIOR", "SUPPORT")]
        open_walls = [c for c in chains if c.group in ("OUTER", "INNER") and not c.is_closed]

        for ii, ic in enumerate(inner_closed):
            if ii not in used_inner:
                emit_raw_chain(ic)

        for oi in order_o:
            if oi in paired_proj_map:
                _emit_paired_shell(oi)
            else:
                passthrough_islands += 1
                emit_raw_chain(outer_closed[oi])

        for ow in open_walls:
            emit_raw_chain(ow)

        shell_ois_sorted = sorted(
            [i for i, oc in enumerate(outer_closed) if not oc.is_hole],
            key=lambda i: outer_areas[i],
        )

        def _enclosing_shell_idx(pt_q: Tuple[float, float]) -> Optional[int]:
            for si_q in shell_ois_sorted:
                if bs._point_in_poly(pt_q, outer_polys[si_q]):
                    if not any(bs._point_in_poly(pt_q, hp_q) for hp_q in shell_holes_map.get(si_q, ())):
                        return si_q
            return None

        # 按壳分别判定是否存在 Top surface（不再整层一刀切）并计算各壳中位内外壁线宽
        solid_shells: Set[int] = set()
        for ch_is in interiors_and_support:
            for sg_is in ch_is.segs:
                if sg_is.role == "Top surface":
                    si_hit = _enclosing_shell_idx((0.5 * (sg_is.x0 + sg_is.x1), 0.5 * (sg_is.y0 + sg_is.y1)))
                    if si_hit is not None:
                        solid_shells.add(si_hit)

        shell_lw_out: Dict[int, float] = {}
        shell_lw_in: Dict[int, float] = {}
        default_lw_in = _median_float([sg.lw for ic in inner_closed for sg in ic.segs], 0.45)
        for si_q in shell_ois_sorted:
            shell_lw_out[si_q] = _median_float([sg.lw for sg in outer_closed[si_q].segs], 0.42)
            if si_q in paired_proj_map:
                ii_p = paired_proj_map[si_q][0]
                shell_lw_in[si_q] = _median_float([sg.lw for sg in inner_closed[ii_p].segs], default_lw_in)
            else:
                shell_lw_in[si_q] = default_lw_in

        def _clearance_in_shell(pt_q: Tuple[float, float], si_q: int) -> float:
            clr_v = bs._min_dist_to_poly(pt_q, outer_polys[si_q])
            for hp_q in shell_holes_map.get(si_q, ()):
                clr_v = min(clr_v, bs._min_dist_to_poly(pt_q, hp_q))
            return clr_v

        def _has_prev_solid_support(pt_q: Tuple[float, float], tol: float = 0.26) -> bool:
            if is_first_layer or not prev_ext_grid:
                return True
            tol2 = tol * tol
            qx, qy = pt_q
            gx = int(math.floor(qx * inv_grid_cell))
            gy = int(math.floor(qy * inv_grid_cell))
            rad = max(1, int(math.ceil(tol * inv_grid_cell)))
            for ix in range(gx - rad, gx + rad + 1):
                for iy in range(gy - rad, gy + rad + 1):
                    bucket = prev_ext_grid.get((ix, iy))
                    if not bucket:
                        continue
                    for px_s, py_s in bucket:
                        dx_s = qx - px_s
                        dy_s = qy - py_s
                        if dx_s * dx_s + dy_s * dy_s <= tol2:
                            return True
            return False

        def _push_pt_to_min_clearance(pt_q: Tuple[float, float], si_q: Optional[int], target_clr: float) -> Tuple[float, float]:
            if si_q is None:
                return pt_q
            sh_poly = outer_polys[si_q]
            loc_holes = shell_holes_map.get(si_q, [])
            cur_clr = _clearance_in_shell(pt_q, si_q)
            if cur_clr >= target_clr:
                return pt_q
            need_d = max(0.02, target_clr - cur_clr + 0.004)
            best_pt = pt_q
            best_clr = cur_clr
            for r_step in (need_d, 1.35 * need_d, 1.80 * need_d):
                best_ring_pt = None
                best_ring_clr = best_clr
                for k_dir in range(24):
                    ang_d = (2.0 * math.pi * k_dir) / 24.0
                    cand = (pt_q[0] + r_step * math.cos(ang_d), pt_q[1] + r_step * math.sin(ang_d))
                    if not bs._point_in_poly(cand, sh_poly) or any(bs._point_in_poly(cand, hp_q) for hp_q in loc_holes):
                        continue
                    mid_c = (0.5 * (pt_q[0] + cand[0]), 0.5 * (pt_q[1] + cand[1]))
                    if not bs._point_in_poly(mid_c, sh_poly) or any(bs._point_in_poly(mid_c, hp_q) for hp_q in loc_holes):
                        continue
                    clr = _clearance_in_shell(cand, si_q)
                    if clr > best_ring_clr:
                        best_ring_clr = clr
                        best_ring_pt = cand
                if best_ring_pt is not None:
                    best_pt = best_ring_pt
                    best_clr = best_ring_clr
                    if best_clr >= target_clr:
                        return best_pt
            return best_pt

        def _coalesce_all_micro_segs(segs_in: List[bs.GSeg], min_l: float = 0.065) -> List[bs.GSeg]:
            if len(segs_in) < 2:
                return segs_in
            out_m: List[bs.GSeg] = []
            carry: Optional[bs.GSeg] = None
            for sg_m in segs_in:
                if carry is not None and not _segs_attr_compatible(carry, sg_m):
                    out_m.append(carry)
                    carry = None
                if carry is not None:
                    cand = bs.GSeg(
                        x0=carry.x0, y0=carry.y0, x1=sg_m.x1, y1=sg_m.y1,
                        de=carry.de + sg_m.de, f=sg_m.f, role=sg_m.role, lw=sg_m.lw,
                        accel=sg_m.accel, fan_s=sg_m.fan_s, lh=sg_m.lh,
                    )
                else:
                    cand = sg_m
                if math.hypot(cand.x1 - cand.x0, cand.y1 - cand.y0) < min_l:
                    carry = cand
                else:
                    out_m.append(cand)
                    carry = None
            if carry is not None:
                if out_m and _segs_attr_compatible(out_m[-1], carry):
                    last_m = out_m[-1]
                    out_m[-1] = bs.GSeg(
                        x0=last_m.x0, y0=last_m.y0, x1=carry.x1, y1=carry.y1,
                        de=last_m.de + carry.de, f=last_m.f, role=last_m.role, lw=last_m.lw,
                        accel=last_m.accel, fan_s=last_m.fan_s, lh=last_m.lh,
                    )
                else:
                    out_m.append(carry)
            return out_m if out_m else segs_in

        def _remove_z_fold_hairpins(segs_in: List[bs.GSeg], cos_thresh: float = -0.68) -> List[bs.GSeg]:
            if len(segs_in) < 2:
                return segs_in
            cur_s = list(segs_in)
            for _ in range(4):
                changed = False
                i_h = 0
                nxt_s: List[bs.GSeg] = []
                while i_h < len(cur_s):
                    if i_h < len(cur_s) - 1:
                        sa, sb = cur_s[i_h], cur_s[i_h + 1]
                        if _segs_attr_compatible(sa, sb):
                            la = math.hypot(sa.x1 - sa.x0, sa.y1 - sa.y0)
                            lb = math.hypot(sb.x1 - sb.x0, sb.y1 - sb.y0)
                            if la > 1e-5 and lb > 1e-5 and min(la, lb) < 0.85:
                                cos_ab = ((sa.x1 - sa.x0) * (sb.x1 - sb.x0) + (sa.y1 - sa.y0) * (sb.y1 - sb.y0)) / (la * lb)
                                if cos_ab < cos_thresh:
                                    lc = math.hypot(sb.x1 - sa.x0, sb.y1 - sa.y0)
                                    e_avg = (sa.de + sb.de) / (la + lb)
                                    if lc > 0.025:
                                        nxt_s.append(bs.GSeg(
                                            x0=sa.x0, y0=sa.y0, x1=sb.x1, y1=sb.y1,
                                            de=max(0.00005, lc * e_avg), f=sb.f, role=sb.role, lw=sb.lw,
                                            accel=sb.accel, fan_s=sb.fan_s, lh=sb.lh,
                                        ))
                                    i_h += 2
                                    changed = True
                                    continue
                    nxt_s.append(cur_s[i_h])
                    i_h += 1
                cur_s = nxt_s
                if not changed or len(cur_s) < 2:
                    break
            return cur_s if cur_s else segs_in

        def _apply_tail_coast_bleed(segs_in: List[bs.GSeg], si_q: Optional[int], trim_outward_tip: bool = False) -> List[bs.GSeg]:
            """在末端 0.80mm 精确切分长直段后施加滑行泄压，不误伤整条长段挤出率。"""
            if si_q is None or len(segs_in) < 2:
                return segs_in
            out_c = list(segs_in)
            if trim_outward_tip and len(out_c) >= 3:
                c_end = _clearance_in_shell((out_c[-1].x1, out_c[-1].y1), si_q)
                c_prev = _clearance_in_shell((out_c[-1].x0, out_c[-1].y0), si_q)
                sl_last = math.hypot(out_c[-1].x1 - out_c[-1].x0, out_c[-1].y1 - out_c[-1].y0)
                if c_end < 1.35 and c_end < c_prev - 0.015 and sl_last <= 0.65:
                    out_c.pop()
            end_clr = _clearance_in_shell((out_c[-1].x1, out_c[-1].y1), si_q)
            if end_clr >= 1.45:
                return out_c
            rates = [
                sg_x.de / math.hypot(sg_x.x1 - sg_x.x0, sg_x.y1 - sg_x.y0)
                for sg_x in out_c
                if math.hypot(sg_x.x1 - sg_x.x0, sg_x.y1 - sg_x.y0) > 0.08
            ]
            if rates:
                med_rate = sorted(rates)[len(rates) // 2]
                sl_tail = math.hypot(out_c[-1].x1 - out_c[-1].x0, out_c[-1].y1 - out_c[-1].y0)
                if sl_tail > 1e-5 and (out_c[-1].de / sl_tail) < 0.84 * med_rate:
                    return out_c
            coast_win = 0.80
            prox_w = min(1.0, max(0.35, (1.45 - end_clr) / 0.45))
            rem_c = coast_win
            rev_built: List[bs.GSeg] = []
            for idx_r in range(len(out_c) - 1, -1, -1):
                sg_r = out_c[idx_r]
                if rem_c <= 1e-4:
                    rev_built.append(sg_r)
                    continue
                sl_r = math.hypot(sg_r.x1 - sg_r.x0, sg_r.y1 - sg_r.y0)
                if sl_r <= 1e-5:
                    rev_built.append(sg_r)
                    continue
                if sl_r > rem_c + 0.04:
                    t_split = (sl_r - rem_c) / sl_r
                    sx = sg_r.x0 + t_split * (sg_r.x1 - sg_r.x0)
                    sy = sg_r.y0 + t_split * (sg_r.y1 - sg_r.y0)
                    de_head = sg_r.de * t_split
                    de_tail = sg_r.de * (1.0 - t_split)
                    scale_e = 1.0 - 0.21 * prox_w
                    rev_built.append(bs.GSeg(
                        x0=sx, y0=sy, x1=sg_r.x1, y1=sg_r.y1,
                        de=max(0.00005, de_tail * scale_e), f=sg_r.f, role=sg_r.role, lw=sg_r.lw,
                        accel=sg_r.accel, fan_s=sg_r.fan_s, lh=sg_r.lh,
                    ))
                    rev_built.append(bs.GSeg(
                        x0=sg_r.x0, y0=sg_r.y0, x1=sx, y1=sy,
                        de=max(0.00005, de_head), f=sg_r.f, role=sg_r.role, lw=sg_r.lw,
                        accel=sg_r.accel, fan_s=sg_r.fan_s, lh=sg_r.lh,
                    ))
                    rem_c = 0.0
                else:
                    dist_from_end = (coast_win - rem_c) + 0.5 * sl_r
                    ramp_w = max(0.0, 1.0 - dist_from_end / coast_win)
                    scale_e = 1.0 - (0.42 * prox_w) * ramp_w
                    rev_built.append(bs.GSeg(
                        x0=sg_r.x0, y0=sg_r.y0, x1=sg_r.x1, y1=sg_r.y1,
                        de=max(0.00005, sg_r.de * scale_e), f=sg_r.f, role=sg_r.role, lw=sg_r.lw,
                        accel=sg_r.accel, fan_s=sg_r.fan_s, lh=sg_r.lh,
                    ))
                    rem_c -= sl_r
            rev_built.reverse()
            return rev_built

        def _prepare_solid_supported_interior_chain(ch_in: bs.GChain, si_q: Optional[int]) -> bs.GChain:
            if si_q is None or si_q in solid_shells or not ch_in.segs:
                return ch_in
            roles_c = {sg.role for sg in ch_in.segs}
            if "Top surface" in roles_c or "Gap infill" in roles_c:
                return ch_in
            lw_o_s = shell_lw_out.get(si_q, 0.42)
            lw_i_s = shell_lw_in.get(si_q, 0.45)
            is_sparse_only = roles_c == {"Sparse infill"}
            is_solid_zig = (not is_first_layer) and (roles_c <= {"Internal solid infill", "Bottom surface"})
            is_bridge_like = "Bridge" in roles_c
            # 保守离壁间隙，保证丝线仍与内壁轻吻搭接而不完全悬脱
            min_anchor_clr = max(0.92, lw_o_s + lw_i_s + 0.04) if is_sparse_only else max(0.86, lw_o_s + lw_i_s - 0.01)
            zone_clr = min_anchor_clr + (0.26 if is_sparse_only else 0.20)
            use_segs = list(ch_in.segs)
            raw_pts = [(use_segs[0].x0, use_segs[0].y0)] + [(sg.x1, sg.y1) for sg in use_segs]
            orig_clrs = [_clearance_in_shell(p, si_q) for p in raw_pts]
            need_zone_compress = (is_sparse_only or is_solid_zig) and (min(orig_clrs) < min_anchor_clr - 0.005)
            adj_pts: List[Tuple[float, float]] = []
            for idx_p, (p, c) in enumerate(zip(raw_pts, orig_clrs)):
                if need_zone_compress and c < zone_clr:
                    u_z = max(0.0, min(1.0, c / zone_clr))
                    tgt_c = min_anchor_clr + (zone_clr - min_anchor_clr) * (u_z * u_z)
                    adj_pts.append(_push_pt_to_min_clearance(p, si_q, tgt_c) if c < tgt_c - 0.003 else p)
                elif is_bridge_like and (idx_p == 0 or idx_p == len(raw_pts) - 1) and c < 0.74:
                    adj_pts.append(_push_pt_to_min_clearance(p, si_q, 0.74))
                else:
                    adj_pts.append(p)
            new_segs: List[bs.GSeg] = []
            for idx_s, sg in enumerate(use_segs):
                p_a, p_b = adj_pts[idx_s], adj_pts[idx_s + 1]
                old_l = max(1e-5, math.hypot(sg.x1 - sg.x0, sg.y1 - sg.y0))
                new_l = math.hypot(p_b[0] - p_a[0], p_b[1] - p_a[1])
                if new_l <= 1e-5:
                    continue
                de_s = sg.de * min(1.05, new_l / old_l)
                if need_zone_compress and is_sparse_only and (orig_clrs[idx_s] < min_anchor_clr or orig_clrs[idx_s + 1] < min_anchor_clr):
                    de_s *= 0.85 if (orig_clrs[idx_s] < min_anchor_clr and orig_clrs[idx_s + 1] < min_anchor_clr) else 0.92
                elif need_zone_compress and is_solid_zig and (orig_clrs[idx_s] < min_anchor_clr or orig_clrs[idx_s + 1] < min_anchor_clr):
                    de_s *= 0.90
                new_segs.append(bs.GSeg(
                    x0=p_a[0], y0=p_a[1], x1=p_b[0], y1=p_b[1],
                    de=max(0.00005, de_s), f=sg.f, role=sg.role, lw=sg.lw,
                    accel=sg.accel, fan_s=sg.fan_s, lh=sg.lh,
                ))
            merged_0 = _coalesce_all_micro_segs(new_segs, min_l=0.065)
            unfolded = _remove_z_fold_hairpins(merged_0) if (is_sparse_only or is_solid_zig) else merged_0
            merged_segs = _coalesce_all_micro_segs(unfolded, min_l=0.065)
            return bs.GChain(group=ch_in.group, segs=merged_segs, is_closed=ch_in.is_closed, obj_id=ch_in.obj_id) if merged_segs else ch_in

        def _lookahead_min_and_end_clr(
            segs_seq: List[bs.GSeg],
            idx_start: int,
            q_pt: Tuple[float, float],
            si_q: int,
            look_len: float = 0.85,
        ) -> Tuple[float, float]:
            c0 = _clearance_in_shell(q_pt, si_q)
            min_c = c0
            end_c = c0
            rem_l = look_len
            for j_s in range(idx_start, len(segs_seq)):
                sg_j = segs_seq[j_s]
                ax = q_pt[0] if j_s == idx_start else sg_j.x0
                ay = q_pt[1] if j_s == idx_start else sg_j.y0
                bx, by = sg_j.x1, sg_j.y1
                sl_j = math.hypot(bx - ax, by - ay)
                if sl_j <= 1e-5:
                    continue
                if sl_j >= rem_l:
                    t_m = (0.5 * rem_l) / sl_j
                    t_e = rem_l / sl_j
                    cm = _clearance_in_shell((ax + t_m * (bx - ax), ay + t_m * (by - ay)), si_q)
                    ce = _clearance_in_shell((ax + t_e * (bx - ax), ay + t_e * (by - ay)), si_q)
                    return min(min_c, cm, ce), ce
                c_b = _clearance_in_shell((bx, by), si_q)
                min_c = min(min_c, c_b)
                end_c = c_b
                rem_l -= sl_j
            return min_c, end_c

        def _build_on_path_deep_prime_chain(ch_in: bs.GChain, si_q: Optional[int]) -> bs.GChain:
            if si_q is None or si_q in solid_shells or len(ch_in.segs) < 2 or ch_in.is_closed:
                return ch_in
            roles_c = {sg.role for sg in ch_in.segs}
            if "Top surface" in roles_c or "Gap infill" in roles_c:
                return ch_in
            total_len = bs._chain_len(ch_in.segs)
            is_sparse_only = roles_c == {"Sparse infill"}

            if (not is_sparse_only) or total_len < 3.5:
                fwd_segs = list(ch_in.segs)
                rev_segs = bs._reverse_chain_segs(ch_in.segs)

                def _score_untouched_end(s_list: List[bs.GSeg]) -> Tuple[int, int, float, float]:
                    p0_e = (s_list[0].x0, s_list[0].y0)
                    sup_ok = 1 if _has_prev_solid_support(p0_e, tol=0.25) else 0
                    c0_e = _clearance_in_shell(p0_e, si_q)
                    mc_e, ec_e = _lookahead_min_and_end_clr(s_list, 0, p0_e, si_q, look_len=0.85)
                    inw_ok = 1 if (ec_e >= c0_e - 0.015 and mc_e >= c0_e - 0.025) else 0
                    ce_end = _clearance_in_shell((s_list[-1].x1, s_list[-1].y1), si_q)
                    return (sup_ok, inw_ok, round(min(c0_e, 1.50), 3), round(min(ce_end, 1.50), 3))

                chosen_s = rev_segs if _score_untouched_end(rev_segs) > _score_untouched_end(fwd_segs) else fwd_segs
                coasted_s = _apply_tail_coast_bleed(chosen_s, si_q, trim_outward_tip=False)
                return bs.GChain(group=ch_in.group, segs=coasted_s, is_closed=False, obj_id=ch_in.obj_id)

            max_trim_l = min(4.50, 0.25 * total_len)
            orientations = [
                (0.0, list(ch_in.segs)),
                (0.12, bs._reverse_chain_segs(ch_in.segs)),
            ]
            best_tier = -1
            best_cost = 1e18
            best_choice: Optional[Tuple[List[bs.GSeg], int, float, Tuple[float, float]]] = None

            for orient_pen, cand_segs in orientations:
                end_clr_cand = _clearance_in_shell((cand_segs[-1].x1, cand_segs[-1].y1), si_q)
                end_pen = max(0.0, 1.35 - end_clr_cand) * 0.35
                acc_s = 0.0
                found_gold = False
                for idx_k, sg_k in enumerate(cand_segs):
                    if idx_k >= len(cand_segs) - 1 or acc_s > max_trim_l:
                        break
                    sl_k = math.hypot(sg_k.x1 - sg_k.x0, sg_k.y1 - sg_k.y0)
                    fr_list = (0.0, 0.25, 0.50, 0.75, 1.0) if idx_k == 0 else (0.25, 0.50, 0.75, 1.0)
                    for frac_k in fr_list:
                        s_here = acc_s + frac_k * sl_k
                        if s_here > max_trim_l:
                            break
                        qx_k = sg_k.x0 + frac_k * (sg_k.x1 - sg_k.x0)
                        qy_k = sg_k.y0 + frac_k * (sg_k.y1 - sg_k.y0)
                        if not _has_prev_solid_support((qx_k, qy_k), tol=0.25):
                            continue
                        clr_k = _clearance_in_shell((qx_k, qy_k), si_q)
                        mc_k, ec_k = _lookahead_min_and_end_clr(cand_segs, idx_k, (qx_k, qy_k), si_q, look_len=0.85)
                        inward_ok = (ec_k >= clr_k - 0.015) and (mc_k >= max(1.30, clr_k - 0.025))
                        if clr_k >= 1.40 and inward_ok:
                            tier = 3
                            cost = s_here + orient_pen + end_pen
                        elif clr_k >= 1.35 and (ec_k >= clr_k - 0.04):
                            tier = 2
                            cost = s_here + orient_pen + end_pen + (1.50 - min(1.50, clr_k)) * 3.0
                        elif clr_k >= 1.25:
                            tier = 1
                            cost = s_here + orient_pen + (1.50 - min(1.50, clr_k)) * 6.0
                        else:
                            tier = 0
                            cost = s_here + (1.50 - clr_k) * 12.0
                        if tier > best_tier or (tier == best_tier and cost < best_cost):
                            best_tier = tier
                            best_cost = cost
                            best_choice = (cand_segs, idx_k, frac_k, (qx_k, qy_k))
                        if tier == 3:
                            found_gold = True
                            break
                    if found_gold:
                        break
                    acc_s += sl_k

            if best_choice is None:
                coasted_fb = _apply_tail_coast_bleed(list(ch_in.segs), si_q, trim_outward_tip=False)
                return bs.GChain(group=ch_in.group, segs=coasted_fb, is_closed=False, obj_id=ch_in.obj_id)

            sel_segs, cut_idx, cut_frac, (qx_c, qy_c) = best_choice
            if cut_idx == 0 and cut_frac <= 1e-5:
                trimmed = list(sel_segs)
            elif cut_frac >= 0.999:
                trimmed = list(sel_segs[cut_idx + 1 :])
            else:
                sg_c = sel_segs[cut_idx]
                first_rem = bs.GSeg(
                    x0=qx_c, y0=qy_c, x1=sg_c.x1, y1=sg_c.y1,
                    de=max(0.00005, sg_c.de * (1.0 - cut_frac)), f=sg_c.f, role=sg_c.role, lw=sg_c.lw,
                    accel=sg_c.accel, fan_s=sg_c.fan_s, lh=sg_c.lh,
                )
                trimmed = [first_rem] + list(sel_segs[cut_idx + 1 :])
            merged_t = _coalesce_all_micro_segs(trimmed, min_l=0.065)
            coasted_t = _apply_tail_coast_bleed(merged_t or list(sel_segs), si_q, trim_outward_tip=False)
            return bs.GChain(group=ch_in.group, segs=coasted_t, is_closed=False, obj_id=ch_in.obj_id)

        def _retract_along_printed_chain(printed_segs: List[bs.GSeg]) -> None:
            nonlocal int_retracted
            if int_retracted:
                return
            wipe_budget_len = 1.30
            wipe_pts: List[Tuple[float, float, float]] = []
            acc_l = 0.0
            for sg_rev in reversed(printed_segs):
                sl_r = math.hypot(sg_rev.x1 - sg_rev.x0, sg_rev.y1 - sg_rev.y0)
                if sl_r <= 1e-5:
                    continue
                if acc_l + sl_r <= wipe_budget_len:
                    wipe_pts.append((sg_rev.x0, sg_rev.y0, sl_r))
                    acc_l += sl_r
                else:
                    rem_l = wipe_budget_len - acc_l
                    if rem_l > 0.04:
                        t_r = rem_l / sl_r
                        wipe_pts.append((
                            sg_rev.x1 + t_r * (sg_rev.x0 - sg_rev.x1),
                            sg_rev.y1 + t_r * (sg_rev.y0 - sg_rev.y1),
                            rem_l,
                        ))
                        acc_l += rem_l
                    break
                if acc_l >= wipe_budget_len - 1e-3:
                    break
            if wipe_pts and acc_l > 0.08:
                total_w_e = min(0.06000, 0.18 * retract_dist)
                for idx_w, (wx_w, wy_w, seg_w_l) in enumerate(wipe_pts):
                    step_e = round(total_w_e * (seg_w_l / acc_l), 5)
                    if step_e > 1e-5:
                        ftok_w = " F9000" if idx_w == 0 else ""
                        _append_and_track_line(f"G1 X{wx_w:.3f} Y{wy_w:.3f} E-{step_e:.5f}{ftok_w}")
            _emit_retract()
            int_retracted = True

        rem_int = [c for c in chains if c.group == "INTERIOR" and c.segs]
        int_retracted = True
        prev_int_roles: Set[str] = set()
        prev_int_si: Optional[int] = None
        prev_printed_segs: List[bs.GSeg] = []
        while rem_int:
            bi = min(range(len(rem_int)), key=lambda i: math.hypot(rem_int[i].segs[0].x0 - cx, rem_int[i].segs[0].y0 - cy))
            raw_ic_m = rem_int.pop(bi)
            next_si = _enclosing_shell_idx((raw_ic_m.segs[0].x0, raw_ic_m.segs[0].y0))
            base_ic_m = _prepare_solid_supported_interior_chain(raw_ic_m, next_si)
            s0_base = base_ic_m.segs[0]
            next_roles = {sg.role for sg in base_ic_m.segs}
            d_jump_int = math.hypot(s0_base.x0 - cx, s0_base.y0 - cy)
            can_direct_join = (not int_retracted) and (
                d_jump_int <= 0.36
                or ("Top surface" in prev_int_roles and "Top surface" in next_roles and d_jump_int <= 0.85 and prev_int_si == next_si)
            )
            if can_direct_join:
                ic_m = base_ic_m
                if d_jump_int > 1e-5:
                    _append_and_track_line(f"M204 S{int(round(travel_accel))}")
                    _append_and_track_line(f"G1 X{s0_base.x0:.3f} Y{s0_base.y0:.3f} F{travel_speed_f:.0f}")
            else:
                _retract_along_printed_chain(prev_printed_segs)
                ic_m = _build_on_path_deep_prime_chain(base_ic_m, next_si)
                s0_m = ic_m.segs[0]
                _travel_with_hop((s0_m.x0, s0_m.y0))
                _emit_deretract()
                int_retracted = False

            _emit_chain_segs_only(ic_m)
            prev_int_roles = next_roles
            prev_int_si = _enclosing_shell_idx((cx, cy))
            prev_printed_segs = ic_m.segs

        _retract_along_printed_chain(prev_printed_segs)

        rem_sup = [c for c in chains if c.group == "SUPPORT" and c.segs]
        sup_retracted = True
        for sup_c in rem_sup:
            s0_s = sup_c.segs[0]
            d_sup = math.hypot(s0_s.x0 - cx, s0_s.y0 - cy)
            if (not sup_retracted) and d_sup <= 1.20:
                if d_sup > 1e-5:
                    _append_and_track_line(f"G1 X{s0_s.x0:.3f} Y{s0_s.y0:.3f} F{min(18000.0, travel_speed_f):.0f}")
            else:
                if not sup_retracted:
                    _emit_retract()
                _travel_with_hop((s0_s.x0, s0_s.y0))
                _emit_deretract()
                sup_retracted = False
            _emit_chain_segs_only(sup_c)
        if not sup_retracted:
            _emit_retract()

        _ensure_closed_layer_retract()
        _emit_tail_lines(ly.tail_lines, is_last_layer=is_last_layer)

    core_txt = "\n".join(out_core)
    audit = bs.compute_core_audit_stats(core_txt, init_xy=init_xy)
    audit["coupled_islands"] = coupled_islands
    audit["passthrough_islands"] = passthrough_islands
    audit["exact_total_e_mm"] = max(0.0, raw_total_e_mm)
    audit["total_e_mm"] = max(0.0, raw_total_e_mm)
    audit["total_e_m"] = audit["total_e_mm"] / 1000.0
    audit["is_p2s"] = is_p2s
    audit["is_silk"] = is_silk
    audit["retract_dist"] = retract_dist
    audit["preserve_native_interior"] = preserve_native_interior
    expected_end_bal = -retract_dist + restart_extra_acc
    if audit["z_drops"] > 0 or abs(audit["retract_end_balance"] - expected_end_bal) > 0.015:
        raise RuntimeError(
            f"Safety gate blocked output: z_drops={audit['z_drops']}, "
            f"retract_end_balance={audit['retract_end_balance']:.4f} "
            f"(expected {expected_end_bal:.4f}, raw_tracked={raw_ret_bal:.4f})."
        )

    full_out = start_clean + core_txt + "\n" + end_clean
    return _restore_eol(full_out), audit


def _ensure_parent_dir(file_path: str) -> None:
    parent = os.path.dirname(os.path.abspath(file_path))
    if parent:
        os.makedirs(parent, exist_ok=True)


def _write_atomic_text(file_path: str, content: str) -> None:
    _ensure_parent_dir(file_path)
    tmp_path = file_path + ".zstmp"
    with open(tmp_path, "w", encoding="utf-8", newline="") as fw:
        fw.write(content)
    os.replace(tmp_path, file_path)


def _is_zip_archive(file_path: str) -> bool:
    if file_path.lower().endswith(".3mf"):
        return True
    try:
        with open(file_path, "rb") as fb:
            return fb.read(4) == b"PK\x03\x04"
    except OSError:
        return False


def _update_plate_slice_info(
    slice_xml: str,
    plate_index: str,
    *,
    filament_mm: Optional[float],
    weight_g: Optional[float],
    fill_p2s_model_id: bool,
) -> str:
    """Update weight/length (and blank printer_model_id for P2S) inside a matching <plate> block."""
    pat_plate = re.compile(
        rf'(<plate\b[^>]*>\s*(?:(?!</plate>).)*?<metadata\s+key="index"\s+value="{re.escape(plate_index)}"\s*/>(?:(?!</plate>).)*?</plate>)',
        re.S,
    )

    def _patch(match: re.Match) -> str:
        blk = match.group(1)
        if fill_p2s_model_id:
            blk = re.sub(r'(key="printer_model_id"\s+value=")"', r'\g<1>N7"', blk)
        if weight_g is not None:
            blk = re.sub(r'key="weight"\s+value="[0-9.]+"', f'key="weight" value="{weight_g:.2f}"', blk, count=1)
            if blk.count("used_g=") == 1:
                blk = re.sub(r'used_g="[0-9.]+"', f'used_g="{weight_g:.2f}"', blk, count=1)
        if filament_mm is not None and blk.count("used_m=") == 1:
            blk = re.sub(r'used_m="[0-9.]+"', f'used_m="{filament_mm / 1000.0:.2f}"', blk, count=1)
        return blk

    return pat_plate.sub(_patch, slice_xml, count=1)


def _process_gcode_3mf_file(
    in_path: str,
    out_path: str,
    *,
    micro_dither_amp: float,
    clamp_silk_aux_fan: bool,
    planar_z: bool,
    preserve_native_interior: bool,
    seam_flush_max: float,
    seam_fill_boost: float,
    hole_flush_scale: float,
    seam_z_schedule: Optional[List[Tuple[float, float, float]]],
    max_kiss_len: float,
) -> Tuple[int, dict]:
    """Process all sliced Metadata/plate_*.gcode entries inside a Bambu/Orca .gcode.3mf package."""
    try:
        with zipfile.ZipFile(in_path, "r") as zf:
            entries = OrderedDict((it.filename, zf.read(it.filename)) for it in zf.infolist())
    except zipfile.BadZipFile as exc:
        raise ValueError(f"Invalid .3mf / ZIP archive: {in_path} ({exc})") from exc

    plate_re = re.compile(r"^Metadata/plate_(\d+)\.gcode$")
    plate_names = sorted(
        (fn for fn in entries if plate_re.match(fn)),
        key=lambda fn: int(plate_re.match(fn).group(1)),
    )
    if not plate_names:
        print(
            "[zeroseam] ERROR: This .3mf file does not contain sliced G-code (Metadata/plate_*.gcode). "
            "Export a sliced .gcode or .gcode.3mf first, or configure zeroseam in your slicer's "
            "Post-processing Scripts.",
            file=sys.stderr,
        )
        return 2, {"error": "unsliced_3mf", "input": os.path.basename(in_path)}

    slice_xml = entries["Metadata/slice_info.config"].decode("utf-8", errors="replace") if "Metadata/slice_info.config" in entries else None
    plate_reports: List[dict] = []
    any_modified = False

    for p_name in plate_names:
        p_idx = plate_re.match(p_name).group(1)
        raw_gc = entries[p_name].decode("utf-8", errors="replace")
        if _has_applied_marker(raw_gc):
            plate_reports.append({"plate": int(p_idx), "status": "already_applied"})
            continue

        cfg = _parse_native_slicer_config(raw_gc)
        bb = cfg["bed_bounds"]
        init_xy = (0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3]))
        new_gc, audit = process_native_bambu_gcode_text(
            raw_gc,
            micro_dither_amp=micro_dither_amp,
            clamp_silk_aux_fan=clamp_silk_aux_fan,
            planar_z=planar_z,
            preserve_native_interior=preserve_native_interior,
            seam_flush_max=seam_flush_max,
            seam_fill_boost=seam_fill_boost,
            hole_flush_scale=hole_flush_scale,
            seam_z_schedule=seam_z_schedule,
            max_kiss_len=max_kiss_len,
        )
        skipped = audit.get("skipped_reason")
        if skipped:
            plate_reports.append({"plate": int(p_idx), "skipped_reason": skipped})
            continue

        meta_info: Optional[dict] = None
        if audit.get("coupled_islands", 0) > 0:
            new_gc, meta_info = _update_gcode_header_meta(
                raw_gc,
                new_gc,
                audit["total_e_mm"],
                filament_diameter=cfg["filament_diameter"],
                update_time=False,
                init_xy=init_xy,
            )
        new_gc = _insert_applied_marker(new_gc)
        gc_bytes = new_gc.encode("utf-8")
        md5_upper = hashlib.md5(gc_bytes).hexdigest().upper()
        entries[p_name] = gc_bytes
        entries[p_name + ".md5"] = md5_upper.encode("ascii")
        any_modified = True

        if slice_xml is not None:
            slice_xml = _update_plate_slice_info(
                slice_xml,
                p_idx,
                filament_mm=meta_info["filament_mm"] if meta_info else None,
                weight_g=meta_info["weight_g"] if meta_info else None,
                fill_p2s_model_id=bool(audit.get("is_p2s")),
            )

        plate_reports.append({
            "plate": int(p_idx),
            "skipped_reason": None,
            "coupled_islands": audit.get("coupled_islands", 0),
            "passthrough_islands": audit.get("passthrough_islands", 0),
            "bambu_viewer_seam_count": audit.get("bambu_viewer_seam_count"),
            "z_drops": audit.get("z_drops"),
            "retract_dist": audit.get("retract_dist"),
            "retract_end_balance": round(float(audit.get("retract_end_balance", 0.0)), 5),
            "total_e_m": round(float(audit.get("total_e_m", 0.0)), 4),
            "md5": md5_upper,
        })

    if slice_xml is not None and any_modified:
        entries["Metadata/slice_info.config"] = slice_xml.encode("utf-8")

    same_file = os.path.abspath(in_path) == os.path.abspath(out_path)
    if any_modified or not same_file:
        _ensure_parent_dir(out_path)
        tmp_path = out_path + ".zstmp"
        deferred_si = entries.pop("Metadata/slice_info.config", None)
        with zipfile.ZipFile(tmp_path, "w", compression=zipfile.ZIP_DEFLATED) as zout:
            for fn, raw_b in entries.items():
                zout.writestr(fn, raw_b)
            if deferred_si is not None:
                zout.writestr("Metadata/slice_info.config", deferred_si)
        os.replace(tmp_path, out_path)

    return 0, {
        "version": __version__,
        "format": "gcode.3mf",
        "input": os.path.basename(in_path),
        "output": os.path.basename(out_path),
        "plates": plate_reports,
        "coupled_islands": sum(p.get("coupled_islands", 0) for p in plate_reports),
        "passthrough_islands": sum(p.get("passthrough_islands", 0) for p in plate_reports),
    }


def main() -> int:
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            try:
                stream.reconfigure(encoding="utf-8", errors="replace")
            except Exception:
                pass

    prog_name = os.path.basename(sys.argv[0]) or "zeroseam"
    parser = argparse.ArgumentParser(
        prog=prog_name,
        description=(
            "Coupled 2-wall volumetric-conserving zero-Z-seam G-code post-processor "
            "for Bambu Studio and OrcaSlicer (.gcode and sliced .gcode.3mf)."
        ),
    )
    parser.add_argument("input_file", nargs="?", help="Input .gcode or sliced .gcode.3mf path (modified in-place unless -o is set)")
    parser.add_argument("-o", "--output", default=None, help="Optional output path (keeps input untouched; creates missing parent folders)")
    parser.add_argument("--audit", action="store_true", help="Print JSON safety & coupling audit summary to stdout")
    parser.add_argument("--version", action="version", version=f"ZeroSeam-PostProcess {__version__}")
    parser.add_argument("--kiss-len", type=float, default=6.50, help="Preferred coupled wall handoff window length (mm, default: 6.50, auto-falls back on tight curves)")
    parser.add_argument("--seam-flush", type=float, default=0.0, help="Normal micro-offset at peel center (mm, positive=outward, range -0.12..0.12, default: 0.0)")
    parser.add_argument("--seam-boost", type=float, default=0.0, help="Smooth flow boost ratio at peel center (range -0.15..0.20, default: 0.0)")
    parser.add_argument("--hole-flush-scale", type=float, default=0.5, help="Scale factor for --seam-flush on inner holes (0.0 leaves holes unshifted, default: 0.5)")
    parser.add_argument("--flush-schedule", default=None, help="Optional Z-height calibration schedule `z_max:flush_mm:boost,...`")
    parser.add_argument("--dither", type=float, default=0.0, help="Sub-millimeter golden-angle circumferential dither amplitude (mm, default: 0.0)")
    parser.add_argument("--micro-saddle", action="store_true", help="Enable 32um micro-saddle Z-dip in transition (default: off / planar Z)")
    parser.add_argument("--isolate-interior", action="store_true", help="Experimental: offset sparse infill slightly from inner wall & prime deeper inside cavity")
    parser.add_argument("--keep-aux-fan", action="store_true", help="Keep M106 P2/P10 auxiliary fan commands on Bambu P2S + PLA Silk")
    args = parser.parse_args()

    if not args.input_file or not os.path.isfile(args.input_file):
        parser.error("Please provide a valid .gcode or sliced .gcode.3mf file path.")

    out_path = args.output if args.output else args.input_file
    same_file = os.path.abspath(args.input_file) == os.path.abspath(out_path)

    try:
        schedule = _parse_flush_schedule(args.flush_schedule) if args.flush_schedule else None
        common_kwargs = dict(
            micro_dither_amp=max(0.0, min(0.35, args.dither)),
            clamp_silk_aux_fan=not args.keep_aux_fan,
            planar_z=not args.micro_saddle,
            preserve_native_interior=not args.isolate_interior,
            seam_flush_max=args.seam_flush,
            seam_fill_boost=args.seam_boost,
            hole_flush_scale=args.hole_flush_scale,
            seam_z_schedule=schedule,
            max_kiss_len=args.kiss_len,
        )

        if _is_zip_archive(args.input_file):
            rc, summary = _process_gcode_3mf_file(args.input_file, out_path, **common_kwargs)
            if args.audit:
                print(json.dumps(summary, ensure_ascii=False, indent=2))
            return rc

        with open(args.input_file, "r", encoding="utf-8", errors="replace", newline="") as f:
            raw_gc = f.read()

        if _has_applied_marker(raw_gc):
            if not same_file:
                _write_atomic_text(out_path, raw_gc)
            if args.audit:
                print(json.dumps({
                    "version": __version__,
                    "status": "already_applied",
                    "input": os.path.basename(args.input_file),
                    "output": os.path.basename(out_path),
                }, ensure_ascii=False, indent=2))
            return 0

        cfg = _parse_native_slicer_config(raw_gc)
        bb = cfg["bed_bounds"]
        init_xy = (0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3]))
        new_gc, audit = process_native_bambu_gcode_text(raw_gc, **common_kwargs)
        skipped = audit.get("skipped_reason")
        if skipped == "unsupported_gcode_format":
            print(
                "[zeroseam] skipped: unsupported G-code format "
                "(expected Bambu Studio / OrcaSlicer '; CHANGE_LAYER' markers; PrusaSlicer support is planned). "
                "File left unchanged.",
                file=sys.stderr,
            )
            if not same_file:
                _write_atomic_text(out_path, raw_gc)
        else:
            if skipped:
                print(f"[zeroseam] skipped ({skipped}).", file=sys.stderr)
            elif audit.get("coupled_islands", 0) > 0:
                new_gc, _ = _update_gcode_header_meta(
                    raw_gc,
                    new_gc,
                    audit["total_e_mm"],
                    filament_diameter=cfg["filament_diameter"],
                    update_time=False,
                    init_xy=init_xy,
                )
            new_gc = _insert_applied_marker(new_gc)
            _write_atomic_text(out_path, new_gc)

        if args.audit:
            summary = {
                "version": __version__,
                "format": "gcode",
                "input": os.path.basename(args.input_file),
                "output": os.path.basename(out_path),
                "skipped_reason": skipped,
                "coupled_islands": audit.get("coupled_islands", 0),
                "passthrough_islands": audit.get("passthrough_islands", 0),
                "bambu_viewer_seam_count": audit.get("bambu_viewer_seam_count"),
                "z_drops": audit.get("z_drops"),
                "retract_dist": audit.get("retract_dist"),
                "retract_end_balance": audit.get("retract_end_balance"),
                "total_e_m": round(float(audit.get("total_e_m", 0.0)), 4),
            }
            print(json.dumps(summary, ensure_ascii=False, indent=2))
        return 0
    except (ValueError, RuntimeError) as exc:
        print(f"[zeroseam] ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
