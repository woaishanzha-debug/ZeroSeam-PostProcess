#!/usr/bin/env python3
"""
gcode_core.py
Core G-code parser, arc chordalizer, closed-loop geometric sampler,
polygon helpers, and hardware safety auditor for ZeroSeam-PostProcess.

Pure Python 3 standard library only (zero external dependencies).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
import re
from typing import Dict, List, Optional, Tuple

PLATE_CX = 128.0


PLATE_CY = 128.0


RE_X = re.compile(r"X([-0-9.]+)")


RE_Y = re.compile(r"Y([-0-9.]+)")


RE_Z = re.compile(r"Z([-0-9.]+)")


RE_E = re.compile(r"E([-0-9.]+)")


RE_F = re.compile(r"F([-0-9.]+)")


RE_I = re.compile(r"I([-0-9.]+)")


RE_J = re.compile(r"J([-0-9.]+)")


def infer_retract_dist_from_gcode(gcode_txt: str, fallback: float = 0.80) -> float:
    """Detect full retraction travel (e.g. 0.50 or 0.80 mm) from the core print section."""
    extra_restart = 0.0
    cfg_window = gcode_txt if len(gcode_txt) <= 200000 else (gcode_txt[:120000] + "\n" + gcode_txt[-80000:])
    for key in ("filament_retract_restart_extra", "retract_restart_extra"):
        m_ex = re.search(rf"^;\s*{key}\s*=\s*([^\r\n]+)", cfg_window, re.M)
        if m_ex:
            tok = re.split(r"[,;]", m_ex.group(1).strip(), maxsplit=1)[0].strip().strip('"').strip("'")
            if tok and tok.lower() != "nil":
                try:
                    extra_restart = float(tok)
                    break
                except ValueError:
                    pass
    idx_start = gcode_txt.find("; CHANGE_LAYER")
    if idx_start < 0:
        idx_start = 0
    sample = gcode_txt[idx_start : idx_start + 160000]
    pos_counts: dict[float, int] = {}
    neg_counts: dict[float, int] = {}
    for ln in sample.splitlines():
        is_p, ev = _is_pure_e_cmd(ln.strip())
        if not is_p:
            continue
        if 0.15 <= ev <= 3.5:
            rv_p = round(max(0.15, ev - extra_restart), 2)
            pos_counts[rv_p] = pos_counts.get(rv_p, 0) + 1
        elif -3.5 <= ev <= -0.15:
            rv_n = round(-ev, 2)
            neg_counts[rv_n] = neg_counts.get(rv_n, 0) + 1
    if pos_counts:
        return max(pos_counts.items(), key=lambda kv: kv[1])[0]
    if neg_counts:
        return max(neg_counts.items(), key=lambda kv: kv[1])[0]
    return fallback


def _clean_extrusion_lh(val: float, fallback: float = 0.16) -> float:
    """保留原生有效层高 (0.04..0.36mm，如 0.08 / 0.16 / 0.2 / 0.278014)，过滤交叉层 Z-delta (<0.038) 与 Bridge (0.4)。"""
    if val < 0.038 or val > 0.36:
        return fallback
    for ref in (0.08, 0.12, 0.16, 0.2, 0.24, 0.28):
        if abs(val - ref) < 1e-4:
            return ref
    return round(val, 6)


def _fmt_lh_tag(val: float) -> str:
    return f"{round(val, 6):g}"


@dataclass
class ExtrudeUnit:
    """回抽闭环内的独立原生挤出单元（进入前已回抽，结束时回抽完毕）。"""

    z_height: float
    layer_height: float
    lines: list[str] = field(default_factory=list)
    x_min: float = 1e9
    x_max: float = -1e9
    y_min: float = 1e9
    y_max: float = -1e9
    has_extrusion: bool = False
    retract_delta: float = 0.0
    unretract_delta: float = 0.0
    wipe_e_sum: float = 0.0


@dataclass
class ParsedLayer:
    z_height: float
    layer_height: float
    preamble_lines: list[str] = field(default_factory=list)
    units: list[ExtrudeUnit] = field(default_factory=list)
    tail_lines: list[str] = field(default_factory=list)


def _is_pure_e_cmd(line: str) -> tuple[bool, float]:
    if not line.startswith(("G0 ", "G1 ")):
        return False, 0.0
    if "X" in line or "Y" in line or "Z" in line:
        return False, 0.0
    em = RE_E.search(line)
    if not em:
        return False, 0.0
    return True, float(em.group(1))


def _is_xy_move(line: str) -> bool:
    return line.startswith(("G0 ", "G1 ", "G2 ", "G3 ")) and ("X" in line or "Y" in line)


def _extract_layer_header(lines: list[str]) -> tuple[float, float, list[str], list[str]]:
    """
    分离层头元信息与体部指令。
    返回 (z_height, layer_height, meta_lines, body_lines)。
    """
    z_h = 0.0
    l_h = 0.16
    meta_lines: list[str] = []
    body_start = 0
    for i, ln in enumerate(lines):
        s = ln.strip()
        if not s:
            continue
        if s.startswith("; Z_HEIGHT:"):
            z_h = float(s.split(":", 1)[1].strip())
            meta_lines.append(ln)
            continue
        if s.startswith("; LAYER_HEIGHT:"):
            l_h = float(s.split(":", 1)[1].strip())
            meta_lines.append(f"; LAYER_HEIGHT: {_fmt_lh_tag(l_h)}")
            continue
        if s.startswith(";") and not s.startswith(("; WIPE_START", "; FEATURE:", "; OBJECT_ID:", "; open powerlost", "; close powerlost")):
            meta_lines.append(ln)
            continue
        body_start = i
        break
    else:
        body_start = len(lines)
    return z_h, l_h, meta_lines, lines[body_start:]


def _split_prev_tail_from_block(
    block_lines: list[str],
    prev_needs_retract: bool,
    retract_dist: float,
    retract_needed: float | None = None,
) -> tuple[list[str], list[str]]:
    """
    若上一层在 `; CHANGE_LAYER` 前尚未完成 WIPE+回抽+螺旋抬升（包括 `M73 P.. R..` 插在 `; WIPE_END` 与 `G1 E-.04` 之间的情况），
    则从当前层体部最前端精确剥离属于上一层结尾的 WIPE/retract/Z-lift 指令，使上一层严格闭合在 `-retract_dist`。
    """
    if not block_lines:
        return [], []

    target_neg = -(retract_dist if retract_needed is None else max(0.0, retract_needed))
    tail: list[str] = []
    kept_front: list[str] = []
    cur_e_delta = 0.0
    in_wipe = False
    idx = 0
    n = len(block_lines)

    need_tail_capture = prev_needs_retract
    while idx < n:
        ln = block_lines[idx]
        s = ln.strip()
        if s == "; WIPE_START":
            need_tail_capture = True
            in_wipe = True
            tail.append(ln)
            idx += 1
            continue
        if s == "; WIPE_END":
            in_wipe = False
            tail.append(ln)
            idx += 1
            continue
        if in_wipe:
            em = RE_E.search(ln)
            if em:
                cur_e_delta += float(em.group(1))
            tail.append(ln)
            idx += 1
            continue

        is_pure, ev = _is_pure_e_cmd(ln)
        if need_tail_capture:
            if is_pure and ev < 0.0:
                cur_e_delta += ev
                tail.append(ln)
                idx += 1
                if cur_e_delta <= target_neg + 0.005:
                    # 回抽已足额闭合，顺带吸收紧接的 M204 / G17 / 纯 Z 抬升（不含 XY travel）
                    while idx < n:
                        nxt = block_lines[idx].strip()
                        if nxt.startswith(("M204 ", "G17")) or (
                            nxt.startswith(("G0 Z", "G1 Z", "G2 Z", "G3 Z"))
                            and "X" not in nxt
                            and "Y" not in nxt
                            and "E" not in nxt
                        ):
                            tail.append(block_lines[idx])
                            idx += 1
                        else:
                            break
                    break
                continue
            if not is_pure and not _is_xy_move(ln):
                # 注意区分进度百分比 `M73 P97 R1`（常插在 WIPE_END 与 G1 E-.04 之间）与换层宏 `M73 L..` / `M991`
                if s.startswith("M73 P"):
                    kept_front.append(ln)
                    idx += 1
                    continue
                if s.startswith(("M73 L", "M73\t", "M991", "; layer num", "; update layer", ";=", ";---", "M62", "M1002", "M106 P10")) or s == "":
                    break
                tail.append(ln)
                idx += 1
                continue
            break
        else:
            break

    return tail, kept_front + block_lines[idx:]


def _find_core_bounds(gcode_txt: str) -> tuple[int, int]:
    """Locate (core_start, core_end) for Bambu Studio / OrcaSlicer G-code (including Klipper/Marlin end macros)."""
    m_first = re.search(r"^; CHANGE_LAYER\b", gcode_txt, re.M)
    if not m_first:
        return -1, -1
    idx_first = m_first.start()
    idx_last = gcode_txt.rfind("; CHANGE_LAYER")
    tail = gcode_txt[idx_last:]

    for pat in (
        r"^; FEATURE:\s*Custom\r?\n; MACHINE_END_GCODE_START\b",
        r"^; MACHINE_END_GCODE_START\b",
    ):
        matches = list(re.finditer(pat, tail, re.M))
        if matches:
            return idx_first, idx_last + matches[-1].start()

    for pat in (
        r"^; (?:END_GCODE_START|EXECUTABLE_BLOCK_END)\b",
    ):
        m = re.search(pat, tail, re.M)
        if m:
            return idx_first, idx_last + m.start()

    # Fallback for OrcaSlicer Klipper/Voron profiles using PRINT_END / END_PRINT after the final extrusion move
    last_ext_end = 0
    for m in re.finditer(r"^(?:G1|G2|G3)\s+[^\r\n]*[XY][^\r\n]*E([0-9.]+)", tail, re.M):
        try:
            if float(m.group(1)) > 0.0:
                last_ext_end = m.end()
        except ValueError:
            pass
    m_macro = re.search(r"^(?:PRINT_END|END_PRINT)\b", tail[last_ext_end:], re.M)
    if m_macro:
        return idx_first, idx_last + last_ext_end + m_macro.start()

    m_tail_meta = re.search(r"^; (?:filament used \[mm\]|CONFIG_BLOCK_START)\b", tail[last_ext_end:], re.M)
    if m_tail_meta:
        return idx_first, idx_last + last_ext_end + m_tail_meta.start()

    return idx_first, -1


def parse_native_gcode_layers(
    gcode_txt: str,
    retract_dist: float,
    init_xy: tuple[float, float] = (PLATE_CX, PLATE_CY),
) -> tuple[str, list[ParsedLayer], str]:
    """
    Parse Bambu Studio / OrcaSlicer G-code into (start_macro, layers, end_macro).
    Each ParsedLayer begins and ends in the retracted state and groups body lines into closed ExtrudeUnits.
    """
    idx_first, idx_end = _find_core_bounds(gcode_txt)
    if idx_first == -1 or idx_end == -1:
        raise RuntimeError(
            "Unsupported G-code layout: missing '; CHANGE_LAYER' or end-of-print boundary markers "
            "(expected Bambu Studio or OrcaSlicer output)."
        )

    start_macro = gcode_txt[:idx_first]
    core_txt = gcode_txt[idx_first:idx_end]
    end_macro = gcode_txt[idx_end:]

    raw_blocks = core_txt.split("; CHANGE_LAYER")[1:]
    parsed_layers: list[ParsedLayer] = []

    # Step A: 按层拆出 preamble / raw_body，把越过 ; CHANGE_LAYER 的上层 WIPE+回抽（含 0.04mm 尾段）归位回上一层末尾
    staged: list[tuple[float, float, list[str], list[str]]] = []
    prev_unretracted = False
    prev_retract_deficit = 0.0

    for b_idx, blk in enumerate(raw_blocks):
        lines = blk.splitlines()
        z_h, l_h, header_comments, rest = _extract_layer_header(lines)

        # 分出可能跨层延迟发射的 WIPE / 回抽尾巴（含 95% retract_before_wipe 剩余的 G1 E-.04）
        if b_idx > 0 and prev_unretracted:
            tail, remaining = _split_prev_tail_from_block(
                rest,
                True,
                retract_dist,
                retract_needed=prev_retract_deficit,
            )
            if tail:
                staged[-1][3].extend(tail)
            rest = remaining

        staged.append((z_h, l_h, header_comments, list(rest)))

        # 扫一遍 rest 的回抽闭环状态，计算距离完整回抽态 (-retract_dist) 还差多少回抽行程
        e_rel = 0.0 if b_idx == 0 else -retract_dist
        in_w = False
        for ln in rest:
            s = ln.strip()
            if s == "; WIPE_START":
                in_w = True
                continue
            if s == "; WIPE_END":
                in_w = False
                continue
            if in_w:
                em = RE_E.search(ln)
                if em:
                    e_rel += float(em.group(1))
                continue
            is_p, ev = _is_pure_e_cmd(ln)
            if is_p:
                e_rel += ev
        prev_retract_deficit = max(0.0, e_rel + retract_dist)
        prev_unretracted = prev_retract_deficit > 0.005

    # Step B: 对每一层提取出层间前置非挤出命令(如 M73, M991, P2S layer_change) 以及 独立回抽闭环 ExtrudeUnit
    cur_x, cur_y = init_xy
    for l_idx, (z_h, l_h, hdr_comments, body_lines) in enumerate(staged):
        pl = ParsedLayer(z_height=z_h, layer_height=l_h)
        preamble: list[str] = ["; CHANGE_LAYER", f"; Z_HEIGHT: {z_h:g}", f"; LAYER_HEIGHT: {_fmt_lh_tag(l_h)}"]
        # hdr_comments 里剔除原 ; Z_HEIGHT / ; LAYER_HEIGHT（已标准化输出）
        for hc in hdr_comments:
            st = hc.strip()
            if st.startswith(("; Z_HEIGHT:", "; LAYER_HEIGHT:")):
                continue
            if st:
                preamble.append(hc)

        # Layer 0 前置 M73/M991/层变化模板 & 首条 G1 E-R (进入回抽状态) 留在 Layer 0 preamble
        idx = 0
        n = len(body_lines)
        units: list[ExtrudeUnit] = []
        # 将首个 XY 空驶 (或回抽) 前的控制行并入 preamble
        if l_idx == 0:
            found_init_ret = False
            while idx < n:
                ln = body_lines[idx]
                is_p, ev = _is_pure_e_cmd(ln)
                if is_p and ev < 0.0 and not found_init_ret:
                    preamble.append(ln)
                    found_init_ret = True
                    idx += 1
                    continue
                if found_init_ret and _is_xy_move(ln):
                    break
                if not found_init_ret and _is_xy_move(ln):
                    break
                preamble.append(ln)
                idx += 1
        else:
            # 后续层：先收集层变更脚本与 M73/M991/OBJECT_ID，直到首条移动或挤出开始
            while idx < n:
                ln = body_lines[idx]
                s = ln.strip()
                if _is_xy_move(ln) or s.startswith("; FEATURE:"):
                    break
                is_p, ev = _is_pure_e_cmd(ln)
                if is_p and ev > 0.1:
                    break
                if s.startswith("; close powerlost") or s.startswith("M1003 ") or s.startswith("M981 "):
                    break
                preamble.append(ln)
                idx += 1

        pl.preamble_lines = preamble

        # 剩余行按回抽闭环切分成 ExtrudeUnit，同时继承跨单元 Active FEATURE / LINE_WIDTH，防止分岛后特征丢失！
        cur_lines: list[str] = []
        cur_unit = ExtrudeUnit(z_height=z_h, layer_height=l_h)
        unit_extruding = False
        in_wipe = False
        wipe_e = 0.0
        saw_post_wipe_tail = False
        active_feature = ""
        active_lw = ""
        for p_ln in preamble:
            ps = p_ln.strip()
            if ps.startswith("; FEATURE: "):
                active_feature = ps
            elif ps.startswith("; LINE_WIDTH: "):
                active_lw = ps
        unit_start_feature = active_feature
        unit_start_lw = active_lw

        def _has_tag_before_ext(lines_in: list[str], prefix_tag: str) -> bool:
            for l in lines_in:
                ls = l.strip()
                if ls.startswith(prefix_tag):
                    return True
                if ls.startswith(("G1 ", "G2 ", "G3 ")) and "E" in ls and ("X" in ls or "Y" in ls):
                    return False
            return False

        def flush_unit() -> None:
            nonlocal cur_unit, cur_lines, unit_extruding, wipe_e, saw_post_wipe_tail, unit_start_feature, unit_start_lw
            if cur_lines:
                # 检查是否全是非挤出收尾 (如 M1003 S0 / M106 S0 / M981)
                if cur_unit.has_extrusion:
                    prefix: list[str] = []
                    if unit_start_feature and not _has_tag_before_ext(cur_lines, "; FEATURE:"):
                        prefix.append(unit_start_feature)
                    if unit_start_lw and not _has_tag_before_ext(cur_lines, "; LINE_WIDTH:"):
                        prefix.append(unit_start_lw)
                    cur_unit.lines = prefix + cur_lines if prefix else cur_lines
                    units.append(cur_unit)
                else:
                    pl.tail_lines.extend(cur_lines)
            cur_lines = []
            cur_unit = ExtrudeUnit(z_height=z_h, layer_height=l_h)
            unit_extruding = False
            wipe_e = 0.0
            saw_post_wipe_tail = False
            unit_start_feature = active_feature
            unit_start_lw = active_lw

        while idx < n:
            ln = body_lines[idx]
            s = ln.strip()
            if s.startswith("; FEATURE: "):
                active_feature = s
            elif s.startswith("; LINE_WIDTH: "):
                active_lw = s
            cur_lines.append(ln)

            if s == "; WIPE_START":
                in_wipe = True
                wipe_e = 0.0
                idx += 1
                continue
            if s == "; WIPE_END":
                in_wipe = False
                cur_unit.wipe_e_sum += wipe_e
                idx += 1
                continue

            if in_wipe:
                xm = RE_X.search(ln)
                ym = RE_Y.search(ln)
                em = RE_E.search(ln)
                if xm:
                    cur_x = float(xm.group(1))
                if ym:
                    cur_y = float(ym.group(1))
                if em:
                    ev = float(em.group(1))
                    wipe_e += ev
                    cur_unit.retract_delta += -ev
                idx += 1
                continue

            is_p, ev = _is_pure_e_cmd(ln)
            if is_p:
                if ev > 0.05:
                    unit_extruding = True
                    cur_unit.unretract_delta += ev
                elif ev < 0.0:
                    cur_unit.retract_delta += -ev
                    # 完成本 ExtrudeUnit 的最终回抽！
                    # 顺手吸收紧随的 M204 / G17 / 螺旋 Z-hop (不含新 XY travel)
                    j = idx + 1
                    while j < n:
                        nxt = body_lines[j].strip()
                        if nxt.startswith(("M204 ", "G17")) or (
                            nxt.startswith(("G0 Z", "G1 Z", "G2 Z", "G3 Z"))
                            and "X" not in nxt
                            and "Y" not in nxt
                            and "E" not in nxt
                        ):
                            cur_lines.append(body_lines[j])
                            j += 1
                        else:
                            break
                    idx = j
                    flush_unit()
                    continue
                idx += 1
                continue

            if s.startswith(("G0 ", "G1 ", "G2 ", "G3 ")):
                xm = RE_X.search(ln)
                ym = RE_Y.search(ln)
                em = RE_E.search(ln)
                if xm:
                    cur_x = float(xm.group(1))
                if ym:
                    cur_y = float(ym.group(1))
                if em and float(em.group(1)) > 0.0:
                    cur_unit.has_extrusion = True
                    cur_unit.x_min = min(cur_unit.x_min, cur_x)
                    cur_unit.x_max = max(cur_unit.x_max, cur_x)
                    cur_unit.y_min = min(cur_unit.y_min, cur_y)
                    cur_unit.y_max = max(cur_unit.y_max, cur_y)
            idx += 1

        if cur_lines:
            flush_unit()

        pl.units = units
        parsed_layers.append(pl)

    return start_macro, parsed_layers, end_macro


def _subdivide_arc_to_g1(
    x0: float,
    y0: float,
    z0: float,
    x1: float,
    y1: float,
    z1: float,
    i_off: float,
    j_off: float,
    e_total: float,
    is_cw: bool,
    step_mm: float = 0.35,
) -> list[tuple[float, float, float, float]]:
    """将 Bambu G2/G3 圆弧严格等弧长插值为分段 G1，总 E 增量精准守恒。"""
    cx = x0 + i_off
    cy = y0 + j_off
    r0 = math.hypot(x0 - cx, y0 - cy)
    r1 = math.hypot(x1 - cx, y1 - cy)
    if r0 < 1e-4:
        return [(x1, y1, z1, e_total)]
    a0 = math.atan2(y0 - cy, x0 - cx)
    a1 = math.atan2(y1 - cy, x1 - cx)
    if is_cw:
        da = a1 - a0
        while da >= 0.0:
            da -= 2.0 * math.pi
    else:
        da = a1 - a0
        while da <= 0.0:
            da += 2.0 * math.pi

    r_avg = 0.5 * (r0 + r1)
    short_arc = abs(da) * r_avg
    full_circ = 2.0 * math.pi * r_avg
    is_wrapped_full_circle = (
        (abs(x1 - x0) < 1e-4 and abs(y1 - y0) < 1e-4 and abs(da) < 1e-4)
        or (
            e_total > 0.0
            and short_arc < min(0.60, 0.15 * full_circ)
            and e_total > max(0.025, 0.35 * short_arc)
            and (e_total / max(1e-4, full_circ)) >= 0.004
        )
    )
    if is_wrapped_full_circle:
        da = -2.0 * math.pi if is_cw else 2.0 * math.pi

    arc_len = abs(da) * r_avg
    n_seg = max(1, int(math.ceil(arc_len / max(0.15, step_mm))))
    pts: list[tuple[float, float, float, float]] = []
    e_used = 0.0
    for k in range(1, n_seg + 1):
        u = k / n_seg
        ang = a0 + da * u
        rk = (1.0 - u) * r0 + u * r1
        px = x1 if k == n_seg else cx + rk * math.cos(ang)
        py = y1 if k == n_seg else cy + rk * math.sin(ang)
        pz = z1 if k == n_seg else z0 + (z1 - z0) * u
        if k == n_seg:
            de = e_total - e_used
        else:
            de = e_total / n_seg
            e_used += de
        pts.append((px, py, pz, de))
    return pts


WALL_ROLES = {"Outer wall", "Inner wall", "Overhang wall"}


@dataclass
class GSeg:
    x0: float
    y0: float
    x1: float
    y1: float
    de: float
    f: float
    role: str
    lw: float
    accel: float = 0.0
    fan_s: int = -1
    lh: float = 0.16


@dataclass
class GChain:
    group: str  # "OUTER", "INNER", "INTERIOR"
    segs: list[GSeg]
    is_closed: bool = False
    is_hole: bool = False
    parent_idx: int = -1
    obj_id: int | None = None


def _chordalize_section_lines(
    section_lines: list[str],
    init_xy: tuple[float, float],
    z_val: float,
    step_mm: float = 0.25,
) -> list[str]:
    """[Pre-Pass 0] 若输入 G-code 开启了 G2/G3 圆弧拟合，先等弧长弦化为直线 G1，保证提取闭合轮廓不丢环且 E 严格守恒。"""
    cx, cy, cz = init_xy[0], init_xy[1], z_val
    cur_f = 2700.0
    has_arc = any(ln.lstrip().startswith(("G2 ", "G3 ")) for ln in section_lines)
    if not has_arc:
        return section_lines
    out: list[str] = []
    for ln in section_lines:
        s = ln.strip()
        if s.startswith(("G2 ", "G3 ")):
            is_cw = s.startswith("G2 ")
            fm = RE_F.search(s)
            if fm:
                cur_f = float(fm.group(1))
            xm = RE_X.search(s)
            ym = RE_Y.search(s)
            zm = RE_Z.search(s)
            im = RE_I.search(s)
            jm = RE_J.search(s)
            em = RE_E.search(s)
            nx = float(xm.group(1)) if xm else cx
            ny = float(ym.group(1)) if ym else cy
            nz = float(zm.group(1)) if zm else cz
            ev = float(em.group(1)) if em else 0.0
            if (im or jm) and ev > 0.0:
                ioff = float(im.group(1)) if im else 0.0
                joff = float(jm.group(1)) if jm else 0.0
                pts = _subdivide_arc_to_g1(cx, cy, cz, nx, ny, nz, ioff, joff, ev, is_cw=is_cw, step_mm=step_mm)
                first_f = True
                for px, py, pz, de in pts:
                    z_tok = f" Z{pz:.3f}" if abs(pz - cz) > 1e-4 else ""
                    f_tok = f" F{cur_f:.0f}" if (first_f and fm) else ""
                    first_f = False
                    out.append(f"G1 X{px:.3f} Y{py:.3f}{z_tok} E{de:.5f}{f_tok}")
                    cz = pz
                cx, cy = nx, ny
                continue
            cx, cy, cz = nx, ny, nz
            out.append(ln)
            continue
        if s.startswith(("G0 ", "G1 ")):
            fm = RE_F.search(s)
            if fm:
                cur_f = float(fm.group(1))
            xm = RE_X.search(s)
            ym = RE_Y.search(s)
            zm = RE_Z.search(s)
            if xm:
                cx = float(xm.group(1))
            if ym:
                cy = float(ym.group(1))
            if zm:
                cz = float(zm.group(1))
        out.append(ln)
    return out


def _poly_signed_area(pts: list[tuple[float, float]]) -> float:
    n = len(pts)
    acc = 0.0
    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % n]
        acc += x0 * y1 - x1 * y0
    return 0.5 * acc


def _point_in_poly(pt: tuple[float, float], poly: list[tuple[float, float]]) -> bool:
    px, py = pt
    inside = False
    n = len(poly)
    j = n - 1
    for i in range(n):
        xi, yi = poly[i]
        xj, yj = poly[j]
        if ((yi > py) != (yj > py)) and (px < (xj - xi) * (py - yi) / (yj - yi + 1e-15) + xi):
            inside = not inside
        j = i
    return inside


def _reverse_chain_segs(segs: list[GSeg]) -> list[GSeg]:
    rev: list[GSeg] = []
    for s in reversed(segs):
        rev.append(
            GSeg(
                x0=s.x1,
                y0=s.y1,
                x1=s.x0,
                y1=s.y0,
                de=s.de,
                f=s.f,
                role=s.role,
                lw=s.lw,
                accel=s.accel,
                fan_s=s.fan_s,
                lh=s.lh,
            )
        )
    return rev


def _avg_e_per_mm(segs: list[GSeg]) -> float:
    tot_l = sum(math.hypot(s.x1 - s.x0, s.y1 - s.y0) for s in segs)
    tot_e = sum(s.de for s in segs)
    return (tot_e / tot_l) if tot_l > 1e-4 else 0.032


def _chain_len(segs: list[GSeg]) -> float:
    return sum(math.hypot(s.x1 - s.x0, s.y1 - s.y0) for s in segs)


def _extract_chains_from_section(
    section_lines: list[str],
    init_xy: tuple[float, float],
    init_accel: float = 0.0,
    init_fan_s: int = -1,
    init_lh: float = 0.16,
    init_sup_lh: float = 0.278014,
) -> tuple[list[GChain], tuple[float, float], list[str], float, int, float, float]:
    cx, cy = init_xy
    cur_f = 2700.0
    cur_role = "Internal solid infill"
    cur_lw = 0.42
    cur_accel = init_accel
    cur_fan_s = init_fan_s
    cur_lh = _clean_extrusion_lh(init_lh, 0.16)
    last_model_lh = cur_lh
    last_sup_lh = _clean_extrusion_lh(init_sup_lh, cur_lh)
    seen_body_lh = False
    sec_aux_lines: list[str] = []
    cur_obj_id: int | None = None
    in_wipe = False
    chains: list[GChain] = []
    cur_group = ""
    cur_segs: list[GSeg] = []

    def role_to_group(r: str) -> str:
        if r in ("Outer wall", "Overhang wall"):
            return "OUTER"
        if r == "Inner wall":
            return "INNER"
        if r in ("Support", "Support interface", "Support transition", "Floating vertical shell", "Skirt", "Brim"):
            return "SUPPORT"
        return "INTERIOR"

    def flush_cur() -> None:
        nonlocal cur_segs, cur_group
        if not cur_segs:
            return
        is_closed = False
        if cur_group in ("OUTER", "INNER") and len(cur_segs) >= 6:
            gap = math.hypot(cur_segs[-1].x1 - cur_segs[0].x0, cur_segs[-1].y1 - cur_segs[0].y0)
            if gap <= 0.45:
                is_closed = True
                if gap > 0.005:
                    avg_e = _avg_e_per_mm(cur_segs)
                    last = cur_segs[-1]
                    cur_segs.append(
                        GSeg(
                            x0=last.x1,
                            y0=last.y1,
                            x1=cur_segs[0].x0,
                            y1=cur_segs[0].y0,
                            de=max(0.0001, gap * avg_e),
                            f=last.f,
                            role=last.role,
                            lw=last.lw,
                            accel=last.accel,
                            fan_s=last.fan_s,
                            lh=last.lh,
                        )
                    )
        chains.append(GChain(group=cur_group, segs=cur_segs, is_closed=is_closed, obj_id=cur_obj_id))
        cur_segs = []
        cur_group = ""

    for ln in section_lines:
        s = ln.strip()
        if s.startswith("M204 "):
            am = re.search(r"S([0-9.]+)", s)
            if am:
                cur_accel = float(am.group(1))
            continue
        if s.startswith("M106 "):
            if " P" in (" " + s[4:]):
                if s not in sec_aux_lines:
                    sec_aux_lines.append(s)
            else:
                fm_s = re.search(r"S([0-9.]+)", s)
                if fm_s:
                    cur_fan_s = int(round(float(fm_s.group(1))))
            continue
        if s.startswith("; OBJECT_ID:"):
            try:
                new_oid = int(s.split(":", 1)[1].strip())
            except ValueError:
                new_oid = cur_obj_id
            if cur_segs and new_oid != cur_obj_id:
                flush_cur()
            cur_obj_id = new_oid
            continue
        if s == "; WIPE_START":
            if cur_segs:
                flush_cur()
            in_wipe = True
            continue
        if s == "; WIPE_END":
            in_wipe = False
            continue
        if in_wipe:
            if s.startswith(("G0 ", "G1 ", "G2 ", "G3 ")):
                xm_w = RE_X.search(s)
                ym_w = RE_Y.search(s)
                if xm_w:
                    cx = float(xm_w.group(1))
                if ym_w:
                    cy = float(ym_w.group(1))
            continue
        if s.startswith("; FEATURE: "):
            cur_role = s[11:].strip()
            g_new = role_to_group(cur_role)
            if cur_segs and g_new != cur_group:
                flush_cur()
            continue
        if s.startswith("; LAYER_HEIGHT:"):
            try:
                raw_lh = float(s.split(":", 1)[1].strip())
                clean_v = _clean_extrusion_lh(raw_lh, -1.0)
                if clean_v > 0.0:
                    cur_lh = clean_v
                    seen_body_lh = True
                    if role_to_group(cur_role) == "SUPPORT":
                        last_sup_lh = clean_v
                    else:
                        last_model_lh = clean_v
            except Exception:
                pass
            continue
        if s.startswith("; LINE_WIDTH: "):
            try:
                cur_lw = float(s.split(":", 1)[1].strip())
            except Exception:
                pass
            continue
        if s.startswith(("G0 ", "G1 ", "G2 ", "G3 ")):
            fm = RE_F.search(s)
            if fm:
                cur_f = float(fm.group(1))
            xm = RE_X.search(s)
            ym = RE_Y.search(s)
            em = RE_E.search(s)
            nx = float(xm.group(1)) if xm else cx
            ny = float(ym.group(1)) if ym else cy
            ev = float(em.group(1)) if em else 0.0
            if (xm or ym) and ev > 0.0:
                d_xy = math.hypot(nx - cx, ny - cy)
                if d_xy > 1e-5:
                    g_now = role_to_group(cur_role)
                    if cur_segs:
                        jump = math.hypot(cx - cur_segs[-1].x1, cy - cur_segs[-1].y1)
                        if g_now != cur_group or jump > 0.35:
                            flush_cur()
                    if not cur_segs:
                        cur_group = g_now
                    seg_lh = cur_lh
                    if not seen_body_lh and g_now == "SUPPORT":
                        seg_lh = last_sup_lh
                    cur_segs.append(
                        GSeg(
                            x0=cx,
                            y0=cy,
                            x1=nx,
                            y1=ny,
                            de=ev,
                            f=cur_f,
                            role=cur_role,
                            lw=cur_lw,
                            accel=cur_accel,
                            fan_s=cur_fan_s,
                            lh=seg_lh,
                        )
                    )
            elif (xm or ym) and ev <= 0.0:
                if math.hypot(nx - cx, ny - cy) > 0.35 and cur_segs:
                    flush_cur()
            elif ev < -0.05 and cur_segs:
                flush_cur()
            cx, cy = nx, ny

    flush_cur()
    return chains, (cx, cy), sec_aux_lines, cur_accel, cur_fan_s, last_model_lh, last_sup_lh


class _ClosedLoopSampler:
    """面向任意闭合多边形 G-code 环的弧长重采样、局部转向角与子链切片器。"""

    def __init__(self, segs: list[GSeg]) -> None:
        self.segs: list[GSeg] = [s for s in segs if math.hypot(s.x1 - s.x0, s.y1 - s.y0) > 1e-6]
        if not self.segs:
            self.segs = list(segs)
        self.lens = [max(1e-6, math.hypot(s.x1 - s.x0, s.y1 - s.y0)) for s in self.segs]
        self.cum = [0.0]
        for sl in self.lens:
            self.cum.append(self.cum[-1] + sl)
        self.perim = self.cum[-1]
        self.pts = [(s.x0, s.y0) for s in self.segs]
        self.signed_area = _poly_signed_area(self.pts)

    def _find_seg_idx(self, s_mod: float) -> tuple[int, float]:
        lo, hi = 0, len(self.segs) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if self.cum[mid + 1] < s_mod:
                lo = mid + 1
            else:
                hi = mid
        sl = self.lens[lo]
        t = max(0.0, min(1.0, (s_mod - self.cum[lo]) / sl))
        return lo, t

    def eval_at(self, s_arc: float) -> tuple[float, float, float, float, float, float, float, str]:
        """返回 (x, y, tx, ty, e_per_mm, f, lw, role)。"""
        s_mod = s_arc % self.perim
        idx, t = self._find_seg_idx(s_mod)
        sg = self.segs[idx]
        sl = self.lens[idx]
        dx = sg.x1 - sg.x0
        dy = sg.y1 - sg.y0
        x = sg.x0 + t * dx
        y = sg.y0 + t * dy
        return (x, y, dx / sl, dy / sl, sg.de / sl, sg.f, sg.lw, sg.role)

    def eval_motion_at(self, s_arc: float) -> tuple[float, float]:
        """返回指定弧长处的原生 (accel, fan_s)。"""
        s_mod = s_arc % self.perim
        idx, _ = self._find_seg_idx(s_mod)
        sg = self.segs[idx]
        return sg.accel, sg.fan_s

    def eval_lh_at(self, s_arc: float) -> float:
        """返回指定弧长处的原生层高 lh。"""
        s_mod = s_arc % self.perim
        idx, _ = self._find_seg_idx(s_mod)
        return self.segs[idx].lh

    def turn_angle_deg(self, s_arc: float, window: float = 3.2) -> float:
        """计算以 s_arc 为中心、总跨度 window 的切向转向角绝对值（平滑三角面噪声）。"""
        hw = min(0.22 * self.perim, 0.5 * window)
        xm, ym = self.eval_at(s_arc - hw)[:2]
        x0, y0 = self.eval_at(s_arc)[:2]
        xp, yp = self.eval_at(s_arc + hw)[:2]
        v1x, v1y = x0 - xm, y0 - ym
        v2x, v2y = xp - x0, yp - y0
        l1 = math.hypot(v1x, v1y)
        l2 = math.hypot(v2x, v2y)
        if l1 < 1e-6 or l2 < 1e-6:
            return 0.0
        dot = max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (l1 * l2)))
        return math.degrees(math.acos(dot))

    def closest_arc_near(
        self,
        pt: tuple[float, float],
        s_hint: float | None = None,
        half_win: float = 1.5,
    ) -> tuple[float, float, float, float]:
        """在指定弧长窗口（或全环）寻找离 pt 最近的点，返回 (x, y, s_unwrapped, dist)。"""
        px, py = pt
        best_d2 = 1e18
        best_xy = (self.segs[0].x0, self.segs[0].y0)
        best_s = 0.0
        for idx, sg in enumerate(self.segs):
            s_mid_seg = 0.5 * (self.cum[idx] + self.cum[idx + 1])
            if s_hint is not None:
                ds = ((s_mid_seg - s_hint + 0.5 * self.perim) % self.perim) - 0.5 * self.perim
                if abs(ds) > half_win + 0.6 * self.lens[idx]:
                    continue
            vx = sg.x1 - sg.x0
            vy = sg.y1 - sg.y0
            vv = vx * vx + vy * vy
            t = 0.0 if vv < 1e-12 else max(0.0, min(1.0, ((px - sg.x0) * vx + (py - sg.y0) * vy) / vv))
            qx = sg.x0 + t * vx
            qy = sg.y0 + t * vy
            d2 = (qx - px) ** 2 + (qy - py) ** 2
            if d2 < best_d2:
                best_d2 = d2
                best_xy = (qx, qy)
                s_raw = self.cum[idx] + t * self.lens[idx]
                if s_hint is not None:
                    best_s = s_hint + (((s_raw - s_hint + 0.5 * self.perim) % self.perim) - 0.5 * self.perim)
                else:
                    best_s = s_raw
        return best_xy[0], best_xy[1], best_s, math.sqrt(best_d2)

    def extract_subchain(self, s_start: float, s_end: float) -> list[GSeg]:
        """提取从 s_start 前向至 s_end (s_end > s_start) 的原生 GSeg 子链，完美保留原坐标与角色速度。"""
        span = s_end - s_start
        if span <= 1e-5:
            return []
        span = min(span, self.perim - 1e-5)
        res: list[GSeg] = []
        s_mod_start = s_start % self.perim
        idx, t0 = self._find_seg_idx(s_mod_start)
        rem = span
        while rem > 1e-5:
            sg = self.segs[idx]
            sl = self.lens[idx]
            avail = sl * (1.0 - t0)
            take = min(rem, avail)
            t1 = t0 + take / sl
            if t1 - t0 > 1e-5:
                x0 = sg.x0 + t0 * (sg.x1 - sg.x0)
                y0 = sg.y0 + t0 * (sg.y1 - sg.y0)
                x1 = sg.x0 + t1 * (sg.x1 - sg.x0)
                y1 = sg.y0 + t1 * (sg.y1 - sg.y0)
                de = max(0.00001, sg.de * (t1 - t0))
                res.append(
                    GSeg(
                        x0=x0,
                        y0=y0,
                        x1=x1,
                        y1=y1,
                        de=de,
                        f=sg.f,
                        role=sg.role,
                        lw=sg.lw,
                        accel=sg.accel,
                        fan_s=sg.fan_s,
                        lh=sg.lh,
                    )
                )
            rem -= take
            idx = (idx + 1) % len(self.segs)
            t0 = 0.0
        return res


def _min_dist_to_poly(pt: tuple[float, float], poly: list[tuple[float, float]]) -> float:
    n = len(poly)
    if n < 2:
        return 1e9
    px, py = pt
    best_d2 = 1e18
    for i in range(n):
        x0, y0 = poly[i]
        x1, y1 = poly[(i + 1) % n]
        vx = x1 - x0
        vy = y1 - y0
        vv = vx * vx + vy * vy
        t = 0.0 if vv < 1e-12 else max(0.0, min(1.0, ((px - x0) * vx + (py - y0) * vy) / vv))
        d2 = (px - (x0 + t * vx)) ** 2 + (py - (y0 + t * vy)) ** 2
        if d2 < best_d2:
            best_d2 = d2
    return math.sqrt(best_d2)


def compute_core_audit_stats(
    core_txt: str,
    init_xy: tuple[float, float] = (PLATE_CX, PLATE_CY),
) -> dict:
    """对后处理核心 G-code 执行 9 项严格硬件安全审计：WIPE、外壁零断裂、Bambu Seam、Z 降高度防撞、填充内回抽与回抽平衡。"""
    wipe_start = core_txt.count("WIPE_START")
    wipe_end = core_txt.count("WIPE_END")
    arc_cnt = len(re.findall(r"^(?:G2|G3) ", core_txt, re.M))

    lhs_set = {float(m) for m in re.findall(r"^; LAYER_HEIGHT:\s*([0-9.]+)", core_txt, re.M)}
    lhs = sorted(lhs_set)

    ret_bal = 0.0
    min_bal = 0.0
    max_bal = 0.0
    total_e_mm = 0.0
    active_role = ""
    perimeter_seam_breaks = 0
    wall_retract_violations = 0
    retract_count = 0
    z_drops = 0

    bambu_role_id = 0  # 2 = Outer wall, 3 = Overhang wall
    in_ow = False
    moved_ow = False
    ow_start_pos = (0.0, 0.0, 0.0)
    cx_s, cy_s = init_xy
    cz_s = 0.2
    cur_layer_z = 0.2
    max_printed_z = 0.2
    bambu_viewer_seam_count = 0

    for ln in core_txt.splitlines():
        s = ln.strip()
        if s.startswith("; Z_HEIGHT:"):
            try:
                cur_layer_z = float(s.split(":", 1)[1].strip())
            except ValueError:
                pass
            continue
        if s.startswith("; FEATURE: "):
            active_role = s[11:].strip()
            bambu_role_id = 2 if active_role == "Outer wall" else (3 if active_role == "Overhang wall" else 1)
            continue
        is_p, ev = _is_pure_e_cmd(s)
        if is_p:
            ret_bal += ev
            total_e_mm += ev
            min_bal = min(min_bal, ret_bal)
            max_bal = max(max_bal, ret_bal)
            if ev < -0.10:
                retract_count += 1
                if active_role in WALL_ROLES:
                    wall_retract_violations += 1
            if active_role in WALL_ROLES:
                perimeter_seam_breaks += 1
            if in_ow:
                if moved_ow:
                    d2 = (cx_s - ow_start_pos[0]) ** 2 + (cy_s - ow_start_pos[1]) ** 2 + (cz_s - ow_start_pos[2]) ** 2
                    if d2 < 0.0625:
                        bambu_viewer_seam_count += 1
                in_ow = False
                moved_ow = False
        elif s.startswith(("G0 ", "G1 ", "G2 ", "G3 ")):
            xm = RE_X.search(s)
            ym = RE_Y.search(s)
            zm = RE_Z.search(s)
            em = RE_E.search(s)
            has_xyz = bool(xm or ym or zm)
            nx_s = float(xm.group(1)) if xm else cx_s
            ny_s = float(ym.group(1)) if ym else cy_s
            nz_s = float(zm.group(1)) if zm else cz_s
            eval_f = float(em.group(1)) if em else 0.0

            if xm or ym:
                total_e_mm += eval_f
                if eval_f < 0.0:
                    ret_bal += eval_f
                    min_bal = min(min_bal, ret_bal)
                if eval_f <= 0.0 and active_role in WALL_ROLES:
                    perimeter_seam_breaks += 1
                # 检查安全 Z 防撞：无挤出水平空驶时绝对不允许低于当前已打印层高与安全层高
                if eval_f <= 0.0 and math.hypot(nx_s - cx_s, ny_s - cy_s) > 1.2:
                    if nz_s < cur_layer_z - 0.01:
                        z_drops += 1
                # 检查挤出时 Z 不得低于微鞍槽限深 (cur_layer_z - 0.065)
                if eval_f > 0.0:
                    if nz_s < cur_layer_z - 0.065:
                        z_drops += 1
                    max_printed_z = max(max_printed_z, nz_s)

            is_ext = (eval_f > 0.0) and has_xyz
            if not in_ow:
                if is_ext and bambu_role_id == 2:
                    in_ow = True
                    moved_ow = False
                    ow_start_pos = (cx_s, cy_s, cz_s)
            else:
                if is_ext and bambu_role_id in (2, 3):
                    if bambu_role_id == 2 and not moved_ow:
                        moved_ow = True
                else:
                    if moved_ow:
                        d2 = (cx_s - ow_start_pos[0]) ** 2 + (cy_s - ow_start_pos[1]) ** 2 + (cz_s - ow_start_pos[2]) ** 2
                        if d2 < 0.0625:
                            bambu_viewer_seam_count += 1
                    in_ow = False
                    moved_ow = False
            cx_s, cy_s, cz_s = nx_s, ny_s, nz_s

    total_e_mm = max(100.0, total_e_mm)
    infill_ratio = 100.0 if retract_count == 0 else round(100.0 * (retract_count - wall_retract_violations) / retract_count, 2)
    return {
        "wipe_start_count": wipe_start,
        "wipe_end_count": wipe_end,
        "arc_count": arc_cnt,
        "layer_heights": lhs,
        "retract_end_balance": ret_bal,
        "retract_min_balance": min_bal,
        "retract_max_balance": max_bal,
        "total_e_mm": total_e_mm,
        "total_e_m": total_e_mm / 1000.0,
        "perimeter_seam_breaks": perimeter_seam_breaks,
        "bambu_viewer_seam_count": bambu_viewer_seam_count,
        "z_drops": z_drops,
        "wall_retract_violations": wall_retract_violations,
        "retract_count": retract_count,
        "infill_only_retract_ratio": infill_ratio,
    }


def _estimate_motion_and_scale_meta(
    raw_gcode: str,
    new_core_txt: str,
    new_e_mm: float,
    init_xy: tuple[float, float] = (PLATE_CX, PLATE_CY),
) -> tuple[int, float, float]:
    """根据原切片统计按挤出质量比估算打印时长、总耗材长度(mm)与克重(g)。"""
    orig_e_m = re.search(r";\s*total filament length \[mm\]\s*:\s*([0-9.]+)", raw_gcode)
    orig_w_m = re.search(r";\s*total filament weight \[g\]\s*:\s*([0-9.]+)", raw_gcode)
    orig_e = float(orig_e_m.group(1)) if orig_e_m else new_e_mm
    orig_w = float(orig_w_m.group(1)) if orig_w_m else (new_e_mm * math.pi * (0.875 ** 2) / 1000.0 * 1.24)
    weight_g = orig_w * (new_e_mm / max(10.0, orig_e))

    # 基于新 G-code 逐段运动距离/F 速度估算实际打印用时 (+12% 加减速保守余量)
    sec_acc = 0.0
    cx, cy = init_xy
    cz = 0.2
    cur_f = 3000.0
    for ln in new_core_txt.splitlines():
        s = ln.strip()
        if not s.startswith(("G0 ", "G1 ")):
            continue
        fm = RE_F.search(s)
        if fm:
            cur_f = max(60.0, float(fm.group(1)))
        xm = RE_X.search(s)
        ym = RE_Y.search(s)
        zm = RE_Z.search(s)
        nx = float(xm.group(1)) if xm else cx
        ny = float(ym.group(1)) if ym else cy
        nz = float(zm.group(1)) if zm else cz
        d = math.sqrt((nx - cx) ** 2 + (ny - cy) ** 2 + (nz - cz) ** 2)
        if d > 1e-5:
            sec_acc += d / (cur_f / 60.0)
        cx, cy, cz = nx, ny, nz

    prep_m = re.search(r";\s*total estimated time:\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+)s", raw_gcode)
    mod_m = re.search(r";\s*model printing time:\s*(?:(\d+)h\s*)?(?:(\d+)m\s*)?(\d+)s", raw_gcode)
    prep_s = 0
    if prep_m and mod_m:
        t_tot = int(prep_m.group(1) or 0) * 3600 + int(prep_m.group(2) or 0) * 60 + int(prep_m.group(3) or 0)
        t_mod = int(mod_m.group(1) or 0) * 3600 + int(mod_m.group(2) or 0) * 60 + int(mod_m.group(3) or 0)
        prep_s = max(0, t_tot - t_mod)
    model_s = max(5, int(round(sec_acc * 1.12)))
    return model_s + prep_s, new_e_mm, weight_g
