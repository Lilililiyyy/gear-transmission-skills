"""新写验证工具：多工况空间／相位离散矩阵，不改变计算内核或验收阈值。

默认执行原有五案；亦可选配内斜齿强偏载与阶梯轴线性轴承耦合两项代表性
工况。分别固定另一离散轴，保存实际输入、原始数组与平衡残差。所谓通过
仅指所列各相邻级的指标变化满足 abs + rel*|细级值|，不是连续解误差上界、
标准认证或实物验证。quick 只检查管道，正式收敛状态始终为 null。
"""
from __future__ import annotations

import argparse
from copy import deepcopy
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys
import time
import traceback

import numpy as np

PROJECT = next(p for p in Path(__file__).resolve().parents
               if (p / "pyproject.toml").is_file() and (p / "gear_contact").is_dir())
if str(PROJECT) not in sys.path:
    sys.path.insert(0, str(PROJECT))

from gear_contact import Gear, GearPair, SurfaceModification, analyze_config, export_result
from gear_contact.io import write_json
from gear_contact.convergence import (
    DEFAULT_ABSOLUTE_TOLERANCES, _count, _levels, _tolerances, check_result, compare_metrics, metrics_from_arrays,
)

DEFAULT_CASES = (
    "combined_spur",
    "internal_helical",
    "low_load",
    "edge_misalignment",
    "iso_love_18_77",
)

OPTIONAL_CASES = (
    "internal_helical_edge_misalignment",
    "shaft_bearing_coupled",
)

CASE_LABELS = {
    "combined_spur": "外直齿组合修形，80 N·m",
    "internal_helical": "内斜齿、鼓形与3 μm失准，80 N·m",
    "low_load": "外直齿组合修形低载，0.8 N·m",
    "edge_misalignment": "外直齿鼓形与100 μm强失准边缘承载，80 N·m",
    "iso_love_18_77": "18/77 ISO/Love延伸接触及中心／端点压力",
    "internal_helical_edge_misalignment": "内斜齿鼓形与100 μm强失准边缘偏载，80 N·m",
    "shaft_bearing_coupled": "外斜齿与阶梯轴线性轴承耦合，80 N·m",
}

def case_config(case_id):
    """返回独立可复算配置；18/77沿用原名义扭矩与LTCA乘子，轴系案复用现成JSON。"""
    if case_id not in CASE_LABELS:
        raise ValueError("未知矩阵案例：" + str(case_id))
    if case_id == "iso_love_18_77":
        case = json.loads((PROJECT / "examples/helical_18_77_case.json").read_text(encoding="utf-8"))
        config = deepcopy(case["analysis"])
        nominal = case["loading"]["nominal_pinion_torque_n_m"]
        config["torque_n_m"] = nominal * case["loading"]["ltca_torque_multiplier"]
        config["iso_settings"]["nominal_pinion_torque_n_m"] = nominal
        return config
    if case_id == "shaft_bearing_coupled":
        # 直接复用既有阶梯轴线性轴承案例并深拷贝，避免与轴系变形重复叠加几何失准。
        config = deepcopy(json.loads((PROJECT / "examples/shaft_bearing_case.json").read_text(encoding="utf-8")))
        config.setdefault("elastic_mode", "coupled")
        config.setdefault("local_contact", True)
        return config
    internal = case_id in ("internal_helical", "internal_helical_edge_misalignment")
    beta = .18 if internal else 0.
    pair = GearPair(Gear(28, .0025, .025, helix_angle_rad=beta),
                    Gear(84 if internal else 56, .0025, .025,
                         helix_angle_rad=beta if internal else -beta, internal=internal))
    surface = SurfaceModification(lead_crown_m=8e-6)
    if case_id in ("combined_spur", "low_load"):
        surface = SurfaceModification(lead_crown_m=8e-6, tip_relief_m=6e-6,
                                      tip_start=.72, root_relief_m=3e-6, root_end=.18)
    misalignment = (100e-6 if case_id in ("edge_misalignment", "internal_helical_edge_misalignment")
                    else 3e-6 if case_id == "internal_helical" else 0.)
    return {"pair": asdict(pair), "torque_n_m": .8 if case_id == "low_load" else 80.,
            "modification_pinion": asdict(surface), "elastic_mode": "coupled", "local_contact": True,
            "misalignment_m": misalignment}


def _edge_loading_diagnostics(result):
    """统计有效重叠齿宽左端（-z）与右端（+z）边缘承载相位数及轴向载荷质心偏移（m）。

    对斜齿轮仅认定真正抵达有效重叠齿宽端面的条带，不把接触线在顶／根展长截断处误计为齿宽边缘；
    对直齿轮该判定与各齿对两端条带等价。
    """
    left, right = result.pair.face_bounds_m
    zmid = .5 * (left + right)
    tolerance = 1e-12 * max(result.pair.face_overlap_m, 1.)
    cosine = math.cos(result.pair.base_helix_angle_rad)
    edge_phases = 0
    left_phases = 0
    right_phases = 0
    centroids = []
    for rotation in result.rotations:
        forces = rotation.solution.forces_n
        z = rotation.grid.face_coordinate_m
        half_dz = .5 * rotation.grid.widths_m * cosine
        loaded_left = bool(np.any(forces[z - half_dz <= left + tolerance] > 0))
        loaded_right = bool(np.any(forces[z + half_dz >= right - tolerance] > 0))
        left_phases += int(loaded_left)
        right_phases += int(loaded_right)
        edge_phases += int(loaded_left or loaded_right)
        total_force = float(np.sum(forces))
        centroids.append(float(np.dot(forces, z - zmid) / total_force) if total_force > 0 else 0.)
    return {"loaded_edge_phase_count": edge_phases,
            "left_edge_loaded_phase_count": left_phases,
            "right_edge_loaded_phase_count": right_phases,
            "edge_loading_observed": edge_phases > 0,
            "mean_load_centroid_offset_m": float(np.mean(centroids))}


def _check_shaft_bearing(result, arrays):
    """独立复核轴系线性轴承耦合的导出数组、齿面作用反作用力及两轴静力与力矩平衡（SI 单位）。"""
    expected_cells = int(arrays["cell_offsets"][-1])
    if "shaft_normal_displacement_m" in arrays:
        saved_disp = np.asarray(arrays["shaft_normal_displacement_m"], dtype=float)
        array_shape_ok = saved_disp.shape == (expected_cells,) and bool(np.all(np.isfinite(saved_disp)))
    else:
        saved_disp = np.array([], dtype=float)
        array_shape_ok = False
    force = float(result.summary["normal_force_n"])
    torque_pinion = float(result.inputs["torque_n_m"])
    torque_wheel = force * result.pair.wheel.base_radius_m * math.cos(result.pair.base_helix_angle_rad)
    expected_wheel_mz = torque_wheel if result.pair.wheel.internal else -torque_wheel
    force_tol = max(1e-8, force * 1e-10)
    moment_tol = max(1e-9, max(abs(torque_pinion), abs(torque_wheel), 1.) * 1e-10)
    shaft_inputs = result.inputs.get("shaft_system")
    finite_diagnostics = isinstance(shaft_inputs, dict) and {"pinion", "wheel"} <= set(shaft_inputs)
    mesh_pair_residual = 0.
    shaft_force_residual = 0.
    shaft_moment_residual = 0.
    torque_sign_residual = 0.
    max_reaction = 0.
    max_disp = 0.
    disp_chunks = []
    for rotation in result.rotations:
        sb = rotation.elastic_diagnostics.get("shaft_bearing")
        if not isinstance(sb, dict) or not all(k in sb for k in ("pinion", "wheel", "normal_displacement_m")):
            finite_diagnostics = False
            continue
        disp = np.asarray(sb["normal_displacement_m"], dtype=float)
        disp_chunks.append(disp)
        if not disp.size or not np.all(np.isfinite(disp)):
            finite_diagnostics = False
        else:
            max_disp = max(max_disp, float(np.max(np.abs(disp))))
        pinion, wheel = sb["pinion"], sb["wheel"]
        if not (isinstance(pinion, dict) and isinstance(wheel, dict)):
            finite_diagnostics = False
            continue
        f_p = np.asarray(pinion.get("gear_force_n", ()), dtype=float)
        f_w = np.asarray(wheel.get("gear_force_n", ()), dtype=float)
        if f_p.shape != (3,) or f_w.shape != (3,) or not (np.all(np.isfinite(f_p)) and np.all(np.isfinite(f_w))):
            finite_diagnostics = False
            continue
        mesh_pair_residual = max(mesh_pair_residual, float(np.max(np.abs(f_p + f_w))))
        for shaft_name, shaft_diag, expected_mz in (("pinion", pinion, -torque_pinion),
                                                    ("wheel", wheel, expected_wheel_mz)):
            gear_f = np.asarray(shaft_diag.get("gear_force_n", ()), dtype=float)
            gear_m = np.asarray(shaft_diag.get("gear_moment_n_m", ()), dtype=float)
            reactions = np.asarray(shaft_diag.get("bearing_reactions_n", ()), dtype=float)
            torque_rx = shaft_diag.get("torque_reaction_n_m")
            f_bal = np.asarray(shaft_diag.get("force_balance_n", ()), dtype=float)
            m_bal = np.asarray(shaft_diag.get("moment_balance_n_m", ()), dtype=float)
            positions = np.asarray(shaft_diag.get("node_positions_m", ()), dtype=float)
            bearing_nodes = shaft_diag.get("bearing_nodes")
            if (not isinstance(bearing_nodes, (list, tuple)) or not bearing_nodes
                    or not isinstance(shaft_inputs, dict) or shaft_name not in shaft_inputs
                    or isinstance(torque_rx, bool) or not isinstance(torque_rx, (int, float, np.floating))
                    or not math.isfinite(float(torque_rx))
                    or gear_f.shape != (3,) or gear_m.shape != (3,) or f_bal.shape != (3,) or m_bal.shape != (3,)
                    or reactions.shape != (len(bearing_nodes), 3) or positions.ndim != 1
                    or not (np.all(np.isfinite(gear_f)) and np.all(np.isfinite(gear_m))
                            and np.all(np.isfinite(reactions)) and np.all(np.isfinite(f_bal))
                            and np.all(np.isfinite(m_bal)) and np.all(np.isfinite(positions)))):
                finite_diagnostics = False
                continue
            torque_rx = float(torque_rx)
            max_reaction = max(max_reaction, float(np.max(np.abs(reactions))))
            recomputed_f_bal = gear_f + reactions.sum(axis=0)
            gear_node = shaft_inputs[shaft_name]["gear_node"]
            lever = np.zeros_like(reactions)
            lever[:, 2] = positions[list(bearing_nodes)] - positions[gear_node]
            recomputed_m_bal = gear_m + np.cross(lever, reactions).sum(axis=0) + np.array([0., 0., torque_rx])
            shaft_force_residual = max(shaft_force_residual, float(np.max(np.abs(f_bal))),
                                       float(np.max(np.abs(recomputed_f_bal))))
            shaft_moment_residual = max(shaft_moment_residual, float(np.max(np.abs(m_bal))),
                                        float(np.max(np.abs(recomputed_m_bal))))
            torque_sign_residual = max(torque_sign_residual, abs(float(gear_m[2]) - expected_mz),
                                       abs(torque_rx + expected_mz))
    array_alignment_error = None
    if array_shape_ok and finite_diagnostics and disp_chunks:
        actual_disp = np.concatenate(disp_chunks)
        if actual_disp.shape == saved_disp.shape:
            array_alignment_error = float(np.max(np.abs(saved_disp - actual_disp)))
    checks = {
        "finite_diagnostics": bool(finite_diagnostics),
        "array_present_and_aligned": array_alignment_error is not None and array_alignment_error <= 1e-15,
        "mesh_force_action_reaction": bool(finite_diagnostics and mesh_pair_residual <= force_tol),
        "shaft_force_balance": bool(finite_diagnostics and shaft_force_residual <= force_tol),
        "shaft_moment_balance": bool(finite_diagnostics and shaft_moment_residual <= moment_tol),
        "shaft_torque_consistency": bool(finite_diagnostics and torque_sign_residual <= moment_tol),
        "active_shaft_response": True if force == 0. else bool(max_reaction > 0. and max_disp > 0.),
    }
    return {"passed": all(checks.values()), "checks": checks,
            "max_mesh_force_pair_residual_n": mesh_pair_residual,
            "max_shaft_force_balance_residual_n": shaft_force_residual,
            "max_shaft_moment_balance_residual_n_m": shaft_moment_residual,
            "max_shaft_torque_residual_n_m": torque_sign_residual,
            "max_abs_bearing_reaction_n": max_reaction,
            "max_abs_shaft_normal_displacement_m": max_disp,
            "array_alignment_error_m": array_alignment_error,
            "force_tolerance_n": force_tol, "moment_tolerance_n_m": moment_tol}


def run(output, *, cases=None, space_levels=(11, 21, 41), phase_levels=(16, 32, 64),
        fixed_phases=32, fixed_strips=21, relative_tolerance=.02, absolute_tolerances=None, quick=False):
    """执行矩阵并持续写报告；单级求解／校核失败保留输入并继续其他级及案例。

    quick固定使用3/5/7条带和2/4/8相位，以4相位／5条带固定另一轴；
    请求的正式设置仍记录。正式通过要求全部级原数组校核通过且所有相邻级
    的已定义指标变化达标。物理正确性和全参数域保证始终不在本验收范围内。
    """
    space_levels = _levels(space_levels, "空间级数")
    phase_levels = _levels(phase_levels, "相位级数")
    fixed_phases, fixed_strips = _count(fixed_phases, "固定相位数"), _count(fixed_strips, "固定条带数")
    relative_tolerance, absolute_tolerances = _tolerances(relative_tolerance, absolute_tolerances)
    if not isinstance(quick, bool):
        raise ValueError("quick必须为布尔值")
    selected = list(DEFAULT_CASES) if cases is None else list(cases)
    if not selected or len(set(selected)) != len(selected) or any(c not in CASE_LABELS for c in selected):
        raise ValueError("案例选择须为非空、不重复的已定义案例列表")
    requested = {"space_levels": space_levels, "phase_levels": phase_levels,
                 "fixed_phases": fixed_phases, "fixed_strips": fixed_strips}
    if quick:
        space_levels, phase_levels, fixed_phases, fixed_strips = [3, 5, 7], [2, 4, 8], 4, 5
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise ValueError("输出目录必须为空，避免旧成功结果混入本次验收")
    started = time.perf_counter()
    report = {"schema": "cylindrical_convergence_matrix_v1", "implementation": "新写验证工具",
              "generated_utc": datetime.now(timezone.utc).isoformat(), "quick_mode": quick,
              "requested_resolution": requested,
              "actual_resolution": {"space_levels": space_levels, "phase_levels": phase_levels,
                                    "fixed_phases": fixed_phases, "fixed_strips": fixed_strips},
              "relative_tolerance": relative_tolerance, "absolute_tolerances": absolute_tolerances,
              "acceptance_rule": "所有级原数组校核通过；全部相邻级已定义指标满足abs+rel*|细级值|",
              "interpretation": "所列合成工况的离散敏感性验收，不是连续解误差上界或全参数域保证",
              "physical_or_experimental_validation": False, "cases": [], "completed": False,
              "formal_convergence_passed": None, "numerical_checks_passed": None,
              "python": sys.version.split()[0], "numpy": np.__version__,
              "kernel_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                for p in sorted((PROJECT / "gear_contact").glob("*.py"))},
              "tool_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}

    def save():
        report["elapsed_seconds"] = time.perf_counter() - started
        write_json(output / "convergence_matrix.json", report)

    save()
    for case_id in selected:
        base = case_config(case_id)
        cache = {}
        case = {"case_id": case_id, "label": CASE_LABELS[case_id], "base_input": base,
                "endpoint_pressure_required": "extended_contact_settings" in base, "axes": {}}
        report["cases"].append(case)
        for axis, levels in (("space", space_levels), ("phase", phase_levels)):
            rows = []
            for count in levels:
                strips, phases = (count, fixed_phases) if axis == "space" else (fixed_strips, count)
                key = (strips, phases)
                if key not in cache:
                    folder = output / case_id / f"strips_{strips}_phases_{phases}"
                    folder.mkdir(parents=True)
                    config = dict(deepcopy(base), strips=strips, phases=phases)
                    # 在求解之前保存完整请求，求解器抛错也能复算并定位失败工况。
                    write_json(folder / "requested_input.json", config)
                    row = {"strips": strips, "phases": phases, "path": folder.relative_to(output).as_posix(),
                           "numerical_checks_passed": False, "metrics": None, "status": "未完成"}
                    try:
                        result = analyze_config(config)
                        export_result(result, folder)
                        validation = check_result(result)
                        write_json(folder / "validation.json", validation)
                        with np.load(folder / "arrays.npz", allow_pickle=False) as arrays:
                            metrics = metrics_from_arrays(arrays, require_endpoints=case["endpoint_pressure_required"])
                            shaft_check = _check_shaft_bearing(result, arrays) if "shaft_system" in config else None
                        row.update(metrics=metrics, validation=validation,
                                   numerical_checks_passed=bool(validation["passed"]),
                                   status="已求解并通过原数组校核" if validation["passed"] else "原数组校核失败")
                        if case_id in ("edge_misalignment", "internal_helical_edge_misalignment"):
                            row.update(_edge_loading_diagnostics(result))
                            if not row["edge_loading_observed"]:
                                row["numerical_checks_passed"] = False
                                if validation["passed"]:
                                    row["status"] = "未观察到该案例要求的边缘承载"
                        if shaft_check is not None:
                            row["shaft_bearing_check"] = shaft_check
                            if not shaft_check["passed"]:
                                row["numerical_checks_passed"] = False
                                if validation["passed"]:
                                    row["status"] = "轴系耦合反力或力矩平衡校核失败"
                    except Exception as error:
                        row.update(status="求解或原数组归档校核失败",
                                   failure={"exception_type": type(error).__name__, "message": str(error),
                                            "traceback": traceback.format_exc()})
                        write_json(folder / "failure.json", row["failure"])
                    cache[key] = row
                    write_json(folder / "level_result.json", row)
                    print(f"{case_id}：条带{strips}／相位{phases}，{row['status']}", flush=True)
                rows.append(dict(cache[key], level=count))
            comparisons = []
            for coarse, fine in zip(rows, rows[1:]):
                entry = {"coarse_level": coarse["level"], "fine_level": fine["level"], "passed": False}
                if coarse["numerical_checks_passed"] and fine["numerical_checks_passed"]:
                    entry.update(compare_metrics(coarse["metrics"], fine["metrics"],
                        relative_tolerance=relative_tolerance, absolute_tolerances=absolute_tolerances))
                else:
                    entry["reason"] = "相邻级至少一级未通过求解或原数组校核，不计算伪变化量"
                comparisons.append(entry)
            axis_passed = all(row["numerical_checks_passed"] for row in rows) and all(c["passed"] for c in comparisons)
            case["axes"][axis] = {"levels": rows, "comparisons": comparisons,
                                  "sampled_changes_passed": axis_passed,
                                  "formal_convergence_passed": None if quick else axis_passed}
            save()
        case["numerical_checks_passed"] = all(row["numerical_checks_passed"] for row in cache.values())
        case["sampled_changes_passed"] = all(axis["sampled_changes_passed"] for axis in case["axes"].values())
        case["formal_convergence_passed"] = None if quick else case["sampled_changes_passed"]
        save()
    report["completed"] = True
    report["numerical_checks_passed"] = all(case["numerical_checks_passed"] for case in report["cases"])
    report["sampled_changes_passed"] = all(case["sampled_changes_passed"] for case in report["cases"])
    report["formal_convergence_passed"] = None if quick else report["sampled_changes_passed"]
    save()
    return report


def exit_code(report, *, require_convergence=False):
    """正式门禁必须明确为True；快速或未完成报告都不能通过。"""
    if report.get("completed") is not True or report.get("numerical_checks_passed") is not True:
        return 1
    if require_convergence and (report.get("quick_mode") is not False or report.get("formal_convergence_passed") is not True):
        return 2
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="新的空输出目录，保存逐级输入、数组与总报告")
    parser.add_argument("--cases", nargs="+", choices=list(CASE_LABELS),
                        help="选择工况；默认原有五案，亦可选内斜齿强偏载或阶梯轴线性轴承耦合")
    parser.add_argument("--space-levels", type=int, nargs="+", default=[11, 21, 41], help="至少三级递增条带数")
    parser.add_argument("--phase-levels", type=int, nargs="+", default=[16, 32, 64], help="至少三级递增相位数")
    parser.add_argument("--fixed-phases", type=int, default=32, help="空间细化时固定的相位数")
    parser.add_argument("--fixed-strips", type=int, default=21, help="相位细化时固定的条带数")
    parser.add_argument("--relative-tolerance", type=float, default=.02, help="各相邻级变化的相对门槛")
    parser.add_argument("--absolute-tolerance", nargs=2, action="append", metavar=("METRIC", "SI_VALUE"),
                        help="按指标名覆盖SI绝对门槛，可重复；指标见DEFAULT_ABSOLUTE_TOLERANCES")
    parser.add_argument("--quick", action="store_true", help="固定小网格检查完整管道，正式收敛状态保持null")
    parser.add_argument("--require-convergence", action="store_true", help="要求正式收敛明确通过，否则非零退出")
    args = parser.parse_args(argv)
    try:
        absolute = {}
        for name, value in args.absolute_tolerance or []:
            if name in absolute:
                raise ValueError("同一指标不能重复指定绝对门槛：" + name)
            absolute[name] = float(value)
        report = run(args.output, cases=args.cases, space_levels=args.space_levels, phase_levels=args.phase_levels,
                     fixed_phases=args.fixed_phases, fixed_strips=args.fixed_strips,
                     relative_tolerance=args.relative_tolerance, absolute_tolerances=absolute, quick=args.quick)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps({"完成": report["completed"], "原数组校核通过": report["numerical_checks_passed"],
                      "正式收敛通过": report["formal_convergence_passed"],
                      "报告": str(args.output / "convergence_matrix.json")}, ensure_ascii=False))
    return exit_code(report, require_convergence=args.require_convergence)


if __name__ == "__main__":
    raise SystemExit(main())
