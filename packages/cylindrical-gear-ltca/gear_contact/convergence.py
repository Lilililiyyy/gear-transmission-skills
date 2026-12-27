"""新写离散验证工具，统一空间与相位研究的原数组指标和相邻级判据。"""
import math

import numpy as np


# 各指标绝对门槛采用其SI单位，近零时不使用任意极小分母放大相对误差。
DEFAULT_ABSOLUTE_TOLERANCES = {
    "te_peak_to_peak_m": 1e-10,
    "mean_mesh_stiffness_n_per_m": 100.,
    "max_center_pressure_pa": 1e4,
    "max_endpoint_pressure_pa": 1e4,
    "max_line_load_n_per_m": 1.,
    "mean_active_contact_length_m": 1e-8,
}


def _count(value, name):
    if isinstance(value, bool) or not isinstance(value, int) or value < 2:
        raise ValueError(name + "须为不小于2的整数")
    return value


def _levels(values, name):
    if not isinstance(values, (tuple, list)) or len(values) < 3:
        raise ValueError(name + "须至少三级")
    levels = [_count(v, name) for v in values]
    if any(b <= a for a, b in zip(levels, levels[1:])):
        raise ValueError(name + "须严格递增，不自动排序或去重")
    return levels


def _tolerances(relative, absolute):
    if isinstance(relative, bool) or not isinstance(relative, (int, float)) or not math.isfinite(relative) or not 0 < relative < 1:
        raise ValueError("相对门槛须为(0,1)内的有限数")
    values = dict(DEFAULT_ABSOLUTE_TOLERANCES)
    if absolute is not None:
        if not isinstance(absolute, dict) or set(absolute) - set(values):
            raise ValueError("绝对门槛须按已定义指标名提供")
        values.update(absolute)
    for name, value in values.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
            raise ValueError(name + "的绝对门槛须为有限正数")
    return float(relative), values


def metrics_from_arrays(arrays, *, require_endpoints=False):
    """直接从无pickle原数组复算指标；缺少端点表示未知，不补为零。

    active_mask沿cell_offsets切分，每相位受载长度为活跃条带宽度之和，
    最后作相位均值；它不是三维接触面积。
    """
    required = ("phase", "normal_approach_m", "mesh_stiffness_n_per_m", "cell_offsets",
                "pressure_pa", "line_load_n_per_m", "widths_m", "active_mask")
    if any(name not in arrays for name in required):
        raise ValueError("原数组缺少指标所需字段")
    phase = np.asarray(arrays["phase"])
    offsets = np.asarray(arrays["cell_offsets"])
    if (phase.ndim != 1 or not phase.size or offsets.dtype.kind not in "iu" or
            offsets.shape != (len(phase) + 1,) or offsets[0] != 0 or np.any(np.diff(offsets) <= 0)):
        raise ValueError("相位或cell_offsets布局无效")
    count = int(offsets[-1])
    for name in required:
        value = np.asarray(arrays[name])
        expected = len(phase) + 1 if name == "cell_offsets" else len(phase) if name in (
            "phase", "normal_approach_m", "mesh_stiffness_n_per_m") else count
        if value.shape != (expected,) or not np.all(np.isfinite(value)):
            raise ValueError(name + "布局不符或含非有限值")
    if np.asarray(arrays["active_mask"]).dtype.kind != "b":
        raise ValueError("active_mask必须保留布尔数组")
    for name in ("mesh_stiffness_n_per_m", "pressure_pa", "line_load_n_per_m", "widths_m"):
        if np.any(np.asarray(arrays[name]) < 0):
            raise ValueError(name + "不能为负")
    active = np.asarray(arrays["active_mask"])
    widths = np.asarray(arrays["widths_m"])
    lengths = [float(np.sum(widths[a:b][active[a:b]])) for a, b in zip(offsets, offsets[1:])]
    endpoint = None
    if "endpoint_pressure_pa" in arrays:
        pressure = np.asarray(arrays["endpoint_pressure_pa"])
        ends = np.asarray(arrays.get("rotation_endpoint_offsets", []))
        if (pressure.ndim != 1 or not pressure.size or not np.all(np.isfinite(pressure)) or np.any(pressure < 0) or
                ends.dtype.kind not in "iu" or ends.shape != offsets.shape or ends[0] != 0 or
                ends[-1] != len(pressure) or np.any(np.diff(ends) <= 0)):
            raise ValueError("端点压力或逐相位端点布局无效")
        endpoint = float(np.max(pressure))
    elif require_endpoints or "rotation_endpoint_offsets" in arrays:
        raise ValueError("该工况必须保留完整端点压力，缺失值不能补零")
    return {"te_peak_to_peak_m": float(np.ptp(arrays["normal_approach_m"])),
            "mean_mesh_stiffness_n_per_m": float(np.mean(arrays["mesh_stiffness_n_per_m"])),
            "max_center_pressure_pa": float(np.max(arrays["pressure_pa"])),
            "max_endpoint_pressure_pa": endpoint,
            "max_line_load_n_per_m": float(np.max(arrays["line_load_n_per_m"])),
            "mean_active_contact_length_m": float(np.mean(lengths))}


def compare_metrics(coarse, fine, *, relative_tolerance=.02, absolute_tolerances=None):
    """逐指标采用绝对加相对门槛；两级均无定义的端点量保持未评估。"""
    relative, absolute = _tolerances(relative_tolerance, absolute_tolerances)
    rows = {}
    for name, atol in absolute.items():
        a, b = coarse[name], fine[name]
        if a is None or b is None:
            rows[name] = {"coarse": a, "fine": b, "evaluated": False,
                          "passed": None if a is None and b is None else False,
                          "reason": "两级均未定义端点量" if a is None and b is None else "两级指标定义不一致"}
            continue
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in (a, b)):
            raise ValueError("比较指标须为有限数或明确未定义的端点量")
        difference = abs(b-a)
        limit = atol + relative * abs(b)
        rows[name] = {"coarse": a, "fine": b, "evaluated": True, "absolute_difference": difference,
                      "relative_difference": None if b == 0 else difference / abs(b),
                      "absolute_tolerance": atol, "relative_tolerance": relative,
                      "allowed_difference": limit, "passed": difference <= limit}
    return {"metrics": rows, "passed": all(row["passed"] is not False for row in rows.values())}


def check_result(result):
    """直接复核原数组的平衡、互补、虚功和 Hertz 压力积分恒等式。

    使用各次求解声明的间隙容差，另给出绝对残差；零载荷时切线刚度
    不作正值要求，因为局部线接触的零载右切线可为零。
    """
    force = result.summary["normal_force_n"]
    force_residual = max(abs(float(np.sum(r.solution.forces_n)) - force) for r in result.rotations)
    penetration = max(max(0., -float(np.min(r.solution.residual_gaps_m))) for r in result.rotations)
    active_error = max((float(np.max(np.abs(r.solution.residual_gaps_m[r.solution.active_mask])))
                        if np.any(r.solution.active_mask) else 0.) for r in result.rotations)
    complementarity = max(float(np.max(np.abs(r.solution.forces_n * r.solution.residual_gaps_m)))
                          for r in result.rotations)
    gap_tolerance = max(3e-12, *(1.1 * r.solution.diagnostics.get("gap_tolerance_m", 0.)
                               for r in result.rotations))
    work_a = force * result.normal_approach_m
    work_b = result.inputs["torque_n_m"] * result.angular_te_rad
    work_residual = float(np.max(np.abs(work_a - work_b)))
    hertz_error = max(float(np.max(np.abs(math.pi * r.pressure_pa * r.half_width_m / 2
                                         - r.line_load_n_per_m))) for r in result.rotations)
    q_scale = max(1., result.summary["max_line_load_n_per_m"])
    checks = {
        "all_converged": all(r.solution.diagnostics["converged"] for r in result.rotations),
        "nonnegative_forces": all(np.all(r.solution.forces_n >= 0) for r in result.rotations),
        "finite_response": all(np.all(np.isfinite(a)) for a in (
            result.normal_approach_m, result.angular_te_rad, result.mesh_stiffness_n_per_m))
            and all(np.all(np.isfinite(r.pressure_pa)) for r in result.rotations),
        "force_balance": force_residual <= max(1e-8, force * 1e-10),
        "unilateral_gaps": penetration <= gap_tolerance,
        "active_compatibility": active_error <= gap_tolerance,
        "complementarity": complementarity <= max(force, 1.) * gap_tolerance,
        "virtual_work": work_residual <= max(1e-13, float(np.max(np.abs(work_a))) * 1e-12),
        "hertz_integral": hertz_error <= q_scale * 1e-12,
        "nonnegative_stiffness": bool(np.all(result.mesh_stiffness_n_per_m >= 0)),
    }
    return {"passed": all(checks.values()), "checks": {k: bool(v) for k, v in checks.items()},
            "force_residual_n": force_residual, "maximum_penetration_m": penetration,
            "active_gap_error_m": active_error, "complementarity_n_m": complementarity,
            "gap_tolerance_m": gap_tolerance, "virtual_work_residual_j": work_residual,
            "hertz_integral_residual_n_per_m": hertz_error}


def resolution_sample(result):
    """复核一个离散级，记录极值相位、实际单元规模和首轮试算开销。"""
    from .io import result_arrays

    arrays = result_arrays(result)
    metrics = metrics_from_arrays(arrays, require_endpoints=result.summary["extended_contact"])
    offsets = arrays["cell_offsets"]
    trials = [r.elastic_diagnostics.get("boundary_refinement", {}) for r in result.rotations]
    # 相位索引沿实际起采顺序递增，不能先对跨周期的相位值排序。
    extrema = {}
    for name, index in (("te_min", np.argmin(result.normal_approach_m)),
                        ("te_max", np.argmax(result.normal_approach_m))):
        extrema[name] = {"phase_index": int(index), "phase": float(result.phase[index])}
    for key, boundaries in (("pressure_pa", offsets), ("line_load_n_per_m", offsets),
                            ("endpoint_pressure_pa", arrays.get("rotation_endpoint_offsets"))):
        if boundaries is not None:
            index = int(np.argmax(arrays[key]))
            phase_index = int(np.searchsorted(boundaries, index, side="right") - 1)
            extrema[key] = {"phase_index": phase_index, "phase": float(result.phase[phase_index]),
                            "index_in_phase": int(index - boundaries[phase_index])}
    return {"strips": result.inputs["strips"], "phases": result.inputs["phases"],
            "metrics": metrics, "validation": check_result(result), "extrema": extrema,
            "final_cells": int(offsets[-1]), "max_cells_per_phase": int(np.max(np.diff(offsets))),
            "trial_cells": sum(t["parent_cells"] for t in trials if t.get("solves") == 2),
            "phase_solves": sum(t.get("solves", 1) for t in trials)}
