"""新写自适应离散计算。按两轴末三级的相邻变化选择实际求解结果。"""
from __future__ import annotations

from dataclasses import dataclass
from time import perf_counter

from .analysis import AnalysisResult, analyze_pair
from .config import _analysis_arguments
from .convergence import _count, _levels, _tolerances, compare_metrics, resolution_sample

# 配置接口与命令入口共用的自适应离散设置白名单，禁止物理计算字段混入。
ADAPTIVE_SETTING_FIELDS = (
    "space_levels",
    "phase_levels",
    "relative_tolerance",
    "absolute_tolerances",
)


def validate_adaptive_settings(settings):
    """校验自适应离散设置白名单与取值，返回独立副本且不修改原输入。"""
    allowed = "、".join(ADAPTIVE_SETTING_FIELDS)
    if not isinstance(settings, dict):
        raise ValueError(f"加密配置必须为对象，只接受级数和容差字段：{allowed}")
    unknown = set(settings) - set(ADAPTIVE_SETTING_FIELDS)
    if unknown:
        names = "、".join(sorted(map(str, unknown)))
        raise ValueError(f"加密配置含不允许的字段：{names}；只接受级数和容差字段：{allowed}")
    cleaned = dict(settings)
    if cleaned.get("space_levels") is not None:
        cleaned["space_levels"] = _levels(cleaned["space_levels"], "条带数")
    if cleaned.get("phase_levels") is not None:
        cleaned["phase_levels"] = _levels(cleaned["phase_levels"], "相位数")
    if "relative_tolerance" in cleaned or cleaned.get("absolute_tolerances") is not None:
        _tolerances(cleaned.get("relative_tolerance", .02), cleaned.get("absolute_tolerances"))
        if cleaned.get("absolute_tolerances") is not None:
            cleaned["absolute_tolerances"] = dict(cleaned["absolute_tolerances"])
    return cleaned


@dataclass
class AdaptiveResult:
    """result 是最后一级实际解；只有 passed 为真才满足本次两轴离散判据。"""
    result: AnalysisResult
    report: dict

    @property
    def passed(self):
        return self.report["passed"]


def _schedule(levels, initial, name, default, overlap):
    if levels is not None:
        if initial is not None:
            raise ValueError(name + "不能同时指定初值和完整级数")
        return _levels(levels, name)
    start = _count(default if initial is None else initial, name)
    return [(start - overlap) * 2**i + overlap for i in range(5)]


def analyze_adaptive(pair, *, space_levels=None, phase_levels=None, relative_tolerance=.02,
                     absolute_tolerances=None, strips=None, phases=None, **options):
    """逐轴加密到两次连续变化均通过，或给定级数用尽。

    显式给出级数时每轴至少三级。省略时从 strips、phases 开始，默认
    11 条带、8 相位。每次只提升未通过且尚有余量的轴，并在新的共同
    终点复核两轴。回调应为相同输入返回相同结果，求解失败直接抛出。
    """
    spaces = _schedule(space_levels, strips, "条带数", 11, 1)
    angles = _schedule(phase_levels, phases, "相位数", 8, 0)
    relative, absolute = _tolerances(relative_tolerance, absolute_tolerances)
    samples, rounds = {}, []
    started = perf_counter()

    def solve(key):
        before = perf_counter()
        result = analyze_pair(pair, strips=key[0], phases=key[1], **options)
        sample = resolution_sample(result)
        sample["elapsed_seconds"] = perf_counter() - before
        if not sample["validation"]["passed"]:
            failed = [name for name, ok in sample["validation"]["checks"].items() if not ok]
            raise ArithmeticError(f"条带 {key[0]}、相位 {key[1]} 的原数组校核未通过：{failed}")
        samples[key] = sample
        return result

    def check_axis(keys, levels):
        changes = []
        for a, b, low, high in zip(keys, keys[1:], levels, levels[1:]):
            change = compare_metrics(samples[a]["metrics"], samples[b]["metrics"],
                                     relative_tolerance=relative, absolute_tolerances=absolute)
            changes.append(dict(change, coarse_level=low, fine_level=high))
        return {"passed": all(c["passed"] for c in changes), "comparisons": changes}

    i = j = 2
    while True:
        ns, nph = spaces[i], angles[j]
        section = [(n, nph) for n in spaces[i-2:i+1]]
        cycle = [(ns, n) for n in angles[j-2:j+1]]
        # 只缓存轻量诊断。共同终点至少有一轴创下新最大值，最后求一次即可。
        for key in section[:-1] + cycle[:-1]:
            if key not in samples:
                solve(key)
        result = solve((ns, nph))
        space = check_axis(section, spaces[i-2:i+1])
        phase = check_axis(cycle, angles[j-2:j+1])
        rounds.append({"strips": ns, "phases": nph, "space": space, "phase": phase})
        advance_space = not space["passed"] and i + 1 < len(spaces)
        advance_phase = not phase["passed"] and j + 1 < len(angles)
        if not (advance_space or advance_phase):
            break
        i += int(advance_space)
        j += int(advance_phase)

    passed = space["passed"] and phase["passed"]
    report = {"schema": "adaptive_ltca_v1", "passed": passed,
              "status": "passed" if passed else "levels_exhausted",
              "space_levels": spaces, "phase_levels": angles,
              "relative_tolerance": relative, "absolute_tolerances": absolute,
              "refine_boundaries": result.inputs.get("refine_boundaries", False),
              "selected": {"strips": ns, "phases": nph}, "rounds": rounds,
              "samples": list(samples.values()), "elapsed_seconds": perf_counter() - started,
              "scope": "两轴末三级相邻变化；未验证连续解误差上界、原组件或实物精度"}
    return AdaptiveResult(result, report)


def analyze_adaptive_config(config, **settings):
    """解析固定工况。只接受离散级数与容差设置，显式级数覆盖配置中相应分辨率，保留起采相位。"""
    validated = validate_adaptive_settings(settings)
    pair, options = _analysis_arguments(config)
    for levels, count in (("space_levels", "strips"), ("phase_levels", "phases")):
        if validated.get(levels) is not None:
            options.pop(count, None)
    return analyze_adaptive(pair, **options, **validated)
