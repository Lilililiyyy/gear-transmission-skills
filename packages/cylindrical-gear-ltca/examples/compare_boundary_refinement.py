"""新写验证工具。固定相位序列，比较均匀、局部和全条带二分的成本及响应。"""
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

ROOT = next(p for p in Path(__file__).resolve().parents
            if (p/"pyproject.toml").is_file() and (p/"gear_contact").is_dir())
sys.path.insert(0, str(ROOT))

from gear_contact import analyze_config, export_result
from gear_contact.convergence import compare_metrics, resolution_sample
from gear_contact.io import write_json


def compare(config, output):
    """局部模式以同一粗级为起点；全条带二分仅作对照，不能假定为精确解。"""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    strips = config.get("strips", 21)
    if isinstance(strips, bool) or not isinstance(strips, int) or strips < 2:
        raise ValueError("初始条带数必须为至少 2 的整数")
    samples = {}
    for name, count, local in (("base", strips, False), ("local", strips, True),
                               ("uniform", 2*strips, False)):
        start = perf_counter()
        result = analyze_config(dict(config, strips=count, refine_boundaries=local))
        elapsed = perf_counter() - start
        export_result(result, output/name)
        row = resolution_sample(result)
        if not row["validation"]["passed"]:
            raise ArithmeticError(f"{name} 的原数组未通过平衡与互补校核")
        samples[name] = dict(row, elapsed_seconds=elapsed)
    comparisons = {k: compare_metrics(samples[k]["metrics"], samples["uniform"]["metrics"])
                   for k in ("base", "local")}
    report = {"samples": samples, "against_uniform": comparisons,
              "scope": "同相位下三种网格的差异；不代表离散收敛，耗时含试算、不含导出"}
    write_json(output/"comparison.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="内置齿梁工况 JSON")
    parser.add_argument("--output", type=Path, required=True, help="新的结果目录")
    args = parser.parse_args()
    report = compare(json.loads(args.input.read_text(encoding="utf-8-sig")), args.output)
    for name, row in report["samples"].items():
        print(f"{name}：最终 {row['final_cells']} 单元，试算 {row['trial_cells']} 单元，"
              f"计算耗时 {row['elapsed_seconds']:.3f} s")
