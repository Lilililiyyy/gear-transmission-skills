"""由命名JSON执行可复现计算的简洁命令入口。"""
import argparse
import json
from pathlib import Path

from .config import analyze_config
from .adaptive import analyze_adaptive_config, validate_adaptive_settings
from .io import export_result, export_adaptive


def main():
    parser = argparse.ArgumentParser(description="渐开线圆柱齿轮准静态承载齿面接触分析（LTCA）")
    parser.add_argument("input", type=Path, help="命名JSON输入配置，内部采用SI单位")
    parser.add_argument("--output", required=True, type=Path, help="结果目录")
    parser.add_argument("--plots", action="store_true", help="同时生成中文PNG/SVG图表")
    parser.add_argument("--adaptive", type=Path, metavar="SETTINGS",
                        help="启用双轴自适应求解，指定加密级数与容差的 JSON 文件")
    parser.add_argument("--require-convergence", action="store_true", help="离散未通过时保存结果并返回 2")
    args = parser.parse_args()
    if args.require_convergence and not args.adaptive:
        parser.error("--require-convergence 须与 --adaptive 同用")
    config = json.loads(args.input.read_text(encoding="utf-8-sig"))
    output = args.output
    if args.adaptive:
        settings = json.loads(args.adaptive.read_text(encoding="utf-8-sig"))
        try:
            settings = validate_adaptive_settings(settings)
        except ValueError as error:
            parser.error(str(error))
        if output.exists() and (not output.is_dir() or any(output.iterdir())):
            parser.error("自适应研究须写入空目录")
        study = analyze_adaptive_config(config, **settings)
        export_adaptive(study, output)
        result = study.result
        output = output / "final"
    else:
        result = analyze_config(config)
        export_result(result, output)
    if args.plots:
        from .plotting import plot_analysis
        plot_analysis(result, output)
    summary = dict(result.summary)
    if args.adaptive:
        summary["adaptive"] = {key: study.report[key] for key in ("passed", "status", "selected")}
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    if args.require_convergence and not study.passed:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
