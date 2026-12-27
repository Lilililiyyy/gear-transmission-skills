"""新写机器人关节（NGW）命令入口：支持单级校核、需求选型、双级串联及独立复算。"""
import argparse
import json
import sys


def main(argv=None):
    parser = argparse.ArgumentParser(description='机器人关节（NGW 行星传动）设计与校核 Skill')
    commands = parser.add_subparsers(dest='command', required=True)
    check = commands.add_parser('check', help='校验输入结构、几何装配条件与内核身份，不执行接触迭代')
    run = commands.add_parser('run', help='执行单级关节校核、需求选型或双级串联初算，保存可复算结果')
    replay = commands.add_parser('replay', help='校验原结果哈希与内核身份后重新求解并逐项对比')
    for command in (check, run):
        command.add_argument('request', help='原生 SI 单位 JSON 输入文件')
        command.add_argument('--mode', choices=('auto', 'analyze', 'design', 'two-stage'), default='auto',
                             help='运行模式，默认按输入字段自动识别')
    for command in (run, replay):
        command.add_argument('--output', required=True, help='尚不存在的新结果目录')
        command.add_argument('--plots', action='store_true', help='输出工程总览与齿面接触压力图（PNG/SVG/PDF）')
        command.add_argument('--lang', choices=('zh', 'en'), default=None if command is replay else 'zh',
                             help='图表语言：zh（默认）或 en')
    replay.add_argument('result', help='已完成的原结果目录')
    args = parser.parse_args(argv)
    try:
        from .robot_joint_workflow import identity, prepare_request, read_json, replay_run, run_case
        if args.command == 'check':
            resolved, _, summary = prepare_request(read_json(args.request), mode=args.mode)
            result = {
                'request_valid': True,
                'mode': resolved,
                'summary': summary,
                'identity': identity(),
                'scope': '输入结构与基本几何检查；未执行齿面接触求解或候选枚举',
            }
        elif args.command == 'run':
            run_record = run_case(read_json(args.request), args.output, mode=args.mode,
                                  plots=args.plots, lang=args.lang)
            result = {
                'status': run_record['status'],
                'mode': run_record['mode'],
                'analysis_completed': run_record['analysis_completed'],
                'summary': run_record['summary'],
                'figures': run_record['figures'],
                'output': args.output,
            }
        else:
            result = replay_run(args.result, args.output, plots=args.plots, lang=args.lang)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return 1 if result.get('passed') is False else 0
    except Exception as error:
        print(json.dumps({'status': 'failed', 'error': type(error).__name__, 'message': str(error)},
                         ensure_ascii=False), file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
