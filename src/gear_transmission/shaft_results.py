"""新写轴系结果导出。节点与支承编号沿用内核，向量保留原坐标方向和 SI 单位。"""
import csv
from math import hypot


def _nodes(result):
    for index, (phase, rotation) in enumerate(zip(result.phase, result.rotations, strict=True)):
        shafts = rotation.elastic_diagnostics['shaft_bearing']
        for member in ('pinion', 'wheel'):
            shaft = shafts[member]
            # 反力按输入支承顺序排列，不能按节点序号直接取行。
            reactions = dict(zip(shaft['bearing_nodes'], shaft['bearing_reactions_n'], strict=True))
            states = zip(shaft['node_positions_m'], shaft['translation_m'], shaft['rotation_rad'], strict=True)
            for node, (position, translation, angles) in enumerate(states):
                yield index, phase, member, node, position, translation, angles, reactions.get(node)


def export_shaft_nodes(result, path):
    """每相位每节点一行。未安装轴承的节点反力留空，区别于实际零反力。"""
    extrema = {}
    with path.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('phase_index', 'phase', 'member', 'node', 'position_m',
                         'ux_m', 'uy_m', 'uz_m', 'rx_rad', 'ry_rad', 'rz_rad', 'fx_n', 'fy_n', 'fz_n'))
        for i, phase, member, node, pos, u, r, force in _nodes(result):
            writer.writerow((i, phase, member, node, pos, *u, *r,
                             *(force if force is not None else ('', '', ''))))
            peaks = extrema.setdefault(member, {})
            for key, vector in (('translation_m', u), ('rotation_rad', r), ('bearing_reaction_n', force)):
                if vector is None:
                    continue
                value = hypot(*vector)
                if key not in peaks or value > peaks[key]['value']:
                    peaks[key] = {'value': value, 'phase_index': i, 'phase': float(phase), 'node': node}
    return extrema
