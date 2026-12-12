"""同一有限元网格的刚性工作面首触及受载传动误差分解。"""
from __future__ import annotations

import math


def _minimum_gap(pinion, wheel):
    """检索 P1 三角面交叠域的最小有符号间隙，含线和点交集。"""
    import numpy as np
    import shapely
    from .projected_fe_partition_arrays import _point_data

    p_faces, w_faces = wheel.tree.query(pinion.polygons)
    # 在任意交点，轮面高度不小于本三角最低点，小轮高度不超过本三角最高点。
    bounds = (wheel.heights[wheel.triangles].min(axis=1)[w_faces]
              - pinion.heights[pinion.triangles].max(axis=1)[p_faces])
    order = np.argsort(bounds, kind='stable')
    roundoff = 64 * np.finfo(float).eps * max(np.max(np.abs(b.world_nodes)) for b in (pinion, wheel))
    best = None
    for start in range(0, len(order), 256):
        candidates = order[start:start + 256]
        if best is not None:
            candidates = candidates[bounds[candidates] <= best['gap_m'] + roundoff]
            if not len(candidates):
                break
        pi, wi = p_faces[candidates], w_faces[candidates]
        overlap = shapely.intersection(pinion.polygons[pi], wheel.polygons[wi])
        xy, owners = shapely.get_coordinates(overlap, return_index=True)
        if not len(xy):
            continue
        p = _point_data(pinion, pi[owners], xy, barycentric_tolerance=pinion.barycentric_tolerance)
        w = _point_data(wheel, wi[owners], xy, barycentric_tolerance=wheel.barycentric_tolerance)
        gap = w['height_m'] - p['height_m']
        i = int(np.argmin(gap))
        if best is not None and gap[i] >= best['gap_m']:
            continue
        wheel_point = w['mapped_world_m'][i]
        facet = wi[owners[i]]
        velocity = np.cross(wheel.axis, wheel_point - wheel.axis_origin)
        # 在参考平面上的同一射线位置，旋转面的高度导数为 n·v / (n·e_n)。
        slope = (wheel.normals[facet] @ velocity) / wheel.cosines[facet]
        best = dict(gap_m=float(gap[i]), xy_m=xy[i].tolist(),
                    pinion_point_world_m=p['mapped_world_m'][i].tolist(), wheel_point_world_m=wheel_point.tolist(),
                    pinion_facet_node_ids=p['global_node_ids'][i].tolist(),
                    wheel_facet_node_ids=w['global_node_ids'][i].tolist(), gap_slope_m_per_rad=float(slope))
    return best


def _opening_edge_distance(compact, frames, contact):
    """由 FE 工作面单邻接边求见证点到真实开边的距离，单位 m。"""
    import numpy as np

    distances = {}
    for member in ('pinion', 'wheel'):
        facets = compact[member][contact['tooth_offset']]
        triangles = np.asarray(facets['triangles'])
        edges, counts = np.unique(np.sort(np.concatenate((triangles[:, :2], triangles[:, 1:],
                                                            triangles[:, ::2])), axis=1), axis=0, return_counts=True)
        if not np.any(counts == 1):
            distances[member] = None
            continue
        nodes = np.asarray(facets['nodes_m'])[edges[counts == 1]]
        segments = nodes @ np.asarray(frames[member + '_rotation_rows']).T + frames.get(member + '_translation_world_m', [0., 0., 0.])
        point = np.asarray(contact[member + '_point_world_m'])
        tangent = segments[:, 1] - segments[:, 0]
        fraction = np.clip(np.sum((point - segments[:, 0]) * tangent, axis=1) / np.sum(tangent ** 2, axis=1), 0., 1.)
        distances[member] = float(np.linalg.norm(point - segments[:, 0] - fraction[:, None] * tangent, axis=1).min())
    return distances


def solve_native_fe_tangency(compact, patches, frames, *, reference_follower_angle_rad,
        driving_angle_rad, pinion_to_wheel_ratio, loaded_follower_angle_rad, pinion_torque_nm,
        maximum_rotation_rad=0.002, gap_tolerance_m=1e-9, progress=None):
    """在指定齿对工作面上按实际载荷方向寻找局部零间隙姿态。

    两轮保持原网格、孔轴和安装姿态，仅让从动轮有限刚体转动。
    `compact` 为两轮按物理齿偏移索引的原 FE 工作面，`patches` 只需齿偏移和共同平面。
    返回角度为 rad、间隙为 m，受载角与参考角必须使用同一从动轴符号和零位。
    """
    from scipy.optimize import brentq
    from .native_fe_operator import _body_at_frames, advance_native_follower_frame
    from .projected_fe_body_arrays import ArrayProjectedFacetBody

    values = (reference_follower_angle_rad, driving_angle_rad, pinion_to_wheel_ratio,
              loaded_follower_angle_rad, pinion_torque_nm, maximum_rotation_rad, gap_tolerance_m)
    if any(isinstance(value, bool) or not math.isfinite(value) for value in values):
        raise ValueError('角度、齿数比、扭矩和容差须为有限 SI 数值')
    if min(pinion_to_wheel_ratio, maximum_rotation_rad, gap_tolerance_m) <= 0 or pinion_torque_nm == 0:
        raise ValueError('须给正的齿数比、搜索角和间隙容差，以及非零有符号小轮扭矩')
    if ('native_reference_follower_angle_rad' in frames and
            frames['native_reference_follower_angle_rad'] != reference_follower_angle_rad):
        raise ValueError('从动轮参考角与输入机械姿态不符')
    patches = tuple(patches)
    offsets = [patch['tooth_offset'] for patch in patches]
    if (not offsets or len(set(offsets)) != len(offsets) or set(compact) != {'pinion', 'wheel'}
            or any(set(member) != set(offsets) for member in compact.values())):
        raise ValueError('小轮、大轮和参考平面必须覆盖同一组唯一物理齿偏移')

    direction = math.copysign(1., pinion_torque_nm)
    bodies = []
    for patch in patches:
        k = patch['tooth_offset']
        plane = (patch['plane_origin_world_m'], patch['plane_tangent_rows'], patch['plane_outward_normal_world'])
        pinion = ArrayProjectedFacetBody(_body_at_frames(compact['pinion'][k], frames, 'pinion'), plane)
        bodies.append((k, plane, pinion))

    trials = {}

    def evaluate(q):
        if q in trials:
            return trials[q]['contact']['gap_m']
        phi = reference_follower_angle_rad + direction * q
        current = advance_native_follower_frame(frames, direction * q)
        contacts = []
        for k, plane, pinion in bodies:
            wheel = ArrayProjectedFacetBody(_body_at_frames(compact['wheel'][k], current, 'wheel'), plane)
            if pinion.cosines[0] <= 0 or wheel.cosines[0] >= 0:
                raise ValueError('共同平面法向须从小轮工作面指向大轮工作面')
            contact = _minimum_gap(pinion, wheel)
            contacts.append(dict(tooth_offset=k, **contact) if contact is not None else dict(tooth_offset=k, gap_m=None))
        available = [row for row in contacts if row['gap_m'] is not None]
        if not available:
            raise ArithmeticError('搜索姿态下没有两侧工作面的共同投影域')
        contact = min(available, key=lambda row: row['gap_m'])
        trials[q] = dict(follower_angle_rad=phi, contact=contact,
                         minimum_gap_by_tooth_m={str(row['tooth_offset']): row['gap_m'] for row in contacts})
        if progress is not None:
            progress(dict(stage='native_fe_unloaded_gap', follower_angle_rad=phi,
                          minimum_gap_m=contact['gap_m'], controlling_tooth_offset=contact['tooth_offset']))
        return contact['gap_m']

    initial_gap = evaluate(0.)
    opening = initial_gap < 0.
    # 导数只预测首个试探步长，开闭端点仍由真实有限位姿的间隙决定。
    initial_slope = abs(trials[0.]['contact']['gap_slope_m_per_rad'])
    step = min(max(1e-5, 1.1 * abs(initial_gap) / max(initial_slope, 1e-12)), maximum_rotation_rad)
    while True:
        q = -step if opening else step
        gap = evaluate(q)
        if (opening and gap > 0.) or (not opening and gap < 0.):
            first_open, first_closed = (q, 0.) if opening else (0., q)
            break
        if step == maximum_rotation_rad:
            raise ArithmeticError('搜索角范围内未取得有符号开离与穿入端点')
        step = min(2 * step, maximum_rotation_rad)

    root = brentq(evaluate, first_open, first_closed, xtol=1e-14)
    # 在根两侧重评有限位姿，保存非穿入侧角度和可复核的闭合证据。
    # 包络的方向由两端间隙确定，固定射线的面高度导数仅作诊断。
    for trial in range(8):
        probe = 1e-9 / 4**trial
        open_q, close_q = root - probe, root + probe
        if (max(abs(open_q), abs(close_q)) <= maximum_rotation_rad
                and 0. <= evaluate(open_q) <= gap_tolerance_m
                and -gap_tolerance_m <= evaluate(close_q) < 0.):
            break
    else:
        raise ArithmeticError('首触双端有限转角复查未达到指定间隙容差')
    unloaded = trials[open_q]
    contact = unloaded['contact']
    distances = _opening_edge_distance(compact, advance_native_follower_frame(frames, direction * open_q), contact)
    if direction * (loaded_follower_angle_rad - unloaded['follower_angle_rad']) < -2 * probe:
        raise ArithmeticError('已归档受载角位于无载首触的开离方向')
    nominal = -pinion_to_wheel_ratio * driving_angle_rad
    return dict(unloaded_follower_angle_rad=unloaded['follower_angle_rad'],
                unloaded_te_rad=unloaded['follower_angle_rad'] - nominal,
                elastic_te_rad=loaded_follower_angle_rad - unloaded['follower_angle_rad'],
                total_loaded_te_rad=loaded_follower_angle_rad - nominal,
                minimum_gap_m=contact['gap_m'], contact=contact, contact_open_edge_distance_m=distances,
                minimum_gap_by_tooth_m=unloaded['minimum_gap_by_tooth_m'],
                bracket=dict(open=unloaded, closed=trials[close_q]),
                candidate_tooth_offsets=offsets, closing_direction=direction,
                search_samples=[dict(follower_angle_rad=row['follower_angle_rad'], minimum_gap_m=row['contact']['gap_m'])
                                for _, row in sorted(trials.items())],
                gap_tolerance_m=gap_tolerance_m, whole_gear_interference_checked=False)
