"""从速比、空间、载荷和判据生成零变位直齿NGW关节的独立候选。"""
from copy import deepcopy
from fractions import Fraction
from itertools import product
import math
from numbers import Real

from .analysis import analyze_joint
from .electromechanical import motor_duty
from .gears import CouplingConvergenceError, gear_pairs
from .planetary import PlanetaryStage, stage_geometry


ORDER_KEYS = ('gear_blank_mass_kg', 'axial_stack_m', 'outer_diameter_m', 'ratio_error')
MOTOR_CHECKS = ('motor_speed', 'motor_peak_torque', 'motor_continuous_screen', 'brake_static_screen')


def _fields(data, required, name, optional=()):
    if not isinstance(data, dict) or set(required)-set(data) or set(data)-set(required)-set(optional):
        raise ValueError(f'{name}包含未知字段或缺少必要字段')


def _scalar(value, name, *, minimum=0, strict=True):
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
        raise ValueError(f'{name}须为有限实数')
    if value < minimum or (strict and value == minimum):
        raise ValueError(f'{name}超出取值范围')
    return float(value)


def _positive_int(value, name, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name}须为不小于{minimum}的整数')
    return value


def _teeth_bounds(data, name):
    if not isinstance(data, list) or len(data) != 2:
        raise ValueError(f'{name}须为[min,max]整数数组')
    lower, upper = (_positive_int(value, name, 3) for value in data)
    if lower > upper:
        raise ValueError(f'{name}上下界顺序错误')
    return lower, upper


def _options(values, name, parse):
    if not isinstance(values, list) or not values:
        raise ValueError(f'{name}须为非空数组')
    normalized = [parse(value) for value in values]
    if len(set(normalized)) != len(normalized):
        raise ValueError(f'{name}存在重复候选')
    return sorted(normalized)


def _inputs(requirements):
    _fields(requirements, {'design_id', 'search', 'package', 'analysis', 'rank_by',
        'required_checks', 'maximum_evaluations'}, '设计需求', {'source_notes'})
    design_id = requirements['design_id']
    if not isinstance(design_id, str) or not design_id.strip():
        raise ValueError('design_id须为非空字符串')
    search = requirements['search']
    _fields(search, {'target_ratio', 'ratio_tolerance', 'sun_teeth_range', 'planet_teeth_range',
        'modules_m', 'face_widths_m', 'planet_counts', 'pressure_angle_rad'}, 'search')
    target = _scalar(search['target_ratio'], '目标速比', minimum=2)
    tolerance = _scalar(search['ratio_tolerance'], '速比绝对容差', strict=False)
    if target-tolerance <= 2:
        raise ValueError('本拓扑的搜索速比区间下界须大于2')
    center, half = Fraction(str(target)), Fraction(str(tolerance))
    bounds = (center-half, center+half)
    sun = _teeth_bounds(search['sun_teeth_range'], '太阳轮齿数范围')
    planet = _teeth_bounds(search['planet_teeth_range'], '行星轮齿数范围')
    modules = _options(search['modules_m'], '模数', lambda value: _scalar(value, '模数m'))
    widths = _options(search['face_widths_m'], '齿宽', lambda value: _scalar(value, '齿宽m'))
    counts = _options(search['planet_counts'], '行星数', lambda value: _positive_int(value, '行星数', 2))
    angle = _scalar(search['pressure_angle_rad'], '压力角rad')
    if angle >= math.pi/2:
        raise ValueError('压力角须小于π/2')
    package = requirements['package']
    _fields(package, {'max_outer_diameter_m', 'max_axial_stack_m', 'motor_outer_diameter_m',
        'motor_length_m', 'output_support_outer_diameter_m', 'case_radial_reserve_m',
        'non_gear_axial_reserve_m', 'ring_rim_thickness_m', 'sun_bore_diameter_m',
        'planet_bore_diameter_m', 'minimum_bore_wall_m', 'minimum_planet_tip_gap_m',
        'gear_density_kg_m3', 'minimum_transverse_contact_ratio', 'minimum_pin_end_spacing_extra_m'},
        'package')
    package = {name: _scalar(value, name, strict=name not in ('sun_bore_diameter_m',
        'minimum_planet_tip_gap_m', 'minimum_pin_end_spacing_extra_m')) for name, value in package.items()}
    if package['minimum_transverse_contact_ratio'] <= 1:
        raise ValueError('要求端面重合度大于1')
    rank = requirements['rank_by']
    if not isinstance(rank, list) or not rank or any(key not in ORDER_KEYS for key in rank) or len(set(rank)) != len(rank):
        raise ValueError('rank_by须为不重复的有效排序指标')
    required_checks = requirements['required_checks']
    if (not isinstance(required_checks, list) or not required_checks
            or any(not isinstance(name, str) or not name for name in required_checks)
            or len(set(required_checks)) != len(required_checks)):
        raise ValueError('required_checks须列出不重复的必验约束')
    base = requirements['analysis']
    _fields(base, {'duty_segments', 'load_sharing', 'mesh', 'support', 'bearings', 'motor',
        'drive', 'thermal', 'precision'},
        'analysis', {'design_limits', 'thermal_mode', 'planet_support', 'dc_bus'})
    # 变更齿数和齿宽后，不能沿用单一工况的评级因子或热点应力谱。
    if len(counts) > 1:
        for key, value in base['load_sharing'].items():
            if key not in ('sun_radial_stiffness_n_per_m', 'pin_stiffness_source') and isinstance(value, list):
                raise ValueError('改变行星数时，分载参数须为全行星共用值')
        for key in ('sun_planet_misalignment_m', 'planet_ring_misalignment_m'):
            if isinstance(base['mesh'].get(key), list):
                raise ValueError('改变行星数时，齿宽失准须为标量')
        if base['mesh'].get('alignment_maps'):
            raise ValueError('改变行星数时，不可复用固定尺寸的失准传递矩阵')
    support = base.get('planet_support')
    if support is not None:
        _fields(support, {'pins', 'bearing_ratings'}, 'planet_support')
        if not isinstance(support['pins'], dict) or not isinstance(support['bearing_ratings'], dict):
            raise ValueError('选型须给出全行星共用的销及轴承参数')
        if 'support_span_m' in support['pins']:
            raise ValueError('设计流程按候选齿宽生成销跨距，不接受固定support_span_m')
        if base['load_sharing'].get('pin_stiffness_source') != 'pin_geometry':
            raise ValueError('给出销设计时须以pin_geometry将候选跨距反馈至系统')
        if _scalar(support['pins'].get('diameter_m'), '销径m') >= package['planet_bore_diameter_m']:
            raise ValueError('行星轮轴承外廓直径须大于销径')
        _scalar(support['pins'].get('loaded_width_m'), '销中央受载宽度m')
    return base, center, bounds, sun, planet, modules, widths, counts, angle, package


def _package_metrics(stage, pairs, geometry, package):
    sun = pairs['sun_planet'].pinion
    planet = pairs['sun_planet'].wheel
    ring = pairs['planet_ring'].wheel
    radius = ring.root_radius_m+package['ring_rim_thickness_m']
    sun_bore = package['sun_bore_diameter_m']/2
    planet_bore = package['planet_bore_diameter_m']/2
    blank_area = math.pi*(sun.tip_radius_m**2-sun_bore**2 +
        stage.planet_count*(planet.tip_radius_m**2-planet_bore**2) +
        radius**2-ring.tip_radius_m**2)
    motor_section = package['motor_outer_diameter_m']+2*package['case_radial_reserve_m']
    ring_section = 2*(radius+package['case_radial_reserve_m'])
    support_section = package['output_support_outer_diameter_m']+2*package['case_radial_reserve_m']
    return {
        'outer_diameter_m': max(ring_section, motor_section, support_section),
        'motor_section_od_m': motor_section, 'ring_section_od_m': ring_section,
        'output_support_section_od_m': support_section, 'ring_blank_od_m': 2*radius,
        'axial_stack_m': package['motor_length_m']+stage.face_width_m+package['non_gear_axial_reserve_m'],
        'gear_blank_mass_kg': package['gear_density_kg_m3']*blank_area*stage.face_width_m,
        'sun_root_to_bore_wall_m': sun.root_radius_m-sun_bore,
        'planet_root_to_bore_wall_m': planet.root_radius_m-planet_bore,
        'adjacent_planet_tip_gap_m': geometry['adjacent_tip_clearance_m'],
        'minimum_transverse_contact_ratio': min(pair.transverse_contact_ratio for pair in pairs.values()),
        'carrier_pitch_circle_diameter_m': 2*geometry['carrier_radius_m'],
        'pin_support_span_m': stage.face_width_m+package['minimum_pin_end_spacing_extra_m'],
    }


def _precheck_motor(base, ratio):
    terms = {'duration_s', 'output_torque_n_m', 'output_speed_rad_s', 'output_acceleration_rad_s2'}
    segments = [{key:value for key,value in segment.items() if key in terms}
                for segment in base['duty_segments']]
    result = motor_duty(segments, ratio, motor=base['motor'], **base['drive'])
    return [name for name, passed in zip(MOTOR_CHECKS, (result['within_speed_limit'],
        result['within_peak_torque_limit'], result['continuous_duty_screen_pass'],
        result['brake_static_screen_pass'])) if not passed]


def _full_config(requirements, row, base, *, rating_for_stage):
    candidate = deepcopy(base)
    candidate.update(schema_version=1, case_id=requirements['design_id']+'_'+row['candidate_id'],
                     stage=deepcopy(row['stage']))
    if 'planet_support' in candidate:
        candidate['planet_support']['pins']['support_span_m'] = row['package']['pin_support_span_m']
    if rating_for_stage is not None:
        candidate['rating'] = rating_for_stage(PlanetaryStage(**row['stage']))
    return candidate


def design_joint_from_requirements(requirements, *, rating_for_stage=None):
    """独立搜索有限齿轮设计域，按排名完整校核，输出首个满足要求的候选。

    度量仅为名义外形包络和齿坯体积。任何未求解或不收敛点均保留状态。
    仅当所有排序在前的候选均明确不满足判据时，才确认所选排名。
    rating_for_stage允许由调用方为每个几何提供独立生成的显式评级因子。
    """
    base, target, bounds, sun_range, planet_range, modules, widths, counts, angle, package = _inputs(requirements)
    if rating_for_stage is not None and not callable(rating_for_stage):
        raise ValueError('rating_for_stage必须可调用')
    if rating_for_stage is None and {'minimum_contact_safety_factor', 'minimum_bending_safety_factor'} & (
            set(requirements['required_checks']) | set(base.get('design_limits', {}))):
        raise ValueError('齿面或齿根评级要求逐候选的rating_for_stage因子')
    budget = _positive_int(requirements['maximum_evaluations'], '完整候选分析预算')
    rank = requirements['rank_by']
    rows, motor_cache = [], {}
    for sun in range(sun_range[0], sun_range[1]+1):
        p_min = max(planet_range[0], math.ceil((bounds[0]-2)*sun/2))
        p_max = min(planet_range[1], math.floor((bounds[1]-2)*sun/2))
        for planet, count, module, width in product(range(p_min, p_max+1), counts, modules, widths):
            ring = sun+2*planet
            exact_ratio = Fraction(sun+ring, sun)
            stage = {'sun_teeth':sun, 'planet_teeth':planet, 'ring_teeth':ring, 'planet_count':count,
                     'module_m':module, 'face_width_m':width, 'pressure_angle_rad':angle}
            row = {'candidate_id':f'g{len(rows)+1:04d}', 'stage':stage, 'ratio':float(exact_ratio),
                'ratio_error':float(abs(exact_ratio-target)), 'package':None,
                'status':'pending', 'reasons':[], 'calculation':None}
            rows.append(row)
            try:
                model = PlanetaryStage(**stage)
                geometry = stage_geometry(model)
                pairs = gear_pairs(model)
            except ValueError as error:
                row.update(status='geometry_rejected', reasons=[str(error)])
                continue
            metrics = _package_metrics(model, pairs, geometry, package)
            row['package'] = metrics
            reasons = []
            if not all(geometry['undercut_screen'][name] for name in
                       ('sun_no_undercut_screen', 'planet_no_undercut_screen')):
                reasons.append('external_undercut_screen')
            for key, limit in (('outer_diameter_m', package['max_outer_diameter_m']),
                               ('axial_stack_m', package['max_axial_stack_m'])):
                if metrics[key] > limit+1e-12:
                    reasons.append(key)
            for key, limit in (('sun_root_to_bore_wall_m', package['minimum_bore_wall_m']),
                               ('planet_root_to_bore_wall_m', package['minimum_bore_wall_m']),
                               ('adjacent_planet_tip_gap_m', package['minimum_planet_tip_gap_m']),
                               ('minimum_transverse_contact_ratio', package['minimum_transverse_contact_ratio'])):
                if metrics[key]+1e-12 < limit:
                    reasons.append(key)
            if 'planet_support' in base and width+1e-12 < base['planet_support']['pins']['loaded_width_m']:
                reasons.append('planet_bearing_width')
            if reasons:
                row.update(status='package_rejected', reasons=reasons)
                continue
            if exact_ratio not in motor_cache:
                motor_cache[exact_ratio] = _precheck_motor(base, row['ratio'])
            if motor_cache[exact_ratio]:
                row.update(status='motor_rejected', reasons=list(motor_cache[exact_ratio]))

    def ranking(row):
        values = {**row['package'], 'ratio_error':row['ratio_error']}
        return tuple(round(values[key], 12) for key in rank)+(row['candidate_id'],)

    queue = sorted((row for row in rows if row['status']=='pending'), key=ranking)
    count = 0
    recommendation = result = None
    for position, row in enumerate(queue, 1):
        row['evaluation_rank'] = position
        if recommendation is not None or count >= budget:
            row['status'] = 'not_evaluated_after_selection' if recommendation else 'not_evaluated_budget'
            continue
        count += 1
        config = _full_config(requirements, row, base, rating_for_stage=rating_for_stage)
        try:
            candidate = analyze_joint(config)
        except CouplingConvergenceError as error:
            row.update(status='not_converged', reasons=[str(error)])
            continue
        summary = candidate.summary
        checks = summary['check_details']
        unknown = set(requirements['required_checks'])-set(checks)
        if unknown:
            raise ValueError('未知必须判据：'+', '.join(sorted(unknown)))
        missing = [name for name in requirements['required_checks']
                   if checks[name]['status'] not in ('passed', 'failed')]
        failures = [name for name, check in checks.items() if check['status']=='failed']
        row['calculation'] = {key: summary[key] for key in ('maximum_contact_pressure_pa',
            'minimum_output_torsional_stiffness_n_m_per_rad', 'maximum_angle_budget_rad',
            'maximum_load_share_factor', 'maximum_motor_temperature_k', 'maximum_gear_temperature_k')}
        row['reasons'] = missing+failures
        if missing:
            row['status'] = 'checks_missing'
        elif failures:
            row['status'] = 'checks_failed'
        elif not summary['all_couplings_converged']:
            row['status'] = 'not_converged'
        else:
            row['status'] = 'selected'
            recommendation, result = row, candidate
    unresolved = {'not_converged', 'checks_missing', 'not_evaluated_budget'}
    ranking_confirmed = recommendation is not None and not any(
        row['status'] in unresolved and row['evaluation_rank'] < recommendation['evaluation_rank'] for row in queue)
    status = ('selected' if recommendation is not None else 'inconclusive' if any(
        row['status'] in unresolved for row in queue) else 'no_feasible_candidate')
    return {'status':status, 'candidate_count':len(rows), 'evaluated_count':count, 'rank_by':list(rank),
            'ranking_confirmed':ranking_confirmed, 'candidates':rows, 'selected':recommendation,
            'selected_result':result, 'physical_validation':False,
            'scope':'有限参数网格的方案筛选。齿坯质量为排序代理，包络按给定径向分区和轴向预留量计算。'
                    '结构、配合、制造及实际验收需单独完成。'}
