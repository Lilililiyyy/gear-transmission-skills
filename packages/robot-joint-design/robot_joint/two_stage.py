"""新写的双级直齿 NGW 串联初算。两圈止转，两个独立行星架，H1 刚接 S2。"""
from __future__ import annotations

from dataclasses import asdict
import math

from .planetary import PlanetaryStage, _finite_scalar, speed_map, stage_geometry


def two_stage_geometry(first: PlanetaryStage, second: PlanetaryStage) -> dict:
    """沿用单级同心、均布、邻接及根切筛查。共用连续内齿只核对名义齿形的必要条件。"""
    stages = []
    for stage in (first, second):
        geometry = stage_geometry(stage)
        stages.append({
            **asdict(stage),
            'ratio': geometry['ratio'],
            'sun_pitch_diameter_m': 2 * geometry['sun_radius_m'],
            'planet_pitch_diameter_m': 2 * geometry['planet_radius_m'],
            'ring_pitch_diameter_m': 2 * geometry['ring_radius_m'],
            'center_distance_m': geometry['carrier_radius_m'],
            'assembly_index': geometry['assembly_index'],
            'adjacent_tip_clearance_m': geometry['adjacent_tip_clearance_m'],
            'undercut_screen': geometry['undercut_screen'],
        })
    same_profile = (first.ring_teeth == second.ring_teeth
                    and math.isclose(first.module_m, second.module_m, rel_tol=1e-12)
                    and math.isclose(first.pressure_angle_rad, second.pressure_angle_rad, rel_tol=1e-12))
    return {
        'stages': stages,
        'ratio': stages[0]['ratio'] * stages[1]['ratio'],
        'continuous_ring_nominal_match': same_profile,
    }


def analyze_two_stage(first: PlanetaryStage, second: PlanetaryStage, *,
                      motor_torque_n_m: float, motor_speed_rad_s: float | None = None,
                      first_efficiency: float = 1.0, second_efficiency: float = 1.0) -> dict:
    """正向功流的稳态串联计算。扭矩有符号，单路切向力为太阳轮输入侧均载幅值。

    各级效率集中折算在本级输出，供下一级采用。忽略惯性，若省略转速则只算力矩。
    允许两轴同向反转。电机吸收机械功率的反驱工况需要独立的效率模型。
    """
    torque = _finite_scalar(motor_torque_n_m, '电机输入扭矩')
    speed = None
    if motor_speed_rad_s is not None:
        speed = _finite_scalar(motor_speed_rad_s, '电机角速度')
        if torque * speed < 0:
            raise ValueError('反驱工况超出正向功流模型')
    result = two_stage_geometry(first, second)
    for stage, row, efficiency in zip((first, second), result['stages'],
                                      (first_efficiency, second_efficiency)):
        efficiency = _finite_scalar(efficiency, '正向效率', positive=True)
        if efficiency > 1:
            raise ValueError('正向效率不得超过 1')
        output_torque = efficiency * row['ratio'] * torque
        row.update(
            efficiency=efficiency,
            sun_input_torque_n_m=torque,
            carrier_output_torque_n_m=output_torque,
            nominal_tangential_force_n=2 * abs(torque) / (stage.planet_count * row['sun_pitch_diameter_m']),
        )
        if speed is not None:
            row['speeds'] = speed_map(stage, speed / row['ratio'])
            row['power_loss_w'] = (1 - efficiency) * torque * speed
            speed = row['speeds']['carrier_rad_s']
        torque = output_torque
    result['output_torque_n_m'] = torque
    result['output_speed_rad_s'] = speed
    result['total_efficiency'] = first_efficiency * second_efficiency
    return result
