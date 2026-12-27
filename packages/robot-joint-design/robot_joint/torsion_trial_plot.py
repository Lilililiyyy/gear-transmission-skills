"""按公开工程图风格呈现装载历史与承载窗分支刚度。"""
import math

from .figure_style import BLUE, RED, publication_settings, save_publication_figure


def plot_trial(trial, description, stem, language):
    import matplotlib as mpl
    import matplotlib.pyplot as plt

    zh = language == 'zh'
    measured = trial['metadata']['torque_source'] == 'measured_reaction'
    low, high = description['absolute_torque_window_n_m']
    labels = ('加载', '卸载') if zh else ('Loading', 'Unloading')
    with mpl.rc_context(publication_settings(language)):
        fig, (curve, stiffness) = plt.subplots(1, 2, figsize=(10.5, 4.35),
            width_ratios=(1.45, 1), layout='constrained')
        try:
            rows = trial['samples']
            angle_field = description['angle_field']
            full_x = [row['output_torque_n_m'] for row in rows]
            curve.plot(full_x, [math.degrees(row[angle_field]) for row in rows], color='#aab4bf', linewidth=.65)
            for i, (phase, color) in enumerate((('loading', BLUE), ('unloading', RED))):
                trace = [math.degrees(row[angle_field]) if row['phase'] == phase
                         and low <= abs(row['output_torque_n_m']) <= high else math.nan for row in rows]
                curve.plot(full_x, trace, linewidth=1.05, color=color, label=labels[i])
                for j, flank in enumerate(('positive', 'negative')):
                    value = description['phase_fits'][flank][phase]['stiffness_n_m_per_rad']
                    if value is not None:
                        bar = stiffness.bar(j + (i-.5)*.32, value, width=.28, color=color)
                        stiffness.bar_label(bar, labels=[f'{value:.0f}'], padding=2)
            stiffness.margins(y=.13)
            stiffness.set_xticks([0, 1], ['正向', '反向'] if zh else ['Positive', 'Negative'])
            stiffness.set_ylabel('窗口拟合刚度 (N·m/rad)' if zh else 'Window-fit stiffness (N·m/rad)')
            torque_label = ('实测' if measured else '指令')+'输出扭矩 (N·m)' if zh else (
                'Measured' if measured else 'Commanded')+' output torque (N·m)'
            curve.set(xlabel=torque_label, ylabel='输出侧相对角 (°)' if zh else 'Output-referred relative angle (°)')
            curve.legend(loc='upper left')
            for axis in (curve, stiffness):
                axis.grid(axis='y', alpha=.17)
                axis.set_axisbelow(True)
            kind = trial['metadata']['data_kind']
            heading = ('单次扭转扫描' if kind == 'bench' else '合成扭转试次') if zh else (
                'Single bench torsion sweep' if kind == 'bench' else 'Synthetic torsion trial')
            note = (f'有色区段用于 {low:g}–{high:g} N·m 窗口拟合。' if zh else
                f'Colored segments define the {low:g}–{high:g} N·m fitting window.')
            save_publication_figure(fig, stem, title=heading, footnote=note, language=language)
        finally:
            plt.close(fig)
