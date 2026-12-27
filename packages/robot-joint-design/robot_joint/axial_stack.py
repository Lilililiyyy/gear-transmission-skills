"""共享尺寸的轴向闭合。图样尺寸使用mm，均匀温升使用K。"""
from itertools import product
from math import isfinite


def _number(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError('尺寸链和温度参数必须是有限数值')
    return float(value)


class AxialStack:
    """先保持同名尺寸的代数关联，再求各独立温度组和制造尺寸的确定性极值。"""

    def __init__(self, dimensions, temperatures):
        self.temperatures = {}
        for group, interval in temperatures.items():
            low, high = map(_number,interval)
            if not low <= 0 <= high:
                raise ValueError('温升范围须包含参考温度零点')
            self.temperatures[group] = (low,high)
        self.dimensions = {}
        for name, size in dimensions.items():
            nominal = _number(size['nominal_mm'])
            low, high = map(_number,size['limits_mm'])
            group = size.get('thermal_group')
            alpha = _number(size.get('expansion_per_k',0))
            if not low <= nominal <= high or (group is not None and group not in self.temperatures):
                raise ValueError('公差范围或温度组无效：'+name)
            if group is None and alpha != 0:
                raise ValueError('有热膨胀系数的尺寸必须指定组：'+name)
            self.dimensions[name] = (nominal,low,high,group,alpha)
        self.nominal = {name:model[0] for name,model in self.dimensions.items()}

    def thermal_factor(self, name, temperatures):
        _,_,_,group,alpha = self.dimensions[name]
        factor = 1+alpha*temperatures.get(group,0)
        if factor <= 0:
            raise ValueError('热膨胀超出线性模型的正长度范围')
        return factor

    def evaluate(self, terms):
        """对已合并的有符号尺寸系数返回名义值、上下限与可回代的控制角点。"""
        terms = {name:_number(weight) for name,weight in terms.items() if weight != 0}
        nominal = sum(weight*self.nominal[name] for name,weight in terms.items())
        min_case = max_case = None
        for values in product(*self.temperatures.values()):
            thermal = dict(zip(self.temperatures,values))
            factors = {name:self.thermal_factor(name,thermal) for name in self.dimensions}
            for lower in (True, False):
                datum = self.nominal.copy()
                for name,weight in terms.items():
                    index = 1 if (weight > 0) == lower else 2
                    datum[name] = self.dimensions[name][index]
                actuals = {name:value*factors[name] for name,value in datum.items()}
                value = sum(weight*actuals[name] for name,weight in terms.items())
                case = {'value_mm':value,'temperature_rise_k':thermal,'actual_dimensions_mm':actuals}
                if lower and (min_case is None or value < min_case['value_mm']):
                    min_case = case
                if not lower and (max_case is None or value > max_case['value_mm']):
                    max_case = case
        return {'nominal_mm':nominal,'min':min_case,'max':max_case,'terms':terms}
