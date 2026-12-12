"""在实际接触位姿交叉核验已声明 CAD 边缘与双侧 FE 压力网格。"""
from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from numbers import Integral

from .native_fe_operator import (MEMBERS, _body_at_frames, _check_physical_boundaries,
    _input_identity, fingerprint)
from .projected_fe_partition import _validated_plane


def _grid_mask(value, shape, name):
    import numpy as np

    mask = np.asarray(value)
    if mask.shape != shape or mask.dtype.kind != 'b':
        raise ValueError(name+'须为与实际网格同形状的布尔数组')
    return mask.copy()


def _cardinal_scope(mask):
    """只扫描请求格及其直接四邻，保持压力格行列方向。"""
    scope = mask.copy()
    scope[1:, :] |= mask[:-1, :]
    scope[:-1, :] |= mask[1:, :]
    scope[:, 1:] |= mask[:, :-1]
    scope[:, :-1] |= mask[:, 1:]
    return scope


def _common_covered_areas(cells, bodies, batch_cells):
    """按原算子顺序交片，核验实际面积与重复覆盖，不生成载荷列。"""
    import numpy as np
    import shapely

    areas = np.zeros(len(cells), dtype=float)
    complete = np.zeros(len(cells), dtype=bool)
    usable = np.zeros(len(cells), dtype=bool)
    first, second = bodies
    for start in range(0, len(cells), batch_cells):
        stop = min(start+batch_cells, len(cells))
        bounds = np.asarray([cell['bounds_xy_m'] for cell in cells[start:stop]])
        rectangles = shapely.box(*bounds.T)
        nominal = shapely.area(rectangles)
        index, first_facets = first.tree.query(rectangles,predicate='intersects')
        first_parts = shapely.intersection(rectangles[index],first.polygons[first_facets])
        positive = shapely.area(first_parts)>0
        first_parts, index = first_parts[positive], index[positive]
        matches, second_facets = second.tree.query(first_parts,predicate='intersects')
        overlap = shapely.intersection(first_parts[matches],second.polygons[second_facets])
        pieces, owner = shapely.get_parts(overlap,return_index=True)
        positive = shapely.area(pieces)>0
        pieces, owner = pieces[positive], owner[positive]
        if len(pieces)>1000000:
            raise ValueError('本批真实正面积交片数超过预检上限')
        if (np.any(shapely.get_type_id(pieces)!=3) or np.any(shapely.get_num_interior_rings(pieces))):
            raise ValueError('双侧真实三角交片须为无孔面，异常拓扑保留未决')
        ids = index[matches[owner]]
        order = np.argsort(ids,kind='stable')
        offsets = np.r_[0,np.cumsum(np.bincount(ids,minlength=len(rectangles)))]
        for i,(a,b) in enumerate(zip(offsets[:-1],offsets[1:])):
            if a==b:
                usable[start+i] = True
                continue
            selected = pieces[order[a:b]]
            covered = shapely.union_all(selected)
            area = float(covered.area)
            total = float(shapely.area(selected).sum())
            excess = float(covered.difference(rectangles[i]).area)
            missing = float(rectangles[i].difference(covered).area)
            nominal_tolerance = 2e-12*nominal[i]
            clipped_tolerance = 2e-12*total
            is_complete = (missing<=nominal_tolerance and excess<=nominal_tolerance
                and abs(total-nominal[i])<=nominal_tolerance and total-area<=nominal_tolerance)
            complete[start+i] = is_complete
            usable[start+i] = is_complete or (abs(total-area)<=clipped_tolerance and excess<=clipped_tolerance)
            areas[start+i] = area
    return areas, complete, usable


def _complete_projection_samples(cells, complete, bodies, grid):
    """完整格须有原中心及四角射线，裁切格不依赖这些点。"""
    import numpy as np
    import shapely

    indices = np.flatnonzero(complete)
    if not len(indices):
        return complete.copy()
    bounds = np.asarray([cells[i]['bounds_xy_m'] for i in indices])
    x0,y0,x1,y1 = bounds.T
    rows,columns = np.asarray([(cells[i]['row'],cells[i]['column']) for i in indices]).T
    x = grid.origin_xy_m[0]+columns*grid.spacing_x_m
    y = grid.origin_xy_m[1]+rows*grid.spacing_y_m
    xy = np.stack((np.column_stack((x,y)),np.column_stack((x0,y0)),np.column_stack((x1,y0)),
        np.column_stack((x1,y1)),np.column_stack((x0,y1))),axis=1)
    points = shapely.points(xy.reshape(-1,2))
    valid = np.ones(len(indices),dtype=bool)
    for body in bodies:
        hits,_ = body.tree.query(points,predicate='intersects')
        counts = np.bincount(hits,minlength=len(points)).reshape(-1,5)
        valid &= (counts>0).all(axis=1)
    missing = np.zeros(len(cells),dtype=bool)
    missing[indices] = ~valid
    return missing


def _preflight_patch(patch, compact, frames, edges, extension, cad_outside, batch_cells):
    import numpy as np
    from shapely.errors import GEOSException
    from .halfspace_contact import RectangularContactGrid
    from .projected_fe_body_arrays import ArrayProjectedFacetBody

    k = patch['tooth_offset']
    grid = patch['grid']
    grid = RectangularContactGrid(**grid) if isinstance(grid, dict) else grid
    if not isinstance(grid, RectangularContactGrid):
        raise ValueError('压力格须为 RectangularContactGrid 或其参数字典')
    original = _grid_mask(patch['requested_mask'], grid.shape, '原请求格')
    extension = np.zeros_like(original) if extension is None else _grid_mask(extension, grid.shape, '候选扩展格')
    cad_outside = np.zeros_like(original) if cad_outside is None else _grid_mask(cad_outside, grid.shape, 'CAD已证外域')
    if np.any(original&extension) or np.any((original|extension)&cad_outside):
        raise ValueError('原请求、候选扩展与已证 CAD 外域须互不重叠')
    if not isinstance(edges, Mapping) or set(edges)-set(MEMBERS):
        raise ValueError('每个物理齿的边界节点对须按两轮成员分别声明')

    reviewed = _cardinal_scope(original|extension) | cad_outside
    dual_complete = np.zeros_like(original)
    positive_overlap = np.zeros_like(original)
    verified_partial = np.zeros_like(original)
    physical_exterior = np.zeros_like(original)
    inconsistent_pieces = np.zeros_like(original)
    missing_complete_samples = np.zeros_like(original)
    common_area = np.full(grid.shape, np.nan)
    projection_error = None
    if reviewed.any():
        dx, dy = grid.spacing_x_m, grid.spacing_y_m
        ox, oy = grid.origin_xy_m
        cells = []
        for j,i in zip(*np.nonzero(reviewed)):
            bounds = [ox+(i-.5)*dx, oy+(j-.5)*dy, ox+(i+.5)*dx, oy+(j+.5)*dy]
            cells.append(dict(tooth_offset=k,row=int(j),column=int(i),bounds_xy_m=bounds))
        try:
            plane = _validated_plane(patch['plane'])
            bodies = [ArrayProjectedFacetBody(_body_at_frames(compact[m][k],frames,m),plane) for m in MEMBERS]
            areas, complete_flags, usable = _common_covered_areas(cells,bodies,batch_cells)
            common_area[reviewed] = areas
            dual_complete[reviewed] = complete_flags
            inconsistent_pieces[reviewed] = ~usable
            missing_complete_samples[reviewed] = _complete_projection_samples(cells,complete_flags,bodies,grid)
            positive_overlap = reviewed & (common_area > 0.)
            provisional = (original|extension) & positive_overlap & ~dual_complete & ~inconsistent_pieces
            if any(edges.values()) and provisional.any():
                # 直接复用生产求解器的开边/邻格证据。这里只将面积和分类送入，
                # 不创建载荷算子或求解压力方程。物理外域始终要求真实单侧零覆盖。
                for cell in cells:
                    j, i = cell['row'],cell['column']
                    cell['allow_partial'] = bool(provisional[j,i])
                statuses = [dict(status='partial' if selected else 'complete',accepted_partial=selected)
                    for selected in provisional[reviewed].tolist()]
                candidate_exterior = reviewed & ~original & (common_area == 0.)
                physical_exterior, unverified = _check_physical_boundaries(
                    cells,{'cell_statuses':statuses},bodies,(provisional,candidate_exterior,edges),
                    candidate_exterior,grid)
                verified_partial = provisional.copy()
                for j,i in unverified:
                    verified_partial[j,i] = False
        except (ArithmeticError, ValueError, GEOSException) as error:
            projection_error = str(error)
            dual_complete[:] = False
            positive_overlap[:] = False
            common_area[:] = np.nan

    # 仅用于诊断、未由原 CAD 请求的完整格不进求解。明确要求尝试扩展的
    # 格若出现完整 FE 覆盖，说明与原 CAD 裁边候选不符，保留待核查。
    extension_conflict = extension & dual_complete
    outside_conflict = cad_outside & positive_overlap
    complete = dual_complete & ~(extension_conflict|outside_conflict|missing_complete_samples)
    unknown = reviewed & ~(complete|verified_partial|physical_exterior)
    required_unknown = unknown & (original|extension|outside_conflict)
    if projection_error is not None:
        required_unknown |= unknown & cad_outside
    ready = not bool(required_unknown.any())
    classification = np.full(grid.shape,'unexamined',dtype='<U17')
    classification[complete] = 'complete'
    classification[verified_partial] = 'verified_partial'
    classification[physical_exterior] = 'physical_exterior'
    classification[unknown] = 'unknown'
    requested = original | verified_partial
    solver_patch = deepcopy(patch)
    solver_patch['requested_mask'] = requested.tolist()
    if verified_partial.any():
        solver_patch.update(partial_boundary_mask=verified_partial.tolist(),
            physical_exterior_mask=physical_exterior.tolist(),
            physical_boundary_edges=deepcopy(dict(edges)))
    blocks = dict(complete_mask=complete, verified_partial_mask=verified_partial, unknown_mask=unknown,
        physical_exterior_mask=physical_exterior, unexamined_mask=~reviewed,
        required_unknown_mask=required_unknown, diagnostic_unknown_mask=unknown&~required_unknown,
        requested_mask_before=original, candidate_extension_mask=extension,
        added_verified_partial_mask=verified_partial&~original, requested_mask_after=requested,
        cad_outside_mask=cad_outside, extension_complete_conflict_mask=extension_conflict,
        cad_outside_conflict_mask=outside_conflict, dual_fe_complete_mask=dual_complete,
        inconsistent_piece_overlap_mask=inconsistent_pieces, missing_complete_sample_mask=missing_complete_samples)
    report = dict(tooth_offset=k,ready_for_solver=ready,classification=classification.tolist(),
        counts={name.removesuffix('_mask'):int(mask.sum()) for name,mask in blocks.items()},
        cell_nominal_projected_area_m2=grid.cell_area_m2,
        common_fe_projected_area_m2=[[float(a) if np.isfinite(a) else None for a in row] for row in common_area],
        projection_error=projection_error, **{name:mask.tolist() for name,mask in blocks.items()})
    return report, solver_patch


def preflight_native_boundary_grid(compact, geometry_template, physical_boundary_edges_by_offset, *,
        extension_masks_by_offset=None, certified_outside_masks_by_offset=None, batch_cells=128, progress=None):
    """返回真实边界逐格分类及可交给原生 FE 接口的压力格模板。

    compact、位姿和各 patch 的 plane/grid/requested_mask 使用原生接口定义。
    边界必须来自 CAD/FE 匹配得到的全局节点对，按物理齿 k、轮成员组织。
    原请求格永不移除；显式扩展只纳入实际正面积、边界证实的裁切格。
    必查未知导致 solver_template 为空。自动邻域的未知保留诊断。
    """
    import numpy as np

    if isinstance(batch_cells,bool) or not isinstance(batch_cells,int) or batch_cells<1:
        raise ValueError('几何扫描批量须为正整数')
    if set(compact)!=set(MEMBERS):
        raise ValueError('须为两轮分别提供真实工作面网格')
    compact = {m:({0:compact[m]} if 'nodes_m' in compact[m] else compact[m]) for m in MEMBERS}
    patches = geometry_template['patches']
    if not isinstance(patches,(list,tuple)) or not patches:
        raise ValueError('预检须提供至少一个物理齿面片区')
    offsets = [p['tooth_offset'] for p in patches]
    if any(isinstance(k,bool) or not isinstance(k,Integral) for k in offsets) or len(set(offsets))!=len(offsets):
        raise ValueError('预检物理齿偏移须为不重复整数')
    frames = geometry_template['frames']
    if not np.allclose(frames.get('translation_m',[0,0,0]),0,rtol=0,atol=1e-16):
        raise ValueError('预检请分别声明两体平移，不能使用整体平移')
    extensions = {} if extension_masks_by_offset is None else extension_masks_by_offset
    outside = {} if certified_outside_masks_by_offset is None else certified_outside_masks_by_offset
    controls = (physical_boundary_edges_by_offset, extensions, outside)
    if any(not isinstance(c,Mapping) or set(c)-set(offsets) for c in controls):
        raise ValueError('边界和候选声明须引用当前相位的明确物理齿偏移')
    reports, values = [], []
    manual_keys = {'partial_boundary_mask','physical_exterior_mask','physical_boundary_edges'}
    for patch in patches:
        k = patch['tooth_offset']
        if manual_keys.intersection(patch):
            raise ValueError('自动预检须以原始模板输入，不能复用旧裁切与外域声明')
        if any(k not in compact[m] or compact[m][k].get('name')!=m for m in MEMBERS):
            raise ValueError('实际工作面缺少所需轮成员或物理齿')
        report, value = _preflight_patch(patch,compact,frames,physical_boundary_edges_by_offset.get(k,{}),
            extensions.get(k),outside.get(k),batch_cells)
        reports.append(report)
        values.append(value)
        if progress is not None:
            progress(dict(stage='native_boundary_grid_preflight',tooth_offset=k,**report['counts']))
    has_request = any(r['counts']['requested_mask_after'] for r in reports)
    ready = bool(has_request and all(r['ready_for_solver'] for r in reports))
    template = deepcopy(geometry_template) if ready else None
    if ready:
        template['patches'] = values
    identity = dict(phase_template=geometry_template, compact=compact, boundary_declarations=physical_boundary_edges_by_offset,
        extension_masks=extensions, certified_outside_masks=outside)
    return dict(schema='bevel_native_FE_boundary_grid_preflight_v1',patches=reports,
        ready_for_solver=ready,solver_template=template,
        requires_partial_boundary_solver=bool(ready and any('partial_boundary_mask' in p for p in values)),
        input_fingerprint=fingerprint(_input_identity(identity)),empty_request=not has_request,
        geometry_only=True,K_assembled=False,W_created=False,pressure_solved=False,torque_equilibrium_checked=False,
        complete_material_domain_certified=False)
