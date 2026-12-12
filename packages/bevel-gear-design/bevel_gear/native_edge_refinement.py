"""新写局部网格修补，在已核验的四面体网格上二分一条外表边。"""
from __future__ import annotations

import math
from numbers import Integral, Real

from .elasticity import TetraMesh


def _edge_rows(connectivity, edge):
    """分块查找共享同一条原节点边的单元，不展开整轮的边表。"""
    import numpy as np

    first, second = edge
    matches = []
    for start in range(0, len(connectivity), 65536):
        block = connectivity[start:start+65536]
        mask = np.any(block == first, axis=1) & np.any(block == second, axis=1)
        matches.extend(start+np.flatnonzero(mask))
    return np.asarray(matches, dtype=np.intp)


def _edge_star(tetrahedra, boundary, edge):
    """共享边的对边组成一条连通链，链端与两张外表面逐一对应。"""
    from collections import defaultdict

    neighbors = defaultdict(set)
    for tetrahedron in tetrahedra:
        opposite = [int(node) for node in tetrahedron if node not in edge]
        if len(set(tetrahedron)) != 4:
            raise ValueError('共享边的原四面体有重复节点')
        first, second = opposite
        if second in neighbors[first]:
            raise ValueError('共享边的原四面体重复')
        neighbors[first].add(second)
        neighbors[second].add(first)
    ends = {node for node, adjacent in neighbors.items() if len(adjacent) == 1}
    boundary_ends = {int(node) for face in boundary for node in face if node not in edge}
    if (len(boundary) != 2 or len(ends) != 2 or boundary_ends != ends
            or any(len(set(face)) != 3 for face in boundary)
            or any(len(adjacent) > 2 for adjacent in neighbors.values())):
        raise ValueError('共享边星形邻域与两张真实外表三角面不一致')
    remaining = [next(iter(ends))]
    visited = set()
    while remaining:
        node = remaining.pop()
        if node not in visited:
            visited.add(node)
            remaining.extend(neighbors[node]-visited)
    if len(visited) != len(neighbors):
        raise ValueError('共享边的对边链不连通')


def _split_rows(rows, edge, new_node_id):
    """按原单元节点顺序替换一个端点，保留两份子单元的原方向。"""
    import numpy as np

    dtype = rows.dtype if new_node_id <= np.iinfo(rows.dtype).max else np.intp
    first, second = rows.astype(dtype, copy=True), rows.astype(dtype, copy=True)
    first[rows == edge[1]] = new_node_id
    second[rows == edge[0]] = new_node_id
    return first, second


def _replaced_rows(rows, indices, children):
    import numpy as np

    first, second = children
    result = np.empty((len(rows)+len(indices), rows.shape[1]), dtype=first.dtype)
    result[:len(rows)] = rows
    result[indices] = first
    result[len(rows):] = second
    return result


def _oriented_volume6(points):
    import numpy as np

    axes = points[:, 1:]-points[:, :1]
    volume6 = np.einsum('ij,ij->i', np.cross(axes[:, 0], axes[:, 1]), axes[:, 2])
    scale = np.linalg.norm(axes, axis=2).max(axis=1)
    minimum = 64*np.finfo(float).eps*scale**3
    if np.any(~np.isfinite(volume6) | (np.abs(volume6) <= minimum)):
        raise ValueError('原四面体或二分子单元的有向体积退化')
    return volume6


def _triangle_normals(points):
    import numpy as np

    axes = points[:, 1:]-points[:, :1]
    return np.cross(axes[:, 0], axes[:, 1])


def _child_points(nodes, child, new_node_id, point, original_id):
    import numpy as np

    is_new = child == new_node_id
    coordinates = nodes[np.where(is_new, original_id, child)]
    coordinates[is_new] = point
    return coordinates


def bisect_native_boundary_edge(mesh, edge_node_ids, cad_point_m, *, maximum_offset_m):
    """用位于同一 CAD 裁边内部的新节点替换一条已核验的原外表边。

    输入为 TetraMesh、两个从零开始的全局节点号、轮体材料系中的 CAD
    中间点及允许的最大离弦距离 m。调用者须先完成整轮边界核验、确认
    CAD 裁边身份和点在匹配参数区间内，并为局部网格变形提供距离限值。
    原节点号保留，新节点追加。两个子单元分别原址替换和追加，外表
    子三角继承原面标签。返回新网格及更新工作面缓存所需的局部映射。
    核验覆盖共享边邻域的拓扑、有向体积和相对面法向；全域相交、朝外
    法向及接触覆盖另行审核。输出使用 NumPy 数组，适合连续多次修补。
    """
    import numpy as np

    if not isinstance(mesh, TetraMesh):
        raise TypeError('局部二分需要原 TetraMesh 网格')
    if (isinstance(maximum_offset_m, bool) or not isinstance(maximum_offset_m, Real)
            or not math.isfinite(maximum_offset_m) or maximum_offset_m < 0.):
        raise ValueError('最大离弦距离须为非负有限长度，单位 m')
    try:
        ids = tuple(edge_node_ids)
    except TypeError as error:
        raise ValueError('须提供两个不同的整数全局节点号') from error
    if (len(ids) != 2 or any(isinstance(node, bool) or not isinstance(node, Integral)
            for node in ids)):
        raise ValueError('须提供两个不同的整数全局节点号')
    edge = tuple(sorted(int(node) for node in ids))
    nodes = np.asarray(mesh.nodes_m, dtype=float)
    tetrahedra = np.asarray(mesh.tetrahedra)
    boundary = np.asarray(mesh.boundary_triangles)
    tags = np.asarray(mesh.boundary_tags)
    point = np.asarray(cad_point_m, dtype=float)
    if nodes.ndim != 2 or nodes.shape[1] != 3 or not 0 <= edge[0] < edge[1] < len(nodes):
        raise ValueError('原节点坐标或全局边节点号无效')
    if (tetrahedra.ndim != 2 or tetrahedra.shape[1] != 4 or tetrahedra.dtype.kind not in 'iu'
            or boundary.ndim != 2 or boundary.shape[1] != 3 or boundary.dtype.kind not in 'iu'
            or tags.shape != (len(boundary),) or tags.dtype.kind not in 'iu'):
        raise ValueError('原四面体、外表三角面或逐面整数标签布局无效')
    if point.shape != (3,) or not np.isfinite(point).all():
        raise ValueError('新 CAD 节点须为有限三维坐标，单位 m')
    start, end = nodes[list(edge)]
    chord = end-start
    length = np.linalg.norm(chord)
    if not 0. < length < math.inf:
        raise ValueError('原 FE 弦段长度退化')
    axis = chord/length
    projection = float((point-start)@axis)
    if not 0. < projection < length:
        raise ValueError('新 CAD 节点在原 FE 弦轴上的投影须落于端点之间')
    offset = float(np.linalg.norm((point-start)-projection*axis))
    if offset > maximum_offset_m:
        raise ValueError('新 CAD 节点超出显式离弦距离')

    tet_ids = _edge_rows(tetrahedra, edge)
    face_ids = _edge_rows(boundary, edge)
    star, faces = tetrahedra[tet_ids], boundary[face_ids]
    _edge_star(star, faces, edge)
    if any(np.any((rows < 0) | (rows >= len(nodes))) for rows in (star, faces)):
        raise ValueError('共享边邻域引用了不存在的原网格节点')
    new_node_id = len(nodes)
    tet_children = _split_rows(star, edge, new_node_id)
    face_children = _split_rows(faces, edge, new_node_id)
    original_volumes = _oriented_volume6(nodes[star])
    minimum_ratio = math.inf
    for child in tet_children:
        # 只为共享边邻域创建子单元几何，校验通过后才复制整轮连接数组。
        coordinates = _child_points(nodes, child, new_node_id, point, edge[0])
        volumes = _oriented_volume6(coordinates)
        if np.any(np.sign(volumes) != np.sign(original_volumes)):
            raise ValueError('新 CAD 节点使相邻四面体子单元反向')
        minimum_ratio = min(minimum_ratio, float(np.min(volumes/original_volumes)))
    original_normals = _triangle_normals(nodes[faces])
    for child in face_children:
        coordinates = _child_points(nodes, child, new_node_id, point, edge[0])
        projected = np.einsum('ij,ij->i', _triangle_normals(coordinates), original_normals)
        roundoff = 64*np.finfo(float).eps*np.einsum('ij,ij->i', original_normals, original_normals)
        if np.any(~np.isfinite(projected) | (projected <= roundoff)):
            raise ValueError('新 CAD 节点使外表子三角形退化或相对原面反向')

    result_nodes = np.vstack((nodes, point))
    result_tets = _replaced_rows(tetrahedra, tet_ids, tet_children)
    result_faces = _replaced_rows(boundary, face_ids, face_children)
    result_tags = np.concatenate((tags, tags[face_ids]))
    receipt = dict(edge_node_ids=list(edge), new_node_id=new_node_id,
        new_node_m=point.tolist(), offset_m=offset, maximum_offset_m=float(maximum_offset_m),
        minimum_child_to_parent_volume_ratio=minimum_ratio,
        replaced_tetrahedron_count=len(tet_ids), replaced_boundary_faces=[
            dict(original_boundary_index=int(face_ids[i]),
                child_boundary_indices=[int(face_ids[i]), len(boundary)+i],
                original_triangle_node_ids=face.tolist(),
                child_triangle_node_ids=[child[i].tolist() for child in face_children],
                boundary_tag=int(tags[face_ids[i]])) for i, face in enumerate(faces)])
    metadata = dict(mesh.metadata, mesh_modified_by_local_edge_bisection=True)
    result = TetraMesh(result_nodes, result_tets, result_faces, result_tags, metadata)
    return result, receipt
