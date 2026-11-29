'''
Refined meshes of mandyocjll (mesh_from_ascii = True) for the SVG scenarios.

The mesh of mandyocjll stays structured: a zone refined in x refines the whole column of elements, and a zone
refined in z the whole row (refine_x and refine_z in the setup shape, not drawn, so that they are not taken as a
box). The scenario is built by SVGScenario on a uniform grid with the finest spacing, and the files written are
then interpolated on the nodes of the refined mesh (regrid_inputs). The nodes are those of tools/refined_mesh.py
of mandyocjll: the spacing of each zone inside it, the coarse spacing of the domain outside, growing by `ratio`
from one element to the next in between.
'''
import os
import re

import numpy as np

__all__ = ['refined_nodes', 'regrid_inputs', 'REFINE_RATIO']

REFINE_RATIO:float = 1.1
'''float: Growth of the spacing from one element to the next between a refined zone and the coarse spacing.'''


def refined_nodes(a, b, h_coarse, zones, ratio=REFINE_RATIO):
    '''
    Nodes from a to b [m]: spacing h inside each zone (z1, z2, h), growing by ratio per element away from it, up to
    h_coarse. The number of elements is the integral of 1/spacing, rounded (as tools/refined_mesh.py of mandyocjll).
    '''
    def spacing(x):
        out = np.full_like(x, h_coarse, dtype=float)
        for z1, z2, h in zones:
            out = np.minimum(out, h + (ratio - 1) * np.maximum(np.maximum(z1 - x, x - z2), 0.0))
        return out
    xs = np.linspace(a, b, 400_001)
    F = np.concatenate([[0.0], np.cumsum(0.5 * (1 / spacing(xs[1:]) + 1 / spacing(xs[:-1])) * np.diff(xs))])
    n = max(int(round(F[-1])), 1)
    out = np.interp(np.linspace(0, F[-1], n + 1), F, xs)
    out[0], out[-1] = a, b
    return out


def _set_param(text, key, value):
    pattern = rf"(?m)^(\s*{key}\s*=\s*)[^#\n]*"
    return re.sub(pattern, rf"\g<1>{value} ", text) if re.search(pattern, text) else text.rstrip('\n') + f"\n{key} = {value}\n"


def regrid_inputs(output_dir, x_build, z_build, x_nodes, z_nodes):
    '''
    Interpolates the input files of output_dir, written on the uniform grid (x_build from 0 to Lx, z_build from -Lz
    to 0, ascending), on the refined nodes (x_nodes, z_nodes, same convention): interfaces.txt (the depth of each
    interface at each node in x), input_temperature_0.txt, input_velocity_0.txt and bcv_0.txt (x first, then z from
    the bottom). Writes x_nodes.txt and z_nodes.txt and sets nx, nz and mesh_from_ascii in param.txt.
    Returns the names of the files written.
    '''
    path = lambda f: os.path.join(output_dir, f)
    nx, nz = len(x_build), len(z_build)

    def regrid(field):                   # [nz, nx] -> [len(z_nodes), len(x_nodes)], bilinear
        rows = np.array([np.interp(x_nodes, x_build, field[k]) for k in range(nz)])
        return np.array([np.interp(z_nodes, z_build, rows[:, i]) for i in range(len(x_nodes))]).T

    lines = open(path('interfaces.txt')).read().splitlines()
    numeric = lambda l: bool(l.split()) and re.match(r"^[-+\d.]", l.split()[0]) is not None
    head = [l for l in lines if l.split() and not numeric(l)]
    depths = np.array([[float(v) for v in l.split()] for l in lines if numeric(l)])
    if(depths.shape[0] != nx):
        raise ValueError(f"interfaces.txt has {depths.shape[0]} rows for {nx} nodes in x")
    new = np.column_stack([np.interp(x_nodes, x_build, depths[:, q]) for q in range(depths.shape[1])])
    with open(path('interfaces.txt'), 'w') as f:
        f.write("\n".join(head) + "\n" + "\n".join(" ".join(f"{v:.1f}" for v in r) for r in new) + "\n")
    for name, dof, header in (('input_temperature_0.txt', 1, "T1\nT2\nT3\nT4"), ('input_velocity_0.txt', 2, "v1\nv2\nv3\nv4"),
                              ('bcv_0.txt', 2, "v1\nv2\nv3\nv4")):
        if(not os.path.exists(path(name))):
            continue
        a = np.loadtxt(path(name)).reshape(nz, nx, dof)
        out = np.stack([regrid(a[..., c]) for c in range(dof)], axis=-1)
        np.savetxt(path(name), out.ravel(), header=header, fmt='%.10g' if name == 'bcv_0.txt' else '%.18e')
    np.savetxt(path('x_nodes.txt'), x_nodes, fmt='%.6f')
    np.savetxt(path('z_nodes.txt'), z_nodes, fmt='%.6f')
    text = open(path('param.txt')).read()
    text = _set_param(_set_param(_set_param(text, 'nx', len(x_nodes)), 'nz', len(z_nodes)), 'mesh_from_ascii', 'True')
    open(path('param.txt'), 'w').write(text)
    return ['x_nodes.txt', 'z_nodes.txt']
