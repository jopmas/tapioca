'''
3D scenarios drawn as a cross-section and a map view (see docs/source/abstractions/svg_scenarios.md, section 5).

The cross-section (layers "lithologies" and "domain", as in a 2D scenario) is the cut at y = 0, the south face of
the block. The Inkscape layer labelled "map" holds the map view: a rectangle labelled "plan", whose bounding box is
the domain in (x, y) (bottom edge y = 0, top edge y = Ly, north up), and shapes labelled as bodies of the
cross-section (weak seeds, basins, ...), which give the footprint of those bodies in (x, y):

    - at each y, the profile of the body in the cross-section is stretched along x onto each interval covered by
      its footprint at that y (a rectangular seed stays rectangular, a lens stays a lens);
    - the description of a shape of the map view may give "depth = 12 km", the depth of the top of the body below
      the surface (the base of the sticky air), and "h = 6 km", its thickness; they replace the ones of the
      cross-section for that shape. Without them, the shape takes the depth and thickness of the cross-section;
    - bodies without footprint are extruded along y; continuous layers (units that reach both sides of the
      cross-section) can not have a footprint;
    - a body that is not in the cross-section (a template drawn outside the domain) needs depth in every shape.

Ly and dy (or Ny) go in the description of the setup shape, with Lx, Lz, dx and dz.

Usage
-----
    tapioca-svg-interfaces scenario_3d.svg -o interfaces.txt --plot numerical_setup.png
or
    from tapioca.inputs.svg import read_setup, layers3d_from_svg, write_interfaces_3d, plot_setup_3d
    setup = read_setup("scenario_3d.svg")
    model = layers3d_from_svg("scenario_3d.svg", setup)
    write_interfaces_3d(model, "interfaces.txt")
'''
import copy
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import Patch
import svgelements as se

from ..checks import SVGInputError
from .reader import (SVG_NS, INKSCAPE_LABEL, SHAPE_TAGS, MAP_LABEL, SAMPLING, layers_from_svg, layer_indices,
                     layer_material, map_elements, parse_thickness, path_contains, shape_to_mplpath, unit_layer,
                     column_runs, stack_from_columns)

__all__ = ["PLAN_LABEL", "MAP_KEYS", "has_map_view", "read_map", "Layers3D", "layers3d_from_svg",
           "write_interfaces_3d", "plot_setup_3d"]

PLAN_LABEL = "plan"  # label of the rectangle of the map view mapped to the domain in (x, y)
MAP_KEYS = ("depth", "h")  # keys of the description of a shape of the map view
# parameters of interfaces.txt, in the order of MandyocBuilder.export_interfaces
INTERFACE_KEYS = ("C", "rho", "H", "A", "n", "Q", "V", "k", "weakening_seed", "cohesion_min", "cohesion_max",
                  "friction_angle_min", "friction_angle_max")


def has_map_view(svg_file):
    '''True if the SVG has a layer labelled "map" (a 3D scenario).'''
    return bool(map_elements(ET.parse(svg_file).getroot()))


def _parse_map_description(text, where):
    '''depth and h [m] of the description of a shape of the map view (None when not given).'''
    values = dict(depth=None, h=None)
    for line in (text or "").splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        if "=" not in line:
            raise SVGInputError(f"{where}: unexpected line '{line}' in the description. The material of a body comes "
                                f"from the cross-section; the map view only accepts {' and '.join(MAP_KEYS)}.")
        key, value = (s.strip() for s in line.split("=", 1))
        if key not in MAP_KEYS:
            raise SVGInputError(f"{where}: unknown key '{key}'. The material of a body comes from the cross-section; "
                                f"the map view only accepts {' and '.join(MAP_KEYS)}.")
        values[key] = parse_thickness(value, where, key)
    return values


def read_map(svg_file, Lx, Ly):
    '''
    Read the map view of a 3D scenario.
    Return a list of footprints, one per shape of the map view (document order), as dicts with label, id,
    path (matplotlib Path in model coordinates, x and y in m), depth and h (m, or None).
    '''
    root = ET.parse(svg_file).getroot()
    in_map = map_elements(root)
    if not in_map:
        raise SVGInputError(f"The SVG has no layer labelled '{MAP_LABEL}'.")

    def label_of(el):
        return el.get(INKSCAPE_LABEL) or el.get("id")

    shapes = [el for el in root.iter() if el in in_map and el.tag.replace(SVG_NS, "") in SHAPE_TAGS]
    plans = [el for el in shapes if label_of(el) == PLAN_LABEL]
    if len(plans) != 1:
        raise SVGInputError(f"The layer '{MAP_LABEL}' must have one shape labelled '{PLAN_LABEL}' (the domain in map "
                            f"view); found {len(plans)}.")
    meta = {}
    for el in shapes:
        if el is plans[0]:
            continue
        if el.get("id") is None:
            raise SVGInputError(f"Shape '{label_of(el)}' of the map view has no id. Save the file with Inkscape.")
        desc = el.find(SVG_NS + "desc")
        where = f"Shape '{label_of(el)}' of the map view (id={el.get('id')})"
        meta[el.get("id")] = dict(label=label_of(el), id=el.get("id"),
                                  **_parse_map_description(desc.text if desc is not None else "", where))

    svg = se.SVG.parse(svg_file, reify=True)
    plan = svg.get_element_by_id(plans[0].get("id"))
    x0, y0, x1, y1 = plan.bbox(with_stroke=False)
    footprints = []
    for el in svg.elements():
        if not isinstance(el, se.Shape) or el.id not in meta:
            continue
        if el.values.get("display") == "none" or el.values.get("visibility") == "hidden":
            continue
        mpath = shape_to_mplpath(el)
        if mpath is None:
            continue
        verts = mpath.vertices.copy()
        verts[:, 0] = (verts[:, 0] - x0) / (x1 - x0) * Lx
        verts[:, 1] = (y1 - verts[:, 1]) / (y1 - y0) * Ly  # the SVG y axis grows downwards; y = 0 at the bottom
        fill_rule = str(el.values.get("fill-rule", "nonzero")).strip().lower()
        footprints.append(dict(meta[el.id], path=MplPath(verts, mpath.codes), fill_rule=fill_rule))
    return footprints


class Layers3D:
    '''
    Stack of layers of a 3D scenario (output of layers3d_from_svg).

    Attributes
    ----------
    layers : list of MandyocLayer
        Layers from bottom to top; layer.interface is the depth of its base [m, positive downwards], an array
        (Ny, Nx).
    x, y : ndarray
        Coordinates of the nodes [m].
    Lx, Ly, Lz : float
        Domain [m].
    section : list of MandyocLayer
        Layers of the cross-section (2D, the cut at y = 0 as drawn).
    footprints : list of dict
        Footprints of the map view (read_map).
    '''

    def __init__(self, layers, x, y, Lx, Ly, Lz, section, footprints):
        self.layers, self.x, self.y = layers, x, y
        self.Lx, self.Ly, self.Lz = Lx, Ly, Lz
        self.section, self.footprints = section, footprints

    @property
    def Nx(self):
        return len(self.x)

    @property
    def Ny(self):
        return len(self.y)

    def top(self, i):
        '''Depth of the top of layer i [m], (Ny, Nx).'''
        return self.layers[i + 1].interface if i < len(self.layers) - 1 else np.zeros((self.Ny, self.Nx))

    def units_at(self, iy, zdepth):
        '''Label of the unit at each (depth, x) of the row iy (depths in m, positive downwards).'''
        base = np.array([layer.interface[iy] for layer in self.layers])  # (n, Nx)
        slot = (zdepth[:, None, None] < base[None, 1:, :]).sum(axis=1)
        labels = np.array([layer.layer_label for layer in self.layers])
        return labels[slot]


def _profile(section, label):
    '''
    Vertical profile of a body in the cross-section: x of its columns [m-index] and the depths of its top and base
    in them, or None if the body is not in the cross-section.
    '''
    idx = layer_indices(section, label)
    if not idx:
        return None
    Nx = len(section[0].interface)
    top = np.full(Nx, np.inf)
    base = np.full(Nx, -np.inf)
    for i in idx:
        t = section[i + 1].interface if i < len(section) - 1 else np.zeros(Nx)
        b = section[i].interface
        present = b - t > 0
        top[present] = np.minimum(top[present], t[present])
        base[present] = np.maximum(base[present], b[present])
    cols = np.nonzero(np.isfinite(top))[0]
    if not cols.size:
        return None
    return cols, top[cols], base[cols]


def layers3d_from_svg(svg_file, setup, sampling=None, min_thickness=None, verbose=True):
    '''
    Read a 3D scenario (cross-section and map view) and return its stack of layers (Layers3D) with interfaces
    z(x, y). setup is the output of read_setup, with Lx, Ly, Lz, Nx and Ny.

    Steps:
      1. the cross-section is read as a 2D scenario (layers_from_svg), with the thickness scaling of h;
      2. it is read again without the bodies that have a footprint: the background, extruded along y;
      3. in each row y, the profile of each body (from step 1, or a box for a body that is not in the
         cross-section) is painted on the background, stretched onto the intervals of its footprint, at the
         depth and thickness of the description of the shape when given;
      4. the runs of units of all the columns of all the rows give a single stack (stack_from_columns).
    '''
    for key in ("Lx", "Ly", "Lz", "Nx", "Ny"):
        if setup.get(key) is None:
            raise SVGInputError(f"Setup shape: a 3D scenario needs {key} (Ly and dy, or Ny, with Lx, Lz, dx and dz).")
    Lx, Ly, Lz, Nx, Ny = setup["Lx"], setup["Ly"], setup["Lz"], setup["Nx"], setup["Ny"]
    sampling = sampling or setup.get("sampling", SAMPLING)
    x = np.linspace(0, Lx, Nx)
    y = np.linspace(0, Ly, Ny)

    footprints = read_map(svg_file, Lx, Ly)
    section = layers_from_svg(svg_file, Lx, Lz, Nx, dz=sampling, setup_id=setup["id"], min_thickness=min_thickness,
                              verbose=verbose)
    labels_section = [layer.layer_label for layer in section]
    placed = list(dict.fromkeys(fp["label"] for fp in footprints))  # bodies with a footprint, in document order

    # continuous layers can not have a footprint
    for label in placed:
        for i in layer_indices(section, label):
            t = section[i + 1].interface if i < len(section) - 1 else np.zeros(Nx)
            thick = section[i].interface - t > 0
            if thick[0] and thick[-1]:
                raise SVGInputError(f"Unit '{label}' reaches both sides of the cross-section (a continuous layer), so "
                                    f"it can not have a footprint in the map view. Only bodies (seeds, basins, ...) "
                                    f"can be placed in the map view.")

    # material of every unit: the cross-section, or the templates drawn outside the domain
    background = layers_from_svg(svg_file, Lx, Lz, Nx, dz=sampling, setup_id=setup["id"],
                                 min_thickness=min_thickness, verbose=False, exclude=placed)
    unit_of = {layer.layer_label: layer for layer in section + background}
    for label in placed:
        if label not in unit_of:
            layer = unit_layer(svg_file, label, Nx)
            if layer is None:
                raise SVGInputError(f"Shape '{label}' of the map view: no unit with this label in the SVG (a body of "
                                    f"the cross-section, or a template drawn outside the domain).")
            unit_of[label] = layer
    names = list(unit_of)
    index = {name: k for k, name in enumerate(names)}

    # surface: base of the sticky air (top layer of the stack, if it is air), else the top of the domain
    top_layer = background[-1]
    surface = top_layer.interface.copy() if top_layer.rheology_name == "air" else np.zeros(Nx)

    # profiles of the placed bodies and check of the agreement with the map view at y = 0
    profiles = {label: _profile(section, label) for label in placed}
    for fp in footprints:
        prof = profiles[fp["label"]]
        if prof is None:
            if fp["depth"] is None:
                raise SVGInputError(f"Shape '{fp['label']}' of the map view (id={fp['id']}): the body is not in the "
                                    f"cross-section, so give its depth in the description (e.g. depth = 20 km).")
            if fp["h"] is None and unit_of[fp["label"]].reference_thickness is None:
                raise SVGInputError(f"Shape '{fp['label']}' of the map view (id={fp['id']}): the body is not in the "
                                    f"cross-section, so give its thickness h in the description.")

    # sample grid of the background (depth, x), as in the drawing
    Nzs = int(round(Lz / sampling))
    dz = Lz / Nzs
    zdepth = (np.arange(Nzs) + 0.5) * dz
    bg_base = np.array([layer.interface for layer in background])
    bg_units = np.array([index[layer.layer_label] for layer in background])
    bg_grid = bg_units[(zdepth[:, None, None] < bg_base[None, 1:, :]).sum(axis=1)]

    # footprints rasterized on the nodes of the map view
    # nodes on the edge of a footprint: each node is tested a little inside its cell (towards +x and +y, or -x and -y
    # at the far sides of the domain), so a footprint from x1 to x2 takes the nodes in [x1, x2) and one that reaches
    # a side of the domain takes the nodes on that side
    XX, YY = np.meshgrid(x, y)
    ex, ey = 1.0e-6 * (x[1] - x[0]), 1.0e-6 * (y[1] - y[0])
    pts = np.column_stack([np.where(XX.ravel() >= Lx, XX.ravel() - ex, XX.ravel() + ex),
                           np.where(YY.ravel() >= Ly, YY.ravel() - ey, YY.ravel() + ey)])
    for fp in footprints:
        fp["mask"] = path_contains(fp["path"], pts, fp["fill_rule"]).reshape(Ny, Nx)

    warned = set()
    for fp in footprints:
        prof = profiles[fp["label"]]
        if prof is None or not fp["mask"][0].any():
            continue
        cols = prof[0]
        if not (fp["mask"][0, cols]).any() and fp["label"] not in warned:
            print(f"Warning: body '{fp['label']}' of the cross-section (x = {x[cols[0]] / 1e3:.0f}-"
                  f"{x[cols[-1]] / 1e3:.0f} km) is not inside its footprint in the map view at y = 0; the map view "
                  f"wins.")
            warned.add(fp["label"])

    def paint(grid, fp, i0, i1):
        '''Paint the body of the footprint fp on the columns i0..i1 of a row.'''
        prof = profiles[fp["label"]]
        unit = index[fp["label"]]
        cols = np.arange(i0, i1 + 1)
        if prof is None:  # template: a box
            h = fp["h"] if fp["h"] is not None else unit_of[fp["label"]].reference_thickness
            top = surface[cols] + fp["depth"]
            base = top + h
        else:
            pcols, ptop, pbase = prof
            s = (x[cols] - x[i0]) / (x[i1] - x[i0]) if i1 > i0 else np.full(len(cols), 0.5)
            k = np.clip(np.round(s * (len(pcols) - 1)).astype(int), 0, len(pcols) - 1)
            top, base = ptop[k], pbase[k]
            ref = ptop.min()
            factor = fp["h"] / (pbase - ptop).max() if fp["h"] is not None else 1.0
            new_ref = surface[cols] + fp["depth"] if fp["depth"] is not None else ref
            top = new_ref + (top - ref) * factor
            base = new_ref + (base - ref) * factor
        inside = (zdepth[:, None] >= top[None, :]) & (zdepth[:, None] < base[None, :])
        sub = grid[:, cols]
        sub[inside] = unit
        grid[:, cols] = sub

    columns = []
    for iy in range(Ny):
        grid = bg_grid.copy()
        for fp in footprints:
            row = fp["mask"][iy]
            if not row.any():
                continue
            edges = np.diff(np.r_[0, row.astype(int), 0])
            for i0, i1 in zip(np.nonzero(edges == 1)[0], np.nonzero(edges == -1)[0] - 1):
                paint(grid, fp, i0, i1)
        columns.extend(column_runs(grid, dz, Lz))

    stack, unique, base = stack_from_columns(columns, Lz, row=Nx)
    base = np.round(base, 6).reshape(len(stack), Ny, Nx)

    layers = []
    for k, unit in enumerate(stack):
        layer = copy.copy(unit_of[names[unit]])
        layer.interface = base[k].copy()
        layer.base_depth = base[k].max()
        layers.append(layer)

    if verbose:
        print(f"3D domain: Lx = {Lx / 1e3:g} km, Ly = {Ly / 1e3:g} km, Lz = {Lz / 1e3:g} km, Nx = {Nx}, Ny = {Ny}")
        for fp in footprints:
            extra = ", ".join(f"{k} = {fp[k] / 1e3:g} km" for k in MAP_KEYS if fp[k] is not None)
            print(f"Footprint of '{fp['label']}' (id={fp['id']}): {fp['mask'].sum()} nodes"
                  + (f", {extra}" if extra else ", depth and thickness of the cross-section"))
        print(f"Distinct column patterns: {len(unique)}")
        print("Layers (bottom to top):")
        for k, layer in enumerate(layers):
            print(f"  {k:2d}  {layer.layer_label:25s} {layer.rheology_name:12s}")
        print(f"n_interfaces = {len(layers) - 1}   # put this in param.txt, with dimensions = 3, ny = {Ny}, "
              f"ly = {Ly:g}")
    return Layers3D(layers, x, y, Lx, Ly, Lz, section, footprints)


def write_interfaces_3d(model, fname="interfaces.txt", seed_label="weak_seed"):
    '''
    Write the interfaces.txt of a 3D scenario of Mandyoc: the 13 parameters of the layers (bottom to top), then one
    line per node (x varies fastest, then y: node j * Nx + i) with z [m, negative downwards] of the top of each layer
    but the top one (the sticky air), as Mandyoc reads it with dimensions = 3.
    '''
    layers = model.layers
    params = [layer_material(layer, seed_label) for layer in layers]
    keys = list(INTERFACE_KEYS)
    texts = {k: [str(p[k]) for p in params] for k in keys}
    width = max(len(t) for v in texts.values() for t in v) + 3
    z = np.array([-layers[i + 1].interface.reshape(-1) for i in range(len(layers) - 1)]).T
    with open(fname, "w") as f:
        for k in keys:
            f.write(k.ljust(21) + "".join(t.ljust(width) for t in texts[k]) + "\n")
        np.savetxt(f, z, fmt="%.1f")
    return fname


def plot_setup_3d(model, fname="numerical_setup.png", sections=None, dz=500.0):
    '''
    Numerical setup of a 3D scenario:
      (a) map view: the footprints of the bodies, in the colour of the body, with the depth of their top below the
          surface, and dashed lines at the cross-sections below;
      (b) the cross-section at y = 0 (the one drawn in the SVG) and the cross-sections at the other y of `sections`
          [m] (default: 0, Ly / 2 and Ly), drawn from the units of each point (sampled every dz [m]).
    '''
    from matplotlib.colors import ListedColormap
    Lx, Ly, Lz = model.Lx, model.Ly, model.Lz
    x, y = model.x / 1e3, model.y / 1e3
    if sections is None:
        sections = [0.0, Ly / 2, Ly]
    iys = [int(np.argmin(np.abs(model.y - ys))) for ys in sections]
    labels = list(dict.fromkeys(layer.layer_label for layer in model.layers))
    color = {layer.layer_label: layer.color for layer in model.layers}
    title = {layer.layer_label: layer.title for layer in model.layers}
    cmap = ListedColormap([color[label] for label in labels])
    surf = model.layers[-1].interface if model.layers[-1].rheology_name == "air" else np.zeros((model.Ny, model.Nx))

    n = len(iys)
    fig = plt.figure(figsize=(12, 3.2 + 2.2 * n))
    gs = fig.add_gridspec(1 + n, 1, height_ratios=[max(Ly / Lx, 0.25) * 4.5] + [1.6] * n, hspace=0.5)

    # map view
    ax = fig.add_subplot(gs[0])
    ax.set_facecolor("#f4f4f4")
    for fp in model.footprints:
        v = fp["path"].vertices / 1e3
        ax.fill(v[:, 0], v[:, 1], color=color[fp["label"]], ec="k", lw=0.6)
        idx = layer_indices(model.layers, fp["label"])
        tops = [np.where(model.layers[k].interface - model.top(k) > 0, model.top(k), np.nan) for k in idx]
        depth = np.nanmin(np.where(fp["mask"], np.fmin.reduce(tops) - surf, np.nan)) if fp["mask"].any() else np.nan
        cx, cy = v[:, 0].max(), v[:, 1].mean()
        source = "map" if fp["depth"] is not None else "cross-section"
        ax.annotate(f" {title[fp['label']]}: top at {depth / 1e3:g} km\n (depth of the {source})", (cx, cy),
                    fontsize=8, va="center", ha="left")
    for k, iy in enumerate(iys):
        ax.axhline(y[iy], color="tab:blue", ls="--", lw=1)
        ax.annotate(f"({chr(98 + k)})", (Lx / 1e3, y[iy]), xytext=(4, 0), textcoords="offset points",
                    color="tab:blue", va="center", fontsize=10, annotation_clip=False)
    ax.set_xlim(0, Lx / 1e3)
    ax.set_ylim(0, Ly / 1e3)
    ax.set_xlabel("x [km]")
    ax.set_ylabel("y [km]")
    ax.set_title("(a) Map view: footprints of the bodies (dashed lines: the cross-sections below)", loc="left",
                 fontsize=10)

    # cross-sections, from the unit of each point
    zdepth = np.arange(dz / 2, Lz, dz)
    for k, iy in enumerate(iys):
        axs = fig.add_subplot(gs[1 + k])
        units = model.units_at(iy, zdepth)
        code = np.vectorize(labels.index)(units)
        axs.imshow(code, cmap=cmap, vmin=-0.5, vmax=len(labels) - 0.5, aspect="auto", interpolation="nearest",
                   extent=(-0.5 * (x[1] - x[0]), x[-1] + 0.5 * (x[1] - x[0]), -Lz / 1e3, 0))
        axs.set_xlim(0, Lx / 1e3)
        axs.set_ylabel("z [km]")
        note = " (the cross-section drawn in the SVG)" if iy == 0 else ""
        axs.set_title(f"({chr(98 + k)}) y = {y[iy]:g} km{note}", loc="left", fontsize=10)
        if k == n - 1:
            axs.set_xlabel("x [km]")

    handles = [Patch(facecolor=color[label], edgecolor="k", label=title[label]) for label in labels[::-1]]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=9,
               bbox_to_anchor=(0.5, 0.0))
    fig.subplots_adjust(bottom=0.08, top=0.96, left=0.08, right=0.97)
    fig.savefig(fname, dpi=200)
    plt.close(fig)
    return fname
