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
    - it may also give "dT = 200 oC", an excess of the initial temperature in the body (e.g. a mantle plume), uniform
      or, with "dT_profile = gaussian", dT * exp(-(r / (R / 2.35))^2), with r the distance to the centre of the
      footprint and R its radius (radius of the circle of the same area);
    - "shape = ellipsoid" (a body drawn outside the domain, a template) makes the body an ellipsoid instead of a box:
      its horizontal semi-axes are those of the bounding box of the footprint (a circle or an ellipse aligned with x
      and y), the vertical one is h / 2, and its centre is h / 2 below its top (depth); with dT_profile = gaussian
      the excess of temperature is an ellipsoidal Gaussian, dT * exp(-(2.35 rho)^2), rho = 1 on the ellipsoid;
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
import contextlib
import copy
import io
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import Patch
import svgelements as se

from ..checks import SVGInputError
from .reader import read_setup
from .reader import (SVG_NS, INKSCAPE_LABEL, SHAPE_TAGS, MAP_LABEL, SAMPLING, FULL_WIDTH_TOL, layers_from_svg,
                     layer_indices,
                     layer_material, map_elements, parse_thickness, parse_quantity, path_contains, shape_to_mplpath,
                     unit_layer, layers_to_builder, asthenosphere_indices,
                     column_runs, stack_from_columns)

__all__ = ["PLAN_LABEL", "MAP_KEYS", "THERMAL_KEYS", "has_map_view", "read_map", "Layers3D", "layers3d_from_svg",
           "write_interfaces_3d", "plot_setup_3d", "plot_map_view", "write_scenario_3d"]

PLAN_LABEL = "plan"  # label of the rectangle of the map view mapped to the domain in (x, y)
FRAME_2D = 0.88  # width of the domain in the image of the numerical setup of a cross-section (fraction of its width)
MAP_KEYS = ("depth", "h")  # keys of the description of a shape of the map view: lengths
SHAPE_KEYS = ("shape",)  # box (default) or ellipsoid
SHAPES = ("box", "ellipsoid")
THERMAL_KEYS = ("dT", "dT_profile")  # and the excess of initial temperature of the body
DT_PROFILES = ("uniform", "gaussian")
# parameters of interfaces.txt, in the order of MandyocBuilder.export_interfaces
INTERFACE_KEYS = ("C", "rho", "H", "A", "n", "Q", "V", "k", "weakening_seed", "cohesion_min", "cohesion_max",
                  "friction_angle_min", "friction_angle_max")


def has_map_view(svg_file):
    '''True if the SVG has a layer labelled "map" (a 3D scenario).'''
    return bool(map_elements(ET.parse(svg_file).getroot()))


def _parse_map_description(text, where):
    '''
    depth and h [m], shape, dT [oC] and dT_profile of the description of a shape of the map view (None when not
    given; shape is box and dT_profile is uniform by default).
    '''
    values = dict(depth=None, h=None, shape="box", dT=None, dT_profile="uniform")
    keys = MAP_KEYS + SHAPE_KEYS + THERMAL_KEYS
    for line in (text or "").splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        if "=" not in line:
            raise SVGInputError(f"{where}: unexpected line '{line}' in the description. The material of a body comes "
                                f"from the cross-section; the map view only accepts {', '.join(keys)}.")
        key, value = (s.strip() for s in line.split("=", 1))
        if key not in keys:
            raise SVGInputError(f"{where}: unknown key '{key}'. The material of a body comes from the cross-section; "
                                f"the map view only accepts {', '.join(keys)}.")
        if key == "dT":
            values[key] = parse_quantity(value, "temperature", where, key, default_unit="oC")
        elif key == "shape":
            if value.lower() not in SHAPES:
                raise SVGInputError(f"{where}: shape = {value}; use {' or '.join(SHAPES)}.")
            values[key] = value.lower()
        elif key == "dT_profile":
            if value.lower() not in DT_PROFILES:
                raise SVGInputError(f"{where}: dT_profile = {value}; use {' or '.join(DT_PROFILES)}.")
            values[key] = value.lower()
        elif key == "depth":  # 0: the top of the body is the surface
            values[key] = parse_quantity(value, "length", where, key)
            if values[key] < 0:
                raise SVGInputError(f"{where}: depth must be zero (top at the surface) or positive.")
        else:
            values[key] = parse_thickness(value, where, key)
    return values


def read_map(svg_file, Lx, Ly, full_length_tol=FULL_WIDTH_TOL, verbose=True):
    '''
    Read the map view of a 3D scenario.
    Return a list of footprints, one per shape of the map view (document order), as dicts with label, id,
    path (matplotlib Path in model coordinates, x and y in m), depth and h (m, or None).

    A footprint whose south (north) end is within full_length_tol * Ly of the south (north) side of the domain
    reaches that side (keys to_south and to_north; see layers3d_from_svg), as the layers drawn across the
    cross-section are stretched to its sides (see reader.rasterize): a seed drawn (or rotated) a little short of a
    side of the domain still reaches it. 0 turns this off.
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
        # a line (no fill, with a stroke, e.g. a seed drawn with the pen of Inkscape): the band of the stroke
        if (el.fill is None or el.fill.value is None) and el.stroke is not None and el.stroke.value is not None:
            width = float(el.implicit_stroke_width or 0.0) / (x1 - x0) * Lx  # [m]
            if width <= 0:
                raise SVGInputError(f"Shape '{meta[el.id]['label']}' of the map view (id={el.id}) is a line without "
                                    f"width: give it a stroke width (the width of the body) or a fill.")
            mpath = _stroke_band(MplPath(verts, mpath.codes), width)
            verts = mpath.vertices.copy()
        # footprint drawn a little short of the south or north side (e.g. a rotated seed, whose ends are oblique):
        # it reaches that side
        tol = full_length_tol * Ly
        ymin, ymax = verts[:, 1].min(), verts[:, 1].max()
        to_south, to_north = 0.0 < ymin <= tol, Ly - tol <= ymax < Ly
        if verbose and (to_south or to_north):
            ends = [f"{side} side (drawn up to y = {value / 1e3:.1f} km)"
                    for side, value, flag in (("south", ymin, to_south), ("north", ymax, to_north)) if flag]
            print(f"Footprint of '{meta[el.id]['label']}' (id={el.id}) extended along y to the {' and '.join(ends)}")
        fill_rule = str(el.values.get("fill-rule", "nonzero")).strip().lower()
        footprints.append(dict(meta[el.id], path=MplPath(verts, mpath.codes), fill_rule=fill_rule if fill_rule else "nonzero",
                               to_south=bool(to_south), to_north=bool(to_north)))
    return footprints


def _stroke_band(mpath, width):
    '''
    Band of width [m] around the lines of a matplotlib Path (the stroke of a line in Inkscape, with butt caps and
    miter joins), as a matplotlib Path with one closed polygon per band.
    '''
    from shapely.geometry import LineString
    from shapely.ops import unary_union
    lines = [LineString(p) for p in mpath.to_polygons(closed_only=False) if len(p) >= 2]
    band = unary_union([line.buffer(width / 2, cap_style="flat", join_style="mitre", mitre_limit=5.0) for line in lines])
    polygons = list(getattr(band, "geoms", [band]))
    return MplPath.make_compound_path(*[MplPath(np.asarray(poly.exterior.coords), closed=True) for poly in polygons])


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
    svg_file : str or None
        SVG of the scenario.
    Nz : int or None
        Number of nodes along z of the setup shape (the interfaces do not depend on it).
    '''

    def __init__(self, layers, x, y, Lx, Ly, Lz, section, footprints, svg_file=None, Nz=None):
        self.layers, self.x, self.y = layers, x, y
        self.Lx, self.Ly, self.Lz = Lx, Ly, Lz
        self.Nz = Nz
        self.section, self.footprints = section, footprints
        self.svg_file = svg_file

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

    footprints = read_map(svg_file, Lx, Ly, verbose=verbose)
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
        if fp["shape"] == "ellipsoid" and prof is not None:
            raise SVGInputError(f"Shape '{fp['label']}' of the map view (id={fp['id']}): shape = ellipsoid is for "
                                f"bodies drawn outside the domain (templates), not for bodies of the cross-section.")
        if fp["shape"] == "ellipsoid":  # centre and horizontal semi-axes: bounding box of the footprint
            (x0, y0), (x1, y1) = fp["path"].get_extents().get_points()
            fp["ellipsoid"] = ((x0 + x1) / 2, (y0 + y1) / 2, (x1 - x0) / 2, (y1 - y0) / 2)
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
        fp["mask"] = mask = path_contains(fp["path"], pts, fp["fill_rule"]).reshape(Ny, Nx)
        # footprint that reaches a side (read_map): the rows between its end and that side take the x interval of its
        # last row, as fill_gaps fills the gaps of the cross-section
        if fp["dT"] is not None:  # where the body is painted (depth of its top and base), for the temperature
            fp["dT_top"], fp["dT_base"] = np.full((Ny, Nx), np.nan), np.full((Ny, Nx), np.nan)
        rows = np.nonzero(mask.any(axis=1))[0]
        if rows.size and fp["to_south"]:
            mask[:rows[0]] = mask[rows[0]]
        if rows.size and fp["to_north"]:
            mask[rows[-1] + 1:] = mask[rows[-1]]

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

    def paint(grid, fp, i0, i1, iy):
        '''Paint the body of the footprint fp on the columns i0..i1 of the row iy.'''
        prof = profiles[fp["label"]]
        unit = index[fp["label"]]
        cols = np.arange(i0, i1 + 1)
        if prof is None:  # template: a box
            h = fp["h"] if fp["h"] is not None else unit_of[fp["label"]].reference_thickness
            top = surface[cols] + fp["depth"]
            base = top + h
            if fp["shape"] == "ellipsoid":
                xc, yc, a, b = fp["ellipsoid"]
                rho2 = ((x[cols] - xc) / a) ** 2 + ((y[iy] - yc) / b) ** 2
                half = h / 2 * np.sqrt(np.clip(1.0 - rho2, 0.0, None))
                top, base = top + h / 2 - half, top + h / 2 + half
                fp["h_ellipsoid"] = h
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
        if fp["dT"] is not None:
            fp["dT_top"][iy, cols], fp["dT_base"][iy, cols] = top, base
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
                paint(grid, fp, i0, i1, iy)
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
            extra = _footprint_extra(fp)
            print(f"Footprint of '{fp['label']}' (id={fp['id']}): {fp['mask'].sum()} nodes"
                  + (f", {extra}" if extra else ", depth and thickness of the cross-section"))
        print(f"Distinct column patterns: {len(unique)}")
        print("Layers (bottom to top):")
        for k, layer in enumerate(layers):
            print(f"  {k:2d}  {layer.layer_label:25s} {layer.rheology_name:12s}")
        print(f"n_interfaces = {len(layers) - 1}   # put this in param.txt, with dimensions = 3, ny = {Ny}, "
              f"ly = {Ly:g}")
    return Layers3D(layers, x, y, Lx, Ly, Lz, section, footprints, svg_file=svg_file, Nz=setup.get("Nz"))


def _footprint_extra(fp):
    '''Values of the description of a shape of the map view, as text (empty when none is given).'''
    extra = [f"{k} = {fp[k] / 1e3:g} km" for k in MAP_KEYS if fp[k] is not None]
    if fp.get("shape", "box") != "box":
        extra.append(f"shape = {fp['shape']}")
    if fp.get("dT") is not None:
        extra.append(f"dT = {fp['dT']:g} oC ({fp['dT_profile']})")
    return ", ".join(extra)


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


def plot_map_view(model, fname="map_view.png", sections=None, dz=500.0):
    '''
    Map view and cross-sections of a 3D scenario:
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


def _body_prisms(model):
    '''
    One prism per footprint, to draw the bodies in 3D: (label, outline of the footprint [km], depth of the top and
    of the base [km], the means over the nodes of the footprint).
    '''
    prisms = []
    for fp in model.footprints:
        if not fp["mask"].any():
            continue
        idx = layer_indices(model.layers, fp["label"])
        thick = [model.layers[k].interface - model.top(k) for k in idx]
        present = np.any([t > 0 for t in thick], axis=0) & fp["mask"]
        if not present.any():
            continue
        top = np.fmin.reduce([np.where(t > 0, model.top(k), np.nan) for k, t in zip(idx, thick)])
        base = np.fmax.reduce([np.where(t > 0, model.layers[k].interface, np.nan) for k, t in zip(idx, thick)])
        outline = fp["path"].to_polygons(closed_only=False)
        if not outline:
            continue
        prisms.append((fp["label"], outline[0] / 1e3, np.nanmean(top[present]) / 1e3, np.nanmean(base[present]) / 1e3))
    return prisms


def plot_block_3d(model, ax, exaggeration=None, zoom=1.0, elev=28, azim=-72):
    '''
    Draw the 3D domain on a 3D axes: the layers on its vertical faces (the face at y = 0, the cross-section drawn
    in the SVG, outlined in blue) and the bodies of the map view as prisms. exaggeration is the vertical
    exaggeration (default: the depth is drawn as 30% of the largest horizontal side). zoom enlarges the block in
    its axes (matplotlib leaves a wide margin around 3D axes). elev and azim give the view (orthographic): the
    face at y = 0 seen almost from the front and from above.
    '''
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    Lx, Ly, Lz = model.Lx / 1e3, model.Ly / 1e3, model.Lz / 1e3
    x, y = model.x / 1e3, model.y / 1e3
    if exaggeration is None:
        exaggeration = max(1.0, 0.3 * max(Lx, Ly) / Lz)
    ax.computed_zorder = False  # faces first, then the bodies, seen through the faces

    def face(i, along, coord, fixed, alpha):
        '''Polygon of layer i on a vertical face: along x (fixed y) or along y (fixed x).'''
        if along == "x":
            iy = 0 if fixed == 0 else -1
            top, base = model.top(i)[iy] / 1e3, model.layers[i].interface[iy] / 1e3
            pts = [(c, fixed, -t) for c, t in zip(coord, top)] + [(c, fixed, -b) for c, b in zip(coord[::-1], base[::-1])]
        else:
            ix = 0 if fixed == 0 else -1
            top, base = model.top(i)[:, ix] / 1e3, model.layers[i].interface[:, ix] / 1e3
            pts = [(fixed, c, -t) for c, t in zip(coord, top)] + [(fixed, c, -b) for c, b in zip(coord[::-1], base[::-1])]
        return Poly3DCollection([pts], facecolor=model.layers[i].color, edgecolor="none", alpha=alpha, zorder=1)

    for i in range(len(model.layers)):
        ax.add_collection3d(face(i, "x", x, Ly, 0.25))     # back face
        ax.add_collection3d(face(i, "y", y, 0.0, 0.25))    # west face
        ax.add_collection3d(face(i, "y", y, Lx, 0.35))     # east face
        ax.add_collection3d(face(i, "x", x, 0.0, 0.55))    # front face: the cross-section of the SVG
    for label, outline, top, base in _body_prisms(model):
        color = next(layer.color for layer in model.layers if layer.layer_label == label)
        upper = [(px, py, -top) for px, py in outline]
        lower = [(px, py, -base) for px, py in outline]
        sides = [[upper[k], upper[(k + 1) % len(upper)], lower[(k + 1) % len(lower)], lower[k]] for k in range(len(upper))]
        ax.add_collection3d(Poly3DCollection([upper, lower] + sides, facecolor=color, edgecolor="k", linewidths=0.3,
                                             alpha=1.0, zorder=5))
    # edges of the domain and outline of the cross-section at y = 0
    corners = [(0, 0), (Lx, 0), (Lx, Ly), (0, Ly)]
    for (ax0, ay0), (ax1, ay1) in zip(corners, corners[1:] + corners[:1]):
        for depth in (0.0, -Lz):
            ax.plot([ax0, ax1], [ay0, ay1], [depth, depth], color="0.4", lw=0.8, zorder=6)
    for cx, cy in corners:
        ax.plot([cx, cx], [cy, cy], [0, -Lz], color="0.4", lw=0.8, zorder=6)
    ax.plot([0, Lx, Lx, 0, 0], [0, 0, 0, 0, 0], [0, 0, -Lz, -Lz, 0], color="tab:blue", lw=1.8, zorder=7)
    ax.text(0, 0, 0, "  cross-section at y = 0 (b)", color="tab:blue", fontsize=9, zorder=8)

    ax.set_xlim(0, Lx)
    ax.set_ylim(0, Ly)
    ax.set_zlim(-Lz, 0)
    ax.set_box_aspect((Lx, Ly, Lz * exaggeration), zoom=zoom)
    for artist in ax.collections + ax.lines + ax.texts:  # with zoom, the block goes beyond the box of the axes
        artist.set_clip_on(False)
    ax.set_proj_type("ortho")
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel("x [km]", labelpad=12)  # away from the tick labels
    ax.set_ylabel("y [km]", labelpad=2)
    ax.set_zlabel("z [km]", labelpad=0)
    ax.tick_params(labelsize=8)
    ax.grid(False)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_alpha(0.0)
    return exaggeration


def plot_setup_3d(model, fname="numerical_setup.png", scenario=None, exaggeration=None):
    '''
    Numerical setup of a 3D scenario: (a) the 3D domain, with the layers on its faces and the bodies of the map
    view (plot_block_3d), and (b) the numerical setup of its cross-section at y = 0 (SVGScenario.plot_setup: layers
    with their properties, weak seed, temperature and yield strength profiles and velocity boundary conditions).
    scenario is the SVGScenario of the cross-section; by default it is built from model.svg_file with
    section=True. Without it (scenario=False), (b) is the layers of the cross-section only.
    '''
    import os
    import tempfile
    if scenario is None and model.svg_file is not None:
        from .scenario import SVGScenario
        scenario = SVGScenario(model.svg_file, section=True, verbose=False)
    with tempfile.TemporaryDirectory() as folder:
        section_png = os.path.join(folder, "section.png")
        if scenario:
            scenario.plot_setup(section_png)
        else:
            from .reader import plot_layers
            plot_layers(model.section, model.Lx, model.Lz, section_png)
        image = plt.imread(section_png)

    # panels one above the other, with the same width (a column of a manuscript)
    aspect = image.shape[1] / image.shape[0]
    width = 10.0
    height_2d = width / aspect
    height_3d = 0.5 * width
    margin_3d = 1.1  # [in] below the block (tick labels of x and y) and above it (title)
    fig = plt.figure(figsize=(width, height_3d + height_2d))
    gs = fig.add_gridspec(2, 1, height_ratios=[height_3d, height_2d], hspace=0.0, left=0.0, right=1.0, bottom=0.0,
                          top=1.0)
    ax3d = fig.add_subplot(gs[0], projection="3d")
    ax2d = fig.add_subplot(gs[1])
    ax2d.imshow(image)
    ax2d.set_axis_off()
    zoom = 1.0
    exaggeration = plot_block_3d(model, ax3d, exaggeration, zoom=zoom)

    # the block as wide as the domain of (b) (FRAME_2D of the width of its image): its zoom and the height of (a)
    # are adjusted from the projected corners of the block, a few times since they depend on each other
    from mpl_toolkits.mplot3d import proj3d
    Lx, Ly, Lz = model.Lx / 1e3, model.Ly / 1e3, model.Lz / 1e3
    corners = [(cx, cy, cz) for cx in (0, Lx) for cy in (0, Ly) for cz in (0, -Lz)]
    for _ in range(4):
        fig.canvas.draw()
        pts = np.array([ax3d.transData.transform(proj3d.proj_transform(*c, ax3d.get_proj())[:2]) for c in corners])
        box_w, box_h = np.ptp(pts[:, 0]), np.ptp(pts[:, 1])
        target_w = FRAME_2D * ax2d.get_window_extent().width
        zoom *= target_w / box_w
        ax3d.set_box_aspect((Lx, Ly, Lz * exaggeration), zoom=zoom)
        height_3d = box_h * target_w / box_w / fig.dpi + margin_3d
        fig.set_size_inches(width, height_3d + height_2d)
        gs.set_height_ratios([height_3d, height_2d])
        ax3d.set_position(gs[0].get_position(fig))
        ax2d.set_position(gs[1].get_position(fig))
    fig.canvas.draw()
    _label_bodies(model, ax3d)

    # titles of the panels aligned at the left edge of the figure
    spacing = [f"dx = {model.Lx / (model.Nx - 1) / 1e3:g} km", f"dy = {model.Ly / (model.Ny - 1) / 1e3:g} km"]
    if model.Nz:
        spacing.append(f"dz = {model.Lz / (model.Nz - 1) / 1e3:g} km")
    fig.text(0.01, gs[0].get_position(fig).y1,
             f"(a) 3D domain: Lx = {model.Lx / 1e3:g} km, Ly = {model.Ly / 1e3:g} km, Lz = {model.Lz / 1e3:g} km; "
             f"{', '.join(spacing)}", fontsize=10, va="top")
    fig.text(0.01, gs[1].get_position(fig).y1, "(b) Cross-section at y = 0 (drawn in the SVG)", fontsize=10,
             va="bottom")
    fig.savefig(fname, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return fname


def _label_bodies(model, ax):
    '''
    Label of each body of the 3D panel, in two lines (title, depth below the surface), at the end of its footprint
    (south or north) farthest from the other bodies, so the labels of nearby bodies do not overlap.
    '''
    from mpl_toolkits.mplot3d import proj3d
    prisms = _body_prisms(model)
    centres = [outline.mean(axis=0) for _, outline, _, _ in prisms]
    surface = _surface_depth(model)
    for k, (label, outline, top, base) in enumerate(prisms):
        title = next(layer.title for layer in model.layers if layer.layer_label == label)
        ends = [outline[np.argmin(outline[:, 1])], outline[np.argmax(outline[:, 1])]]  # south and north ends
        others = [c for j, c in enumerate(centres) if j != k]
        end = max(ends, key=lambda p: min((np.hypot(*(p - c)) for c in others), default=0.0))
        # projected position of the end of the body; the label goes beside it on the screen: below at the south
        # end (towards the viewer) and above at the north end
        px, py, _ = proj3d.proj_transform(end[0], end[1], -top, ax.get_proj())
        north = end[1] > outline[:, 1].mean()
        ax.annotate(f"{title}\n{top - surface:.0f}-{base - surface:.0f} km deep", (px, py),
                    xytext=(8, 12 if north else -14), textcoords="offset points", fontsize=8,
                    ha="left", va="bottom" if north else "top", zorder=9,
                    arrowprops=dict(arrowstyle="-", lw=0.6, color="0.2", shrinkA=0, shrinkB=1))


def _surface_depth(model):
    '''Depth of the surface [km] (base of the sticky air when the top layer is air, else 0).'''
    top = model.layers[-1]
    return float(np.median(top.interface)) / 1e3 if top.rheology_name == "air" else 0.0


def _add_zero_layers(model, scenario):
    '''
    Add to the 3D stack (model.layers) the layers that SVGScenario added to the stack of the cross-section
    (scenario.layers) with zero thickness, at the top of the solid layers (basalt, sediments, water, zero air). The
    stacks are aligned from the top: the top layers of the cross-section are the same in 2D and 3D (the bodies of
    the map view are below them). Return a function from the ID of a layer of scenario.layers, at or above the
    layers added, to its ID in the 3D stack.
    '''
    L, S, S3 = scenario.layers, model.section, model.layers
    common = 0  # top layers that are the same in the 2D and 3D stacks of the cross-section
    while common < min(len(S), len(S3)) and S[-1 - common].layer_label == S3[-1 - common].layer_label:
        common += 1
    added = len(L) - len(S)
    top = []      # 3D layers from the top
    ids = {}      # ID in scenario.layers -> position in top
    i, j, found = len(L) - 1, 0, 0
    while found < added:
        if i < 0:
            raise SVGInputError("Could not place the layers of zero thickness of the cross-section in the 3D stack.")
        if j < len(S) and L[i].layer_label == S[-1 - j].layer_label:
            if j >= common:
                raise SVGInputError(f"A layer of zero thickness ('{L[i + 1].layer_label}') is added below a body of the "
                                    f"map view; this is not supported in 3D scenarios.")
            top.append(S3[-1 - j])
            j += 1
        else:
            layer = copy.copy(L[i])
            # zero thickness: its base is the base of the layer above it
            layer.interface = top[-1].interface.copy() if top else np.zeros((model.Ny, model.Nx))
            layer.base_depth = layer.interface.max()
            top.append(layer)
            found += 1
        ids[i] = len(top) - 1
        i -= 1
    model.layers = S3[:len(S3) - j] + top[::-1]
    n = len(model.layers)

    def index_3d(i):
        if i in ids:
            return n - 1 - ids[i]
        if len(L) - 1 - i < len(S) and S[len(S) - (len(L) - i)].layer_label == S3[len(S3) - (len(L) - i)].layer_label \
                and len(L) - i <= common + added:
            return i + len(S3) - len(S)
        raise SVGInputError(f"Layer {i} ('{L[i].layer_label}') of the cross-section has no ID in the 3D stack.")
    return index_3d


def _temperature_3d(model, scenario, index_3d, T2):
    '''
    Initial temperature (Nz, Ny, Nx) of a 3D scenario. Each row y is solved as the cross-section is
    (SVGScenario.build_temperature: steady-state conduction in the lithosphere, from 0 oC at the surface to TP at
    the LAB, and the mantle adiabat below it), with the layers of that row, so that the lithosphere that changes
    along y (e.g. the hot mantle below ridge segments offset by a transform fault) has its own temperature. Rows
    with the same layers are solved once. The LAB of each column is the top of the first asthenosphere slot below
    the surface (reader.asthenosphere_indices: the asthenosphere and the bodies with its material).
    Scenarios whose temperature is not solved from the layers (isothermal, preset_initial_temperature,
    custom_temp_field) keep the temperature of the cross-section (T2, (Nz, Nx)), extruded along y.
    Then the bodies of the map view with dT get their excess of temperature (_add_body_temperature).
    '''
    from ..generic_input_classes import TemperatureFieldBuilder
    Nx, Ny, Nz = model.Nx, model.Ny, scenario.Nz
    layers = model.layers
    solved = not (scenario.isothermal or scenario.preset_initial_temperature is not None
                  or scenario.custom_temp_field is not None)
    if not solved:
        print("Warning: the initial temperature is not solved from the layers (isothermal, preset_initial_temperature "
              "or custom_temp_field): the temperature of the cross-section is extruded along y.")
        T3 = np.repeat(T2[:, None, :], Ny, axis=1)
    else:
        surface_id = len(layers) - 2 if scenario.water_layer is None else index_3d(scenario.water_layer) - 1
        ast = asthenosphere_indices(layers, scenario.asthenosphere_label)
        T3 = np.empty((Nz, Ny, Nx))
        done = {}
        for j in range(Ny):
            key = np.round([layer.interface[j] for layer in layers], 3).tobytes()
            if key in done:
                T3[:, j, :] = T3[:, done[key], :]
                continue
            done[key] = j
            row = []
            for layer in layers:
                new = copy.copy(layer)
                new.interface = layer.interface[j].copy()
                row.append(new)
            lab = np.full(Nx, np.nan)
            for i in range(surface_id, -1, -1):  # from the surface down
                top = row[i + 1].interface
                new = np.isnan(lab) & (row[i].interface - top > 0) & (i in ast)
                lab[new] = top[new]
            lab = np.where(np.isnan(lab), row[min(max(ast) + 1, len(row) - 1)].interface if ast else model.Lz, lab)
            with contextlib.redirect_stdout(io.StringIO()):  # the messages of the builders, once per row
                builder = layers_to_builder(row, model.Lx, model.Lz, Nz=Nz, seed_label=scenario.seed_label)
                builder.create_materials_fields()
                tb = TemperatureFieldBuilder(builder, LAB_interface=-lab, surface_interface=surface_id,
                                             c_cap=scenario.heat_capacity, g=-scenario.gravity_acceleration,
                                             alpha=scenario.thermal_expansion_coefficient)
                tb.apply_linear_temperature(t_pot=scenario.TP)
                if scenario.temperature_solver == "2D":
                    tb.solve_heat_2D()
                else:
                    tb.solve_heat_1D()
                builder.create_temperature_field(tb)
            T3[:, j, :] = builder.DTree.fields.temperature.values
        if scenario.verbose:
            print(f"Initial temperature solved in {len(done)} distinct rows y (of {Ny})")
    _add_body_temperature(model, T3)
    return T3


def _add_body_temperature(model, T3):
    '''Add the excess of temperature dT of the bodies of the map view (T3: (Nz, Ny, Nx), node k from the base).'''
    Nz = T3.shape[0]
    depth = np.linspace(model.Lz, 0.0, Nz)[:, None, None]  # depth of the nodes [m]
    tol = 1.0e-6 * model.Lz
    XX, YY = np.meshgrid(model.x, model.y)
    for fp in model.footprints:
        if fp.get("dT") is None:
            continue
        with np.errstate(invalid="ignore"):  # NaN: outside the body
            inside = (depth >= fp["dT_top"][None] - tol) & (depth <= fp["dT_base"][None] + tol)
        if fp["dT_profile"] == "gaussian" and fp.get("shape") == "ellipsoid":
            xc, yc, a, b = fp["ellipsoid"]
            centre = (fp["dT_top"] + fp["dT_base"]) / 2  # depth of the centre in each column
            rho2 = ((XX - xc) / a) ** 2 + ((YY - yc) / b) ** 2
            centre = np.nanmean(np.where(np.isfinite(centre), centre, np.nan)) if np.isfinite(centre).any() else 0.0
            rho2 = rho2[None] + ((depth - centre) / (fp["h_ellipsoid"] / 2)) ** 2
            T3 += np.where(inside, fp["dT"] * np.exp(-2.35 ** 2 * rho2), 0.0)
            continue
        if fp["dT_profile"] == "gaussian":
            w = fp["mask"].astype(float)
            xc, yc = (XX * w).sum() / w.sum(), (YY * w).sum() / w.sum()
            R = np.sqrt(w.sum() * (model.x[1] - model.x[0]) * (model.y[1] - model.y[0]) / np.pi)
            excess = fp["dT"] * np.exp(-((XX - xc) ** 2 + (YY - yc) ** 2) / (R / 2.35) ** 2)
        else:
            excess = np.full(XX.shape, fp["dT"])
        T3 += np.where(inside, excess[None], 0.0)


def _write_column(fname, values, header):
    '''Write an ASCII field of Mandyoc: 4 header lines and one value per line (fast for millions of nodes).'''
    with open(fname, "w") as f:
        f.write("".join(f"# {h}\n" for h in header))
        np.asarray(values, dtype=float).tofile(f, sep="\n", format="%.10e")
        f.write("\n")


def write_scenario_3d(svg_file, output_dir=".", plots=True, scripts=True, system=None, ncores=None,
                      mandyoc_options="", post_processing=True, zip_inputs=True, job_name=None, mail_user=None,
                      qos=None, time_limit=None, scenario=None, dy=None, verbose=True, **params):
    '''
    Write the input files of a 3D scenario (cross-section and map view) for Mandyoc with dimensions = 3 (mandyocjll
    or the C++ Mandyoc): the cross-section at y = 0 is built as a 2D scenario (SVGScenario with section=True, or the
    given scenario), whose files are written by SVGScenario.write_all, and then the files that change in 3D are
    replaced:

      - interfaces.txt: the interfaces z(x, y) of layers3d_from_svg (write_interfaces_3d);
      - input_temperature_0.txt: the initial temperature of each row y, solved as the one of the cross-section
        with the layers of that row (_temperature_3d), plus the excess dT of the bodies of the map view;
      - input_velocity_0.txt: the velocity of the cross-section (vx, vz), extruded along y, with vy = 0;
      - param.txt: dimensions = 3, ny, ly and n_interfaces of the 3D stack; the front (y = 0) and back (y = Ly)
        faces with free slip (normal velocity fixed, tangential free) and the temperature condition of the left
        and right sides.

    The nodes of the ASCII fields follow Mandyoc: x first, then y, then z (node (k * Ny + j) * Nx + i). The
    velocity does not depend on y. The temperature follows the lithosphere of each row: the LAB moves with the
    bodies of the map view that have the material of the asthenosphere (e.g. offset ridge segments); the
    temperature of a scenario that is not solved from its layers (preset, custom_temp_field) is extruded along y. vel_bc.txt and velz_bc.txt (2D) are removed.
    The layers of zero thickness that SVGScenario adds at the top of the solid layers (the basalt of
    magmatism_extraction, the layers of sediments of sediment_layer, the water of water_layer) are added to the 3D
    stack at the same place, and their IDs in param.txt (magmatic_layer, water_interface) and in the files of the
    surface processes (sediment_layers.txt, SP_vc.txt) are those of the 3D stack.
    The figures are numerical_setup.png (plot_setup_3d), numerical_setup_map.png (plot_map_view),
    initial_temperature.png (the cross-section) and preview_3d.html, an interactive 3D view of the units and the
    initial temperature (preview_3d.write_preview_3d). dy [km] replaces the resolution along y of the setup shape.
    Keyword arguments change parameters of param.txt, as in write_all.
    '''
    import os
    from .scenario import SVGScenario
    if scenario is None:
        scenario = SVGScenario(svg_file, section=True, verbose=verbose)
    if scenario.refine_x or scenario.refine_z:
        raise SVGInputError("refine_x and refine_z are not supported in 3D scenarios yet: use a uniform mesh.")
    setup = read_setup(svg_file)
    setup.update(Nx=scenario.Nx, Nz=scenario.Nz)
    if dy:
        from .reader import points_from_spacing
        setup["Ny"] = points_from_spacing(setup["Ly"], dy * 1e3, "dy")
    model = layers3d_from_svg(svg_file, setup, sampling=scenario.sampling, verbose=verbose)
    index_3d = _add_zero_layers(model, scenario)
    Nx, Ny, Nz = model.Nx, model.Ny, scenario.Nz
    path = lambda fname: os.path.join(output_dir, fname)

    scenario.write_all(output_dir, plots=False, scripts=scripts, system=system, ncores=ncores,
                       mandyoc_options=mandyoc_options, post_processing=post_processing, zip_inputs=False,
                       job_name=job_name, mail_user=mail_user, qos=qos, time_limit=time_limit, **params)
    # files of the surface processes with the IDs of the 3D stack (the attributes are restored for the figures)
    saved = scenario.sediment_layers, scenario.water_layer
    scenario.sediment_layers = [index_3d(i) for i in scenario.sediment_layers]
    scenario.water_layer = None if scenario.water_layer is None else index_3d(scenario.water_layer)
    for c in scenario.time_conditions():
        if c.param != "scale_bcv":
            c.write(output_dir)
    scenario.sediment_layers, scenario.water_layer = saved

    write_interfaces_3d(model, path("interfaces.txt"), seed_label=scenario.seed_label)
    # temperature of each row y (_temperature_3d), from the one of the cross-section (node k * Nx + i)
    T2 = np.loadtxt(path("input_temperature_0.txt")).reshape(Nz, Nx)
    model.T = _temperature_3d(model, scenario, index_3d, T2)
    _write_column(path("input_temperature_0.txt"), model.T.ravel(), ("T1", "T2", "T3", "T4"))
    # velocity of the cross-section, extruded along y
    if os.path.exists(path("input_velocity_0.txt")):
        V2 = np.loadtxt(path("input_velocity_0.txt")).reshape(Nz, Nx, 2)
        V3 = np.zeros((Nz, Ny, Nx, 3))
        V3[..., 0] = V2[:, None, :, 0]
        V3[..., 2] = V2[:, None, :, 1]
        _write_column(path("input_velocity_0.txt"), V3.ravel(), ("v1", "v2", "v3", "v4"))
    for fname in ("vel_bc.txt", "velz_bc.txt"):
        if os.path.exists(path(fname)):
            os.remove(path(fname))

    # param.txt: the grid of 3D and the conditions of the front and back faces
    lines = open(path("param.txt")).read().splitlines()
    values = {}
    for line in lines:
        if "=" in line and not line.lstrip().startswith("#"):
            key, value = (s.strip() for s in line.split("#")[0].split("=", 1))
            values[key] = value
    width = max(len(line.split("=")[0]) for line in lines if "=" in line)
    changed = {"dimensions": "3", "ny": str(Ny), "ly": f"{model.Ly:g}", "n_interfaces": str(len(model.layers) - 1)}
    for key in ("magmatic_layer", "water_interface"):  # IDs of layers of the 2D stack
        if key in values:
            changed[key] = str(index_3d(int(values[key])))
    side_temperature = values.get("left_temperature", "fixed")
    added = {"front_normal_velocity": "fixed", "front_tangential_velocity": "free",
             "back_normal_velocity": "fixed", "back_tangential_velocity": "free",
             "front_temperature": side_temperature, "back_temperature": side_temperature}
    out = []
    for line in lines:
        key = line.split("=")[0].strip() if "=" in line else None
        if key in changed:
            line = f"{key:<{width}}= {changed.pop(key)} "
        out.append(line)
    for key, value in {**changed, **{k: v for k, v in added.items() if k not in values}}.items():
        out.append(f"{key:<{width}}= {value} ")
    with open(path("param.txt"), "w") as f:
        f.write("\n".join(out) + "\n")

    if plots:
        scenario.plot_temperature(path("initial_temperature.png"))
        plot_setup_3d(model, path("numerical_setup.png"), scenario=scenario)
        plot_map_view(model, path("numerical_setup_map.png"))
        from .preview_3d import write_preview_3d
        facts = [("Experiment", f"{scenario.regime}, velocity = {scenario.velocity:g} cm/yr, moving boundary: "
                                f"{scenario.moving_boundary}")]
        write_preview_3d(model, path("preview_3d.html"), T=model.T, facts=facts)

    name = os.path.basename(os.path.abspath(output_dir))
    with open(path(f"infos_{name}.txt"), "a") as f:
        f.write(f"3D scenario (map view): Ly = {model.Ly / 1e3:g} km, Ny = {Ny} (dy = {model.Ly / (Ny - 1) / 1e3:g} km), "
                f"{Nx} x {Ny} x {Nz} = {Nx * Ny * Nz} nodes, n_interfaces = {len(model.layers) - 1}\n")
        for fp in model.footprints:
            extra = _footprint_extra(fp)
            f.write(f"Footprint of {fp['label']} (id={fp['id']}): {fp['mask'].sum()} nodes{', ' + extra if extra else ''}\n")
    if zip_inputs:
        scenario.zip_inputs(output_dir)
    if verbose:
        print(f"3D scenario: {Nx} x {Ny} x {Nz} nodes, n_interfaces = {len(model.layers) - 1}; files in {output_dir}")
    return model
