'''
Interactive 3D preview (HTML) of a 3D SVG scenario: the units of the 3D stack and the initial temperature that tapioca
built, in a block cut at a y and a depth that rotates, a cross-section and a map view (see write_preview_3d).
write_scenario_3d writes it as preview_3d.html with the other figures.
'''
import base64
import json
import os
import numpy as np

__all__ = ["write_preview_3d"]

TEMPLATE = os.path.join(os.path.dirname(__file__), "preview_3d.html")
MAX_NODES = 400_000  # nodes of the grid of the page (the fields are subsampled above it)


def _views(model, depth, surface):
    '''Buttons of the page: the cross-section of the SVG (y = 0) and a cut through each body of the map view.'''
    views = [["y = 0 (the cross-section of the SVG)", 0.0, surface + 15.0, "units"]]
    seen = {}
    for fp in model.footprints:
        mask = fp["mask"]
        if not mask.any():
            continue
        jj, ii = np.nonzero(mask)
        j, i = int(round(jj.mean())), int(round(ii.mean()))
        if not mask[j, i]:  # centre outside the footprint (e.g. a curved band): the nearest node in it
            n = int(np.argmin((jj - j) ** 2 + (ii - i) ** 2))
            j, i = int(jj[n]), int(ii[n])
        k = [n for n, layer in enumerate(model.layers) if layer.layer_label == fp["label"]]
        tops = [model.top(n)[j, i] for n in k]
        bases = [model.layers[n].interface[j, i] for n in k]
        thick = [(b - t, t, b) for t, b in zip(tops, bases)]
        _, top, base = max(thick) if thick else (0, 0, 0)
        d = float(depth[int(np.argmin(abs(depth - (top + base) / 2e3)))])
        seen[fp["label"]] = seen.get(fp["label"], 0) + 1
        name = fp["label"] if seen[fp["label"]] == 1 else f"{fp['label']} ({seen[fp['label']]})"
        views.append([f"through {name}", float(model.y[j] / 1e3), d, "T" if fp.get("dT") is not None else "units"])
    return views[:8]


def write_preview_3d(model, fname="preview_3d.html", T=None, title=None, facts=None):
    '''
    Write an HTML page (no other file needed) with the 3D scenario: a block cut at a y and a depth (sliders) that
    rotates with the mouse, the cross-section at that y and the map view at that depth, with the units of the stack
    (model, output of layers3d_from_svg) and, if given, the initial temperature T (Nz, Ny, Nx, node k from the base,
    as in input_temperature_0.txt) with the 1350 oC isotherm. Above MAX_NODES nodes the fields are subsampled along
    x and z. title: heading of the page (default: name of the SVG); facts: list of (name, text) rows of a table.
    '''
    Nx, Ny = model.Nx, model.Ny
    Nz = T.shape[0] if T is not None else (model.Nz or int(round(model.Lz / 5e3)) + 1)
    step = 1
    while (len(range(0, Nx, step)) * Ny * len(range(0, Nz, step))) > MAX_NODES:
        step += 1
    ix, iz = np.arange(0, Nx, step), np.arange(0, Nz, step)
    depth_all = np.linspace(model.Lz, 0.0, Nz)          # node k from the base
    depth = depth_all[iz][::-1] / 1e3                    # rows from the top [km]

    layers = model.layers
    d = depth[:, None, None] * 1e3
    units = np.zeros((len(iz), Ny, len(ix)), dtype=np.uint8)
    for n, layer in enumerate(layers):
        top = layers[n + 1].interface[:, ix] if n < len(layers) - 1 else np.zeros((Ny, len(ix)))
        base = layer.interface[:, ix]
        units[(d >= top[None] - 1e-6) & (d <= base[None] + 1e-6) & (base > top)[None]] = n

    surface = float(np.median(layers[-1].interface)) / 1e3 if layers[-1].rheology_name == "air" else 0.0
    svg = os.path.basename(model.svg_file) if model.svg_file else "the SVG"
    dx, dy, dz = model.Lx / (Nx - 1) / 1e3, model.Ly / (Ny - 1) / 1e3, model.Lz / (Nz - 1) / 1e3
    rows = [("Domain", f"{model.Lx / 1e3:g} × {model.Ly / 1e3:g} × {model.Lz / 1e3:g} km; dx = {dx:g} km, "
                       f"dy = {dy:g} km, dz = {dz:g} km ({Nx} × {Ny} × {Nz} nodes)")]
    if step > 1:
        rows.append(("Preview grid", f"every {step} nodes along x and z"))
    rows += list(facts or [])
    for fp in model.footprints:
        extra = [f"{k} = {fp[k] / 1e3:g} km" for k in ("depth", "h") if fp.get(k) is not None]
        if fp.get("shape", "box") != "box":
            extra.append(f"shape = {fp['shape']}")
        if fp.get("dT") is not None:
            extra.append(f"dT = {fp['dT']:g} °C ({fp['dT_profile']})")
        rows.append((f"Body {fp['label']}", f"{fp['mask'].sum()} nodes of the map view"
                     + (f"; {', '.join(extra)}" if extra else "; depth and thickness of the cross-section")))

    data = dict(title=title or os.path.splitext(svg)[0], svg=svg, facts=rows,
                Lx=model.Lx / 1e3, Ly=model.Ly / 1e3, Lz=model.Lz / 1e3, dy=dy, dz=dz * step,
                x=(model.x[ix] / 1e3).round(3).tolist(), y=(model.y / 1e3).round(3).tolist(),
                depth=depth.round(3).tolist(), nx=len(ix), ny=Ny, nz=len(iz),
                layers=[dict(label=l.layer_label, title=l.title, color=l.color) for l in layers],
                units=base64.b64encode(units.tobytes()).decode(), T=None,
                view_depth=float(depth[int(np.argmin(abs(depth - (surface + 15.0))))]),
                views=_views(model, depth, surface))
    if T is not None:
        Tg = T[iz][::-1][:, :, ix]
        data["T"] = base64.b64encode(np.clip(np.round(Tg), 0, 65535).astype("<u2").tobytes()).decode()
    html = open(TEMPLATE).read().replace("/*DATA*/null", json.dumps(data, separators=(",", ":")))
    with open(fname, "w") as f:
        f.write(html)
    return fname
