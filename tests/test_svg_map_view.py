'''Tests of the 3D scenarios of tapioca.inputs.svg.map_view (cross-section and map view).'''
from pathlib import Path

import numpy as np
import pytest

from tapioca.inputs.svg import (SVGInputError, SVGScenario, read_setup, read_units, has_map_view, layers3d_from_svg,
                                write_interfaces_3d, plot_setup_3d, plot_map_view)

from conftest import EXAMPLES, quiet

OFFSET_SEEDS = EXAMPLES / "svg_scenarios_3d" / "rifting_offset_seeds" / "rifting_offset_seeds.svg"


def _model(svg=OFFSET_SEEDS, Nx=161, Ny=61):
    setup = read_setup(svg)
    setup.update(Nx=Nx, Ny=Ny)
    with quiet():
        return layers3d_from_svg(svg, setup, verbose=False)


def _seed(model, x_km, y_km, label="weak_seed"):
    '''Depth of the top and base [km] of the body at the node nearest to (x, y).'''
    iy = int(np.argmin(abs(model.y - y_km * 1e3)))
    ix = int(np.argmin(abs(model.x - x_km * 1e3)))
    i = [k for k, layer in enumerate(model.layers) if layer.layer_label == label][0]
    return model.top(i)[iy, ix] / 1e3, model.layers[i].interface[iy, ix] / 1e3


def _svg(tmp_path, map_shapes, section_seed=True, setup_extra="Ly = 400 km\ndy = 20 km", templates=""):
    '''Small 3D scenario: crust over mantle, a seed in the crust, and the given shapes in the map view.'''
    seed = ('<rect id="seed" inkscape:label="weak_seed" x="380" y="20" width="20" height="5" style="fill:#000">'
            '<desc>wet quartz\nC = 0.1\nrho = 2800\nH = 0</desc></rect>') if section_seed else ""
    text = f'''<?xml version="1.0" encoding="UTF-8"?>
<svg width="800" height="1000" viewBox="0 0 800 1000" version="1.1" xmlns="http://www.w3.org/2000/svg"
     xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape">
  <g inkscape:groupmode="layer" id="lith" inkscape:label="lithologies">
    <rect id="mantle" inkscape:label="mantle" x="0" y="0" width="800" height="200" style="fill:#9bc29b">
      <desc>dry olivine\nC = 1\nrho = 3300\nH = 0</desc></rect>
    <rect id="crust" inkscape:label="crust" x="0" y="0" width="800" height="40" style="fill:#e49c7c">
      <desc>wet quartz\nC = 1\nrho = 2700\nH = 0</desc></rect>
    <rect id="air" inkscape:label="air" x="0" y="0" width="800" height="10" style="fill:#ffffff">
      <desc>air\nC = 1\nrho = 1\nH = 0</desc></rect>
    {seed}
    {templates}
  </g>
  <g inkscape:groupmode="layer" id="dom" inkscape:label="domain">
    <rect id="setup" inkscape:label="setup" x="0" y="0" width="800" height="200" style="fill:none">
      <desc>Lx = 800 km\nLz = 200 km\ndx = 10 km\ndz = 1 km\n{setup_extra}</desc></rect>
  </g>
  <g inkscape:groupmode="layer" id="map" inkscape:label="map" transform="translate(0,300)">
    <rect id="plan" inkscape:label="plan" x="0" y="0" width="800" height="400" style="fill:none"/>
    {map_shapes}
  </g>
</svg>'''
    path = Path(tmp_path) / "scenario_3d.svg"
    path.write_text(text)
    return path


def test_example_offset_seeds():
    '''Two offset segments: the first at the depth of the cross-section, the second at depth = 12 km.'''
    model = _model()
    base = np.array([layer.interface for layer in model.layers])
    assert (np.diff(base, axis=0) <= 1e-6).all()  # interfaces do not cross
    assert _seed(model, 770, 0) == (69.0, 75.0)  # segment 1, cross-section (lower crust)
    assert _seed(model, 770, 300) == (69.0, 75.0)
    assert _seed(model, 830, 300) == (52.0, 58.0)  # segment 2: 12 km below the surface (40 km of air)
    assert _seed(model, 870, 590) == (52.0, 58.0)
    top, bottom = _seed(model, 830, 0)  # no seed at x = 830 km, y = 0
    assert top == bottom
    top, bottom = _seed(model, 770, 500)  # segment 1 ends at y = 340 km
    assert top == bottom
    iy = int(np.argmin(abs(model.y - 300e3)))
    ix = int(np.argmin(abs(model.x - 830e3)))
    assert list(model.units_at(iy, np.array([55e3, 72e3]))[:, ix]) == ["weak_seed", "lower_crust"]


def test_section_ignores_map_layer():
    '''The shapes of the map view are not units of the cross-section.'''
    shape_unit, units = read_units(OFFSET_SEEDS)
    assert "plan" not in units
    assert "weak_seed_segment_1" not in shape_unit and "weak_seed_segment_2" not in shape_unit
    assert has_map_view(OFFSET_SEEDS)


def test_write_interfaces_3d(tmp_path):
    model = _model(Nx=41, Ny=16)
    fname = write_interfaces_3d(model, tmp_path / "interfaces.txt")
    lines = Path(fname).read_text().splitlines()
    assert lines[0].split()[0] == "C" and lines[1].split()[0] == "rho"
    assert len(lines[0].split()) == len(model.layers) + 1
    z = np.loadtxt(fname, skiprows=13)
    assert z.shape == (model.Nx * model.Ny, len(model.layers) - 1)
    # node j * Nx + i, x fastest: the row of the node (i, j) has the tops of the layers at that node
    i, j = 5, 3
    assert np.allclose(z[j * model.Nx + i], [-model.layers[k + 1].interface[j, i] for k in range(len(model.layers) - 1)])
    seed = [k for k, layer in enumerate(model.layers) if layer.layer_label == "weak_seed"][0]
    weakening = lines[8].split()
    assert weakening[0] == "weakening_seed" and float(weakening[1 + seed]) == 1.0


def test_plot_setup_3d(tmp_path):
    '''3D block and the numerical setup of the cross-section at y = 0 (SVGScenario with section=True).'''
    model = _model(Nx=41, Ny=16)
    with quiet():
        scenario = SVGScenario(OFFSET_SEEDS, section=True, dx=40, dz=10, verbose=False)
        fname = plot_setup_3d(model, tmp_path / "numerical_setup.png", scenario=scenario)
    assert Path(fname).stat().st_size > 0
    fname = plot_setup_3d(model, tmp_path / "layers_only.png", scenario=False)
    assert Path(fname).stat().st_size > 0
    fname = plot_map_view(model, tmp_path / "map_view.png")
    assert Path(fname).stat().st_size > 0


def test_depth_and_h_of_the_map(tmp_path):
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="0" width="20" height="400">'
                         '<desc>depth = 20 km\nh = 3 km</desc></rect>')
    model = _model(svg, Nx=81, Ny=21)
    assert _seed(model, 385, 200) == (30.0, 33.0)  # 20 km below the base of the air (10 km)


def test_footprint_stretches_the_profile(tmp_path):
    '''A wider footprint, away from the seed of the cross-section, gets the profile of the seed (warning at y = 0).'''
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="600" y="0" width="60" height="400"/>')
    model = _model(svg, Nx=81, Ny=21)
    assert _seed(model, 620, 100) == (20.0, 25.0)
    top, bottom = _seed(model, 385, 100)  # no seed where it is drawn in the cross-section
    assert top == bottom


def test_template_needs_depth(tmp_path):
    template = ('<rect id="tpl" inkscape:label="lens" x="900" y="0" width="10" height="5" style="fill:#f00">'
                '<desc>wet quartz\nC = 0.5\nrho = 2700\nH = 0\nh = 4 km</desc></rect>')
    svg = _svg(tmp_path, '<rect id="l1" inkscape:label="lens" x="100" y="100" width="40" height="100"/>',
               templates=template)
    with pytest.raises(SVGInputError, match="give its depth"):
        _model(svg, Nx=81, Ny=21)
    svg = _svg(tmp_path, '<rect id="l1" inkscape:label="lens" x="100" y="100" width="40" height="100">'
                         '<desc>depth = 5 km</desc></rect>', templates=template)
    model = _model(svg, Nx=81, Ny=21)
    assert _seed(model, 120, 250, label="lens") == (15.0, 19.0)  # y = 250 km: rows 100 to 200 of the map from the top


@pytest.mark.parametrize("shape, message", [
    ('<rect id="c1" inkscape:label="crust" x="0" y="0" width="100" height="100"/>', "continuous layer"),
    ('<rect id="s1" inkscape:label="weak_seed" x="0" y="0" width="100" height="100"><desc>rho = 2</desc></rect>',
     "only accepts depth, h, shape, dT"),
    ('<rect id="s1" inkscape:label="weak_seed" x="0" y="0" width="100" height="100"><desc>wet quartz</desc></rect>',
     "only accepts depth, h, shape, dT"),
    ('<rect id="g1" inkscape:label="ghost" x="0" y="0" width="100" height="100"/>', "no unit with this label"),
])
def test_map_errors(tmp_path, shape, message):
    with pytest.raises(SVGInputError, match=message):
        _model(_svg(tmp_path, shape), Nx=81, Ny=21)


def test_setup_needs_ly_with_dy(tmp_path):
    with pytest.raises(SVGInputError, match="without Ly"):
        read_setup(_svg(tmp_path, "", setup_extra="dy = 20 km"))
    with pytest.raises(SVGInputError, match="dy"):
        read_setup(_svg(tmp_path, "", setup_extra="Ly = 400 km"))
    setup = read_setup(_svg(tmp_path, ""))
    assert setup["Ly"] == 400e3 and setup["Ny"] == 21


def test_scenario_refuses_3d():
    with pytest.raises(SVGInputError, match="3D scenario"):
        with quiet():
            SVGScenario(OFFSET_SEEDS)


def test_scenario_of_the_section():
    '''section=True: the cross-section at y = 0 as a 2D scenario, without the map view.'''
    with quiet():
        scenario = SVGScenario(OFFSET_SEEDS, section=True, verbose=False)
    labels = [layer.layer_label for layer in scenario.layers]
    assert labels.count("weak_seed") == 1 and "plan" not in labels


def test_rotated_footprint(tmp_path):
    '''A shape rotated in Inkscape (transform="rotate(...)" or matrix) keeps its rotation in the map view.'''
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="390" y="-100" width="20" height="600" '
                         'transform="rotate(-20 400 200)"/>')
    model = _model(svg, Nx=161, Ny=41)
    # the axis of the seed crosses y = 200 km at x = 400 km; rotate(-20) is anticlockwise on the screen (the y axis of
    # the SVG grows downwards), so the seed moves west to the north (tan 20 = 0.36)
    assert _seed(model, 400, 200) == (20.0, 25.0)
    assert _seed(model, 400 - 0.364 * 150, 350) == (20.0, 25.0)
    top, bottom = _seed(model, 400, 350)
    assert top == bottom


def test_footprint_reaches_the_sides(tmp_path):
    '''A footprint that ends within 2% of Ly of a side of the domain reaches it; one that ends farther does not.'''
    # map view: 400 km in y; seed 1 from y = 5 to 395 km (reaches both sides), seed 2 from y = 50 km to the north
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="5" width="20" height="390"/>'
                         '<rect id="s2" inkscape:label="weak_seed" x="600" y="0" width="20" height="350"/>')
    model = _model(svg, Nx=161, Ny=41)
    assert _seed(model, 385, 0) == (20.0, 25.0) and _seed(model, 385, 400) == (20.0, 25.0)
    assert _seed(model, 605, 400) == (20.0, 25.0)
    top, bottom = _seed(model, 605, 0)  # 50 km from the south side: not extended
    assert top == bottom


def test_stroked_line_is_a_band(tmp_path):
    '''A line without fill, with a stroke (the pen of Inkscape), is a band of the width of the stroke.'''
    svg = _svg(tmp_path, '<path id="l1" inkscape:label="weak_seed" d="M 300 0 L 300 200 L 500 400" '
                         'style="fill:none;stroke:#000;stroke-width:20"/>')
    model = _model(svg, Nx=161, Ny=41)
    assert _seed(model, 300, 300) == (20.0, 25.0)  # first segment, x = 290-310 km
    top, bottom = _seed(model, 330, 300)          # outside the band
    assert top == bottom
    assert _seed(model, 400, 100) == (20.0, 25.0)  # second segment: y = 300 - x + ... at x = 400 km, y = 100 km


def test_write_scenario_3d(tmp_path):
    '''Files of a 3D scenario: the fields of the cross-section extruded along y and param.txt of 3D.'''
    from tapioca.inputs.svg import write_scenario_3d
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="0" width="20" height="400"/>',
               setup_extra="Ly = 400 km\ndy = 50 km\nregime = rifting\nvelocity = 1 cm/yr")
    out = tmp_path / "inputs"
    with quiet():
        scenario = SVGScenario(svg, section=True, dx=20, dz=10, asthenosphere_label="mantle", verbose=False)
        model = write_scenario_3d(svg, out, scenario=scenario, plots=False, scripts=False, zip_inputs=False,
                                  verbose=False)
    Nx, Ny, Nz = model.Nx, model.Ny, scenario.Nz
    params = dict(line.split("#")[0].split("=", 1) for line in (out / "param.txt").read_text().splitlines()
                  if "=" in line and not line.startswith("#"))
    params = {k.strip(): v.strip() for k, v in params.items()}
    assert params["dimensions"] == "3" and int(params["ny"]) == Ny and float(params["ly"]) == 400e3
    assert int(params["n_interfaces"]) == len(model.layers) - 1
    assert params["front_normal_velocity"] == "fixed" and params["back_tangential_velocity"] == "free"
    T = np.loadtxt(out / "input_temperature_0.txt").reshape(Nz, Ny, Nx)
    assert np.allclose(T, T[:, :1, :])  # the same in every y
    V = np.loadtxt(out / "input_velocity_0.txt").reshape(Nz, Ny, Nx, 3)
    assert np.allclose(V[..., 1], 0) and np.abs(V[..., 0]).max() > 0 and np.allclose(V, V[:, :1])
    assert np.loadtxt(out / "interfaces.txt", skiprows=13).shape == (Nx * Ny, len(model.layers) - 1)
    assert not (out / "vel_bc.txt").exists()
    # denok of 2D scaled by dz**2 (dz = 10 km): 1e-14 * 1e8
    assert np.isclose(float(params["denok"]), 1e-14 * scenario.dz**2) and np.isclose(float(params["denok"]), 1e-6)


def test_write_scenario_3d_denok_given(tmp_path):
    '''A denok given as a keyword argument is written as it is, without the scaling by dz**2.'''
    from tapioca.inputs.svg import write_scenario_3d
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="0" width="20" height="400"/>',
               setup_extra="Ly = 400 km\ndy = 50 km\nregime = rifting\nvelocity = 1 cm/yr")
    out = tmp_path / "inputs"
    with quiet():
        scenario = SVGScenario(svg, section=True, dx=20, dz=10, asthenosphere_label="mantle", verbose=False)
        write_scenario_3d(svg, out, scenario=scenario, plots=False, scripts=False, zip_inputs=False,
                          verbose=False, denok=3e-9)
    params = {k.strip(): v.split("#")[0].strip() for k, v in (line.split("=", 1) for line in
              (out / "param.txt").read_text().splitlines() if "=" in line and not line.startswith("#"))}
    assert float(params["denok"]) == 3e-9


def test_write_scenario_3d_zero_thickness_layers(tmp_path):
    '''The basalt of magmatism_extraction (zero thickness, top of the solid layers) is in the 3D stack too.'''
    from tapioca.inputs.svg import write_scenario_3d
    svg = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="0" width="20" height="400"/>',
               setup_extra="Ly = 400 km\ndy = 50 km\nregime = rifting\nmagmatism = on\nmagmatism_extraction = on")
    out = tmp_path / "inputs"
    with quiet():
        scenario = SVGScenario(svg, section=True, dx=20, dz=10, asthenosphere_label="mantle", verbose=False)
        model = write_scenario_3d(svg, out, scenario=scenario, plots=False, scripts=False, zip_inputs=False,
                                  verbose=False)
    labels = [layer.layer_label for layer in model.layers]
    assert labels[-2:] == ["basalt", "air"] and labels.count("weak_seed") == 1
    basalt = model.layers[-2]
    assert np.allclose(basalt.interface, model.layers[-1].interface)  # zero thickness
    params = {k.strip(): v.split("#")[0].strip() for k, v in (line.split("=", 1) for line in
              (out / "param.txt").read_text().splitlines() if "=" in line and not line.startswith("#"))}
    assert int(params["magmatic_layer"]) == len(labels) - 2
    assert int(params["n_interfaces"]) == len(labels) - 1


def test_write_scenario_3d_temperature_per_row(tmp_path):
    '''
    The temperature follows the lithosphere of each row: a body with the material of the asthenosphere (the hot
    mantle below a ridge axis) placed at x = 200 km for y < 200 km and at x = 600 km for y > 200 km moves the LAB;
    a plume template with dT = 200 oC (Gaussian) heats the base.
    '''
    from tapioca.inputs.svg import write_scenario_3d
    mantle = "<desc>dry olivine\nC = 1\nrho = 3300\nH = 0</desc>"
    ridge = f'<rect id="ridge" inkscape:label="ridge" x="180" y="15" width="40" height="25" style="fill:#f00">{mantle}</rect>'
    plume = f'<rect id="tp" inkscape:label="plume" x="900" y="0" width="10" height="10">{mantle}</rect>'
    shapes = ('<rect id="r1" inkscape:label="ridge" x="180" y="200" width="40" height="200"/>'
              '<rect id="r2" inkscape:label="ridge" x="580" y="0" width="40" height="200"/>'
              '<circle id="p1" inkscape:label="plume" cx="600" cy="300" r="50">'
              '<desc>depth = 140 km\nh = 50 km\ndT = 200 oC\ndT_profile = gaussian</desc></circle>'
              '<path id="w1" inkscape:label="weak_seed" d="M 200,200 H 600" style="fill:none;stroke:#000;stroke-width:20">'
              '<desc>depth = 0 km\nh = 20 km</desc></path>')
    seed = ('<rect id="ts" inkscape:label="weak_seed" x="900" y="20" width="10" height="5">'
            '<desc>wet quartz\nC = 0.1\nrho = 2800\nH = 0</desc></rect>')
    svg = _svg(tmp_path, shapes, section_seed=False, templates=ridge + plume + seed,
               setup_extra="Ly = 400 km\ndy = 20 km\ndz = 5 km\nregime = rifting\nvelocity = 1 cm/yr")
    out = tmp_path / "inputs"
    with quiet():
        scenario = SVGScenario(svg, section=True, asthenosphere_label="mantle", verbose=False)
        model = write_scenario_3d(svg, out, scenario=scenario, plots=False, scripts=False, zip_inputs=False,
                                  verbose=False)
    Nx, Ny, Nz = model.Nx, model.Ny, scenario.Nz
    T = np.loadtxt(out / "input_temperature_0.txt").reshape(Nz, Ny, Nx)
    depth = np.linspace(model.Lz, 0, Nz) / 1e3
    k = int(np.argmin(abs(depth - 30)))  # 20 km below the surface (10 km of air)
    i = lambda x: int(np.argmin(abs(model.x / 1e3 - x)))
    j = lambda y: int(np.argmin(abs(model.y / 1e3 - y)))
    assert T[k, j(0), i(200)] > T[k, j(0), i(600)] + 200     # ridge at x = 200 km in the south
    assert T[k, j(400), i(600)] > T[k, j(400), i(200)] + 200  # and at x = 600 km in the north
    # the row y = 0 is the cross-section of the SVG
    assert np.allclose(T[:, 0, :], scenario.T, atol=1e-6)
    # plume: +200 oC at its centre (base of the domain), nothing far from it
    base = T[0] - T[0, j(390), i(20)]
    assert abs(base[j(100), i(600)] - 200) < 1 and abs(base[j(100), i(300)]) < 1e-6
    assert 0 < base[j(140), i(600)] < 100  # Gaussian: r = 40 km of R = 50 km
    # the weak seed of the transform: top at the surface (depth = 0 km)
    top, bottom = _seed(model, 400, 200)
    assert (top, bottom) == (10.0, 30.0)


def test_map_depth_zero_and_dT_errors(tmp_path):
    '''depth = 0 km is the surface; negative depths and unknown dT profiles are refused.'''
    from tapioca.inputs.svg.map_view import _parse_map_description
    assert _parse_map_description("depth = 0 km", "w")["depth"] == 0.0
    assert _parse_map_description("dT = 150", "w")["dT"] == 150.0
    with pytest.raises(SVGInputError, match="zero"):
        _parse_map_description("depth = -5 km", "w")
    with pytest.raises(SVGInputError, match="dT_profile"):
        _parse_map_description("dT = 100 oC\ndT_profile = cone", "w")


def test_ellipsoid_body(tmp_path):
    '''shape = ellipsoid: the thickness of a template follows an ellipsoid; only templates can have it.'''
    mantle = "<desc>dry olivine\nC = 1\nrho = 3300\nH = 0</desc>"
    plume = f'<ellipse id="tp" inkscape:label="plume" cx="900" cy="50" rx="20" ry="10">{mantle}</ellipse>'
    shapes = ('<circle id="p1" inkscape:label="plume" cx="400" cy="200" r="100">'
              '<desc>depth = 90 km\nh = 80 km\nshape = ellipsoid</desc></circle>')
    svg = _svg(tmp_path, shapes, section_seed=False, templates=plume,
               setup_extra="Ly = 400 km\ndy = 10 km\ndz = 5 km")
    model = _model(svg, Nx=81, Ny=41)
    top, base = _seed(model, 400, 200, "plume")   # centre: 10 km of air + 90 + 40 = 140 km, semi-axis 40 km
    assert (top, base) == (100.0, 180.0)
    top, base = _seed(model, 460, 200, "plume")   # rho = 0.6: half thickness 40 * 0.8 = 32 km
    assert (top, base) == (108.0, 172.0)
    top, base = _seed(model, 400, 280, "plume")   # rho = 0.8: 40 * 0.6 = 24 km
    assert (top, base) == (116.0, 164.0)
    bad = _svg(tmp_path, '<rect id="s1" inkscape:label="weak_seed" x="380" y="0" width="20" height="400">'
                         '<desc>shape = ellipsoid</desc></rect>')
    with pytest.raises(SVGInputError, match="templates"):
        _model(bad)


def test_write_preview_3d(tmp_path):
    '''The 3D preview is a single HTML page with the units (and the temperature, when given) embedded.'''
    import base64, json, re
    from tapioca.inputs.svg import write_preview_3d
    model = _model(Nx=81, Ny=31)
    Nz = 31
    T = np.linspace(1500, 0, Nz)[:, None, None] * np.ones((Nz, model.Ny, model.Nx))
    fname = write_preview_3d(model, tmp_path / "preview_3d.html", T=T, facts=[("Experiment", "rifting")])
    html = open(fname).read()
    assert "/*DATA*/" not in html
    data = json.loads(re.search(r"const D = (\{.*?\});\n", html).group(1))
    assert (data["nx"], data["ny"], data["nz"]) == (81, 31, 31)
    units = np.frombuffer(base64.b64decode(data["units"]), dtype=np.uint8).reshape(31, 31, 81)
    labels = [layer["label"] for layer in data["layers"]]
    assert labels[units[0, 0, 0]] == "air" and labels[units[-1, 0, 0]] != "air"  # top row first
    assert data["views"][0][1] == 0.0 and any("weak_seed" in v[0] for v in data["views"])
    T_page = np.frombuffer(base64.b64decode(data["T"]), dtype="<u2").reshape(31, 31, 81)
    assert T_page[0, 0, 0] == 0 and T_page[-1, 0, 0] == 1500
    no_T = write_preview_3d(model, tmp_path / "units_only.html")
    assert '"T":null' in open(no_T).read()


def test_highlighted_layers(tmp_path):
    '''Lithospheric mantle present in part of the domain (a craton) is highlighted; uniform layers are not.'''
    from tapioca.inputs.svg import highlighted_layers
    craton = ('<rect id="cr" inkscape:label="craton" x="0" y="40" width="800" height="100" style="fill:#a3b391">'
              '<desc>dry olivine\nC = 1\nrho = 3330\nH = 0</desc></rect>'
              '<rect id="gap" inkscape:label="gap" x="300" y="40" width="200" height="100" style="fill:#cfe2cd">'
              '<desc>dry olivine\nC = 1\nrho = 3300\nH = 0</desc></rect>')
    svg = _svg(tmp_path, '<rect id="g1" inkscape:label="gap" x="300" y="200" width="200" height="200"/>',
               section_seed=False, templates=craton)
    model = _model(svg, Nx=81, Ny=21)
    assert highlighted_layers(model, asthenosphere_label="mantle") == ["craton"]
    assert highlighted_layers(model, labels=[]) == []
    assert highlighted_layers(_model()) == []  # rifting_offset_seeds: uniform lithosphere
