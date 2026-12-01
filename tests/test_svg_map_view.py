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
     "only accepts depth and h"),
    ('<rect id="s1" inkscape:label="weak_seed" x="0" y="0" width="100" height="100"><desc>wet quartz</desc></rect>',
     "only accepts depth and h"),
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
