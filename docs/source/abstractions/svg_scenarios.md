# SVG Scenarios Architecture

`tapioca.inputs.svg` turns a scenario drawn in an SVG file (SVG 1.1, saved by Inkscape) into the input files of
Mandyoc. It reads the drawing and the settings, and leaves the physics to the generic builders of
`tapioca.inputs`: the SVG code builds the stack of layers, and `MandyocBuilder`, `TemperatureFieldBuilder` and
`VelocityFieldBuilder` build the fields and export the files.

## 1. Class Architecture

`SVGScenario` extends the mixins of the generic inputs (`SVGChecks` for the checks of the parameters,
`VerboseExtension` for the prints) and composes the generic builders. The reader is a module of functions that
returns the stack of layers (`MandyocLayer`), whose materials come from `LithologicalUnit`.

```mermaid
classDiagram
    %% Mixins of tapioca.inputs
    class VerboseExtension {
        <<Mixin>>
        +bool verbose
        +_print_verbose(message)
    }
    class InputChecks {
        <<Mixin>>
        +error = InputError
        +_check_choice()
        +_check_on_off()
        +_check_number()
        +_check_path()
        +_check_keys()
        +_check_domain()
    }
    class SVGChecks {
        +error = SVGInputError
        +_check_setup()
        +_check_layers()
        +_check_experiment()
    }
    InputChecks <|-- SVGChecks

    %% SVG scenario
    class SVGScenario {
        +list layers
        +MandyocBuilder builder
        +TemperatureFieldBuilder temperature_builder
        +VelocityFieldBuilder velocity_builder
        +build_temperature()
        +build_velocity()
        +parameters()
        +write_all()
        +plot_setup()
    }
    SVGChecks <|-- SVGScenario
    VerboseExtension <|-- SVGScenario

    %% Reader (module of functions)
    class reader {
        <<module>>
        +read_setup(svg)
        +read_units(svg)
        +layers_from_svg(svg, Lx, Lz, Nx)
        +layers_to_builder(layers, Lx, Lz, Nz)
        +write_interfaces(layers, Lx, Lz, fname)
    }
    class MandyocLayer {
        +str layer_label
        +LithologicalUnit rheology
        +ndarray interface
        +material() dict
    }
    class LithologicalUnit {
        +str name
        +dict params
    }
    reader ..> MandyocLayer : creates
    MandyocLayer --> LithologicalUnit
    SVGScenario ..> reader : uses

    %% Generic builders
    class MandyocBuilder {
        +DataTree DTree
        +create_interface()
        +create_materials_fields()
        +set_params()
        +export_interfaces()
        +export_field()
    }
    class TemperatureFieldBuilder {
        +DataArray temperature
        +apply_linear_temperature()
        +solve_heat_1D()
        +solve_heat_2D()
    }
    class VelocityFieldBuilder {
        +DataTree velocs
        +set_kinematic_regime()
        +conservate_veloc()
    }
    SVGScenario *-- MandyocBuilder
    SVGScenario *-- TemperatureFieldBuilder
    SVGScenario *-- VelocityFieldBuilder
    TemperatureFieldBuilder --> MandyocBuilder : fields
    VelocityFieldBuilder --> MandyocBuilder : fields
```

### Class Responsibilities

*   **`SVGChecks` (extends `InputChecks`, `inputs/checks.py`):** checks the settings and the drawing (setup shape,
    stack of layers, combinations of settings) and raises `SVGInputError` with a message that names the parameter.
*   **`SVGScenario` (`inputs/svg/scenario.py`):** reads the settings (argument > SVG > default), chooses the water and
    magmatic layers, and drives the generic builders: the temperature (`solve_heat_2D` by default, or `solve_heat_1D`,
    changed by the `build_temperature` of the script `custom_temp_field`, e.g. with `add_plume`),
    the velocity of the kinematic regime (`set_kinematic_regime`, or the `build_velocity` of the script
    `custom_veloc_field`) and the files (`write_all`).
*   **`reader` (`inputs/svg/reader.py`):** turns the shapes into a single stack of layers, bottom to top, with the
    depth of the base of each layer in every column, and converts it into the interfaces of a `MandyocBuilder`.
*   **`MandyocLayer` / `LithologicalUnit` (`inputs/svg/materials.py`):** a layer of the stack and its material (the 13
    parameters of `DEFAULT_MATERIAL`, from `DEFAULT_MATERIALS` and the description of the shape).
*   **`MandyocBuilder`, `TemperatureFieldBuilder`, `VelocityFieldBuilder` (`inputs/generic_input_classes.py`):** the
    generic builders, which own the `DataTree` with the interfaces and the fields and export the input files.

---

## 2. From the Drawing to the Input Files

```mermaid
flowchart TD
    SVG["scenario.svg<br/>(SVG 1.1, Inkscape)"]

    subgraph reader["reader.layers_from_svg"]
        SETUP["read_setup<br/>shape labelled setup:<br/>Lx, Lz, dx, dz, settings"]
        UNITS["read_units<br/>label, title, description<br/>of each shape"]
        RASTER["rasterize<br/>unit of each sample point"]
        GAPS["fill_gaps, remove_slivers"]
        STACK["build_stack<br/>one stack for all columns"]
        SCALE["rescale_thickness<br/>h of each unit"]
        LAYERS["MandyocLayer list<br/>(bottom to top, depth of the base)"]
    end

    subgraph scenario["SVGScenario"]
        CHECKS["SVGChecks"]
        EXTRA["water_layer, magmatic_layer<br/>(basalt of zero thickness)"]
        TOB["layers_to_builder"]
    end

    MB["MandyocBuilder<br/>/interfaces, /fields"]
    TB["TemperatureFieldBuilder"]
    VB["VelocityFieldBuilder"]
    FILES["interfaces.txt, param.txt,<br/>input_temperature_0.txt, input_velocity_0.txt,<br/>vel_bc.txt, velz_bc.txt, scale_bcv.txt"]

    SVG --> SETUP --> CHECKS
    SVG --> UNITS --> RASTER --> GAPS --> STACK --> SCALE --> LAYERS
    LAYERS --> CHECKS --> EXTRA --> TOB --> MB
    MB --> TB --> MB
    MB --> VB --> MB
    MB --> FILES
```

### Steps

*   **Shapes to sample points:** `read_units` reads the object properties of each shape (Inkscape: *Object > Object
    Properties*): the first line of the description is the rheology, the next lines are `key = value` (`C`, `rho`
    and `H` are required; `h` is the reference thickness). `rasterize` maps the bounding box of the setup shape to the
    domain and samples the drawing (`Nx` columns, rows of 100 m), painting the shapes in document order as Inkscape
    does (a path with several subpaths keeps its holes, with its `fill-rule`, see `path_contains`); it also keeps the unit painted over (`under`), the host of seeds and basins. `fill_gaps` fills the points
    not covered by any shape and `remove_slivers` removes thin layers left by shapes that overlap a little.
*   **Columns to one stack:** each interface of Mandyoc is a single line `z(x)`, so one stack must fit every column.
    `build_stack` joins the sequences of units of the columns with the shortest common supersequence (`scs`), e.g.
    `[asthenosphere, mantle, crust, air]` and `[asthenosphere, mantle, crust, seed, crust, air]` give the second one,
    with zero thickness for the seed and the upper crust slot where they are absent. Away from a body, its
    interfaces stay flat, so Mandyoc draws a box and not a funnel.
*   **Thickness `h`:** `rescale_thickness` makes the drawing independent of the vertical scale: a unit with `h` is
    stretched by `h / (its most common drawn thickness)`, bodies without `h` follow their host, and bodies with `h`
    get that thickness while their host absorbs the difference. The bottom unit fills the rest of the domain.
*   **Stack to builders:** `layers_to_builder` creates the interfaces of `MandyocBuilder` (see below) and
    `create_materials_fields` fills the material fields; the temperature and velocity builders add their fields.

---

## 3. Conventions

The reader works with depths positive downwards, as the SVG; the generic builders use the convention of Mandyoc:
z positive upwards, from `-Lz` at the base to `0` at the top, and node `(0, 0)` at the bottom-left corner.

```mermaid
flowchart LR
    L["layers[i].interface<br/>depth of the base of layer i (m, down)"] -->|"z = -depth"| I["interface ID i = top of layer i<br/>z = -layers[i+1].interface<br/>ID -1: sticky air"]
    I --> F["/fields: rho, C, H, A, n, Q, V, k, ...<br/>(z, x), row 0 at the base"]
```

*   **Interfaces:** ID `i` is the top of layer `i` and carries its material; ID `-1` is the sticky air.
*   **Surface and LAB:** the surface is the top of the solid layers (the base of the sticky air, or of the water
    when `water_layer` is given). The LAB is found column by column (`SVGScenario._find_lab`): going down from the
    surface, the top of the first asthenosphere slot with some thickness. With one asthenosphere slot (a drawn
    scenario) it is the top of that slot; in a deformed state the asthenosphere may have more than one slot (e.g.
    a lens in the lithospheric mantle), and a lithospheric body inside the asthenosphere stays below the LAB. The
    surface is passed by ID to `TemperatureFieldBuilder`; the LAB is passed as its `z` along `x`.
*   **Without sticky air** (`sticky_air = off`, e.g. the benchmarks of `examples/classical_examples`): the top unit
    drawn is a solid, and `SVGScenario` appends a sticky air of zero thickness at the top of the domain, so the
    stack keeps the sticky air as its top layer (ID `-1`) and the surface is the top of the domain.
*   **Parameters of `param.txt` in the setup shape:** keys of `PARAMS_TYPES` that are not settings of the
    experiment go to `SVGScenario.svg_params` and replace the values of `SVGScenario.parameters`; the keyword
    arguments of `write_all` replace them. `temperature_difference = 0` makes the scenario isothermal (0 oC, no
    solver).
*   **Water and magmatic layers:** chosen by the user (label or ID), never guessed from their position.

---

## 4. Scenarios that start from the final state of a simulation

```mermaid
flowchart LR
    RUN["Mandyoc scenario<br/>lithology.nc, temperature.nc, interfaces.txt"] -->|"tapioca-svg-from-state"| SVG["SVG of the final state<br/>one path per unit<br/>setup: preset_temperature_mode = field"]
    SVG -->|"tapioca-svg"| IN["inputs of the new scenario<br/>geometry of the SVG, 2D temperature of the state"]
    RUN -.->|"temperature.nc"| IN
```

*   **Geometry:** `from_state.state_to_svg` rasterizes the lithology of the state (last time, or `--time`) on cells
    of `--cell` km, removes bodies smaller than `--min-area` and writes one path per unit, with the parameters of
    `interfaces.txt` in its description. The units are labelled from their parameters (`unit_labels`), or with
    `--labels`. A boundary column made only of air (the last column of the `lithology.nc` of `meshes2netcdf.jl`)
    takes the column next to it.
*   **Temperature:** `preset_temperature_mode = field` (setup of the SVG, argument or `--preset-temperature-mode`)
    makes `build_temperature` interpolate the 2D field of `preset_initial_temperature` (at `preset_time`, or the
    last time) on the grid, with 0 oC in the sticky air, without the steady-state solver. The domain must be the
    same as the one of the preliminary scenario. `profile` (the default) keeps the horizontal mean adapted to the
    lithosphere of each column, for a new scenario drawn on any domain.
*   **Not kept:** the accumulated strain and the melt of the state.

---

## 5. 3D scenarios: the map view (proposal)

> **Status:** `tapioca-svg` writes all the input files of a 3D scenario (`map_view.write_scenario_3d`, for Mandyoc
> with `dimensions = 3`, e.g. mandyocjll): the cross-section at y = 0 is built as a 2D scenario
> (`SVGScenario(section=True)`), its velocity is extruded along y (vy = 0), the temperature is solved in each row y
> with the layers of that row (`_temperature_3d`, below), `param.txt` gets
> `dimensions = 3`, `ny`, `ly` and free slip on the front and back faces, and `interfaces.txt` is the 3D one. The
> layers of zero thickness of the cross-section (basalt of `magmatism_extraction`, sediments of `sediment_layer`,
> water) are added to the 3D stack with their IDs. `--dy` changes the resolution along y. `tapioca-svg-interfaces`
> writes only the `interfaces.txt` and the figures. The velocity does not change along y. With the figures,
> `tapioca-svg` writes `preview_3d.html` (`preview_3d.write_preview_3d`): a single page, with no other file, that shows
> the units and the initial temperature in a block cut at a y and a depth that rotates, with the cross-section and the
> map view at the cut and a button per body of the map view (`tapioca-svg-interfaces --plot` writes it with the units
> only, as `<plot>_preview_3d.html`).
> Example: `examples/svg_scenarios_3d/rifting_offset_seeds/rifting_offset_seeds.svg`.

A 3D scenario is drawn as a 2D scenario plus, when needed, a **map view** of the domain. Without the map view, the
cross-section is extruded along y. The map view tells where each body (weak seed, basin, plume...) is in (x, y);
the cross-section keeps giving its material and vertical profile. The cross-section is the cut at y = 0, the
south face of the block, so what is drawn there is what the domain has at y = 0.

| Drawn in | Gives |
|---|---|
| cross-section (`lithologies` layer) | material (description), depth, thickness `h`, shape of the vertical profile |
| map view (`map` layer) | footprint of the body in (x, y); optionally, the depth and thickness of each shape, which replace the ones of the cross-section |

```mermaid
flowchart LR
    SEC["cross-section<br/>body labelled weak_seed:<br/>material, depth, h, profile"]
    MAP["map view<br/>shapes labelled weak_seed:<br/>footprint in (x, y),<br/>optional depth and h"]
    COL["each y: the profile is stretched<br/>onto the x-interval(s) of the footprint"]
    OUT["interfaces z(x, y)"]
    SEC --> COL
    MAP --> COL
    COL --> OUT
```

### Format

*   **Layer:** an Inkscape layer labelled `map`, apart from `lithologies` and `domain`. It may be drawn anywhere on
    the canvas (e.g. below the cross-section). The reader of the cross-section ignores it.
*   **Frame:** a rectangle labelled `plan` in the `map` layer. Its bounding box is mapped to x in [0, Lx] and y in
    [0, Ly], as the `setup` rectangle is mapped to the cross-section, so the drawing may be scaled (e.g.
    `scale(0.5)`). The bottom edge of the frame is y = 0 and the top edge is y = Ly (north up).
*   **Domain:** `Ly` and `dy` go in the description of the `setup` rectangle, with `Lx`, `dx`, `Lz` and `dz`.
*   **x axis:** the same as the one of the cross-section.
*   **Cross-section:** the cut at y = 0 (the bottom edge of the frame), as in the following sketch.

```text
            map view (from above)                 block
   y = Ly  ┌──────────────────────┐          ┌──────────────────────┐
           │            ▌         │         ╱                      ╱│
           │      ▌     ▌         │        ┌──────────────────────┐ │
           │      ▌               │        │  cross-section       │ │
   y = 0   └──────────────────────┘        │  = face at y = 0     │╱
           x = 0               x = Lx      └──────────────────────┘
```

### Rules

*   **Footprint:** a shape of the map view labelled as a body of the cross-section gives the footprint of that body.
    At each y, the profile of the body in the cross-section is stretched along x onto the interval covered by the
    footprint at that y: a rectangular seed stays rectangular, a lens-shaped basin stays lens-shaped, shifted and
    widened.
*   **Section and map view agree at y = 0:** when the footprint reaches y = 0, the body drawn in the cross-section
    should overlap the footprint at y = 0. When it does not, a warning names the body, and the footprint wins.
    When the footprint does not reach y = 0 (a body that starts further north), the body of the cross-section only
    gives the profile, as a template, and there is no warning; drawing it outside the domain, with the templates,
    makes this clear. A template drawn outside the domain has no depth, so each of its shapes in the map view must
    give `depth` (otherwise `SVGInputError`).
*   **Temperature along y:** each row y is solved as the cross-section (steady-state conduction from 0 °C at the
    surface to 1350 °C at the LAB, adiabat below), with the layers of that row; rows with the same layers are solved
    once. The LAB is the top of the first asthenosphere slot below the surface, where the asthenosphere slots are
    the asthenosphere and the bodies with its material (`reader.asthenosphere_indices`). So the hot mantle below a
    ridge axis, drawn as a body with the description of the asthenosphere, can be placed in the map view: ridge
    segments offset by a transform fault get their own thermal structure (example: `rft_transform`, after Zhang et
    al., 2026). Scenarios whose temperature is not solved from the layers (preset, `custom_temp_field`, isothermal)
    keep the temperature of the cross-section, extruded along y.
*   **Excess temperature of a body:** a shape of the map view may give `dT = 200 oC`, added to the initial
    temperature in the body (e.g. a mantle plume, a body with the material of the asthenosphere: a passive tracer
    whose buoyancy is thermal). With `dT_profile = gaussian` the excess is `dT exp(-(r / (R / 2.35))^2)`, with r the
    distance to the centre of the footprint and R its radius (of the circle of the same area); the default is
    `uniform`. A body that reaches the base keeps its excess there with `bottom_temperature = fixed`.
*   **Ellipsoidal bodies:** `shape = ellipsoid` in a shape of the map view (a template, drawn outside the domain)
    makes the body an ellipsoid instead of a box: horizontal semi-axes from the bounding box of the footprint (a
    circle or an ellipse aligned with x and y), vertical semi-axis h / 2, centre h / 2 below `depth`. A part below
    the base of the domain is cut. With `dT_profile = gaussian` the excess of temperature is an ellipsoidal
    Gaussian, `dT exp(-(2.35 rho)^2)`, with rho = 1 on the ellipsoid.
*   **Depth and thickness of each shape:** the description of a shape of the map view may give
    `depth = ... km` (0 is the surface), the depth of the top of the body below the surface (the top of the solid layers, the base of
    the sticky air or of the water), and `h = ... km`, its thickness. They hold for the whole shape and replace the
    values of the cross-section, so two segments of the same seed may be at different depths. Without them, the
    shape takes the depth and thickness that the body has in the cross-section at y = 0 (after `rescale_thickness`).
    A body moved to another depth may sit in another host (e.g. a seed raised from the lower to the upper crust):
    the stack is built from the columns of every (x, y), so it holds both hosts, and the host is the unit painted
    under the body at its new depth.
*   **Several shapes with the same label:** the footprint is their union (e.g. overlapping rift segments). Where the
    footprint covers more than one interval at a given y, each interval gets the profile.
*   **Footprint short of a side:** a footprint whose south (north) end is within 2% of Ly (`FULL_WIDTH_TOL`) of
    the south (north) side of the domain reaches that side, with a message, as the layers drawn a little short of
    the sides of the cross-section are stretched to them: the rows of nodes between its end and the side take the x
    interval of its last row. A seed rotated in Inkscape, whose ends are oblique, still goes from y = 0 to Ly.
*   **Lines:** a shape without fill and with a stroke (a line drawn with the pen of Inkscape) is the band of its
    stroke: the footprint has the width of the stroke.
*   **No footprint:** the body is extruded along the whole y (the 2D scenario, unchanged).
*   **Bodies only:** only units that do not cover the whole width of the cross-section may have a footprint. A
    continuous layer (e.g. `upper_crust`) in the map view raises `SVGInputError`; changes of the continuous layers
    along y are the job of key cross-sections (to be proposed).
*   **Label without a body in the cross-section:** raises `SVGInputError` naming the label, since there is no
    vertical profile to place.
*   **Materials:** the material comes from the cross-section only. The description of a shape of the map view
    accepts only `depth`, `h` (and later `taper`); any other key raises `SVGInputError`.
*   **Outside the footprint:** the host of the body (`under`) fills its place, as the zero thickness of the slots
    of the stack already does.
*   **Ends of the footprint:** abrupt. An optional `taper = ... km` in the description of a shape of the map view,
    tapering the thickness at the ends, may be added later.

### Implementation (`map_view.layers3d_from_svg`)

```mermaid
flowchart TD
    SVG["scenario_3d.svg"]
    SEC["layers_from_svg<br/>cross-section with every body<br/>(profiles, scaling of h)"]
    BG["layers_from_svg(exclude=bodies of the map)<br/>background, extruded along y"]
    MAP["read_map<br/>footprints in (x, y), depth, h"]
    ROWS["each row y: background grid (depth, x)<br/>+ profiles painted on the footprints"]
    STACK["column_runs of every column of every row<br/>stack_from_columns(row = Nx)"]
    OUT["Layers3D: interfaces (Ny, Nx)<br/>write_interfaces_3d, plot_setup_3d"]
    SVG --> SEC --> ROWS
    SVG --> BG --> ROWS
    SVG --> MAP --> ROWS
    ROWS --> STACK --> OUT
```

*   **Cross-section and background:** the cross-section is read twice by `layers_from_svg`: with every body (their
    profiles, after the scaling of `h`) and without the bodies of the map view (`exclude`), which gives the
    background: the units under those bodies take their place, as if they were not drawn.
*   **Rows:** each row y starts from the grid of units of the background (depth, x). Each footprint paints its
    body on the intervals it covers in that row: the profile of the cross-section is stretched along x and, with
    `depth` or `h`, moved to `depth` below the surface (the base of the sticky air, when the top unit is air) and
    scaled to `h`. A node on the edge of a footprint belongs to it on its west and south edges (and on the sides
    of the domain), so a footprint from x1 to x2 takes the nodes in [x1, x2).
*   **Stack:** `build_stack` is split into `column_runs` (the runs of units of each column) and
    `stack_from_columns` (one stack for all the columns): the columns of every row give one stack, with
    interfaces z(x, y). A seed raised from the lower to the upper crust gets the slots of both hosts.
*   **interfaces.txt:** the 13 parameters of the layers, then one line per node, x fastest and then y (node
    `j * Nx + i`), as Mandyoc reads it with `dimensions = 3`. `param.txt` needs `dimensions = 3`, `ny`, `ly` and
    `n_interfaces`, which `tapioca-svg-interfaces` prints.

### Numerical setup figure

`plot_setup_3d` puts side by side (a) the 3D domain, with the layers on its faces (the face at y = 0, outlined in
blue, is the cross-section drawn in the SVG), the bodies of the map view as prisms and the depth of each one below
the surface, and (b) the numerical setup of the cross-section at y = 0, as in a 2D scenario
(`SVGScenario.plot_setup`: layers and their properties, weak seed, temperature and yield strength profiles,
friction angle and velocity boundary conditions). (b) comes from `SVGScenario(svg, section=True)`, the cross-section
as drawn, without the map view; without the settings of the experiment it shows only the layers.
`plot_map_view` draws the map view with the footprints and cross-sections at y = 0, Ly / 2 and Ly (`sections`
chooses other y), from the unit of each point, so layers of zero thickness do not leave lines.

```bash
tapioca-svg-interfaces rifting_offset_seeds.svg -o interfaces.txt --plot numerical_setup.png
# numerical_setup.png (3D block and cross-section) and numerical_setup_map.png (map view and cross-sections)
```

### Alternative not chosen: mask

The map view could instead be a mask: the body stays where it is in the cross-section and only exists at the
(x, y) covered by the map view. It is simpler to build, but offset segments would need a seed drawn wide enough to
cover all of them in the cross-section. The footprint keeps the map view as the only place that gives positions.
