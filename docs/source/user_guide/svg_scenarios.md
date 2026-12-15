# Scenarios from SVG files

The geometry of a Mandyoc scenario can be drawn in an SVG file (e.g. in [Inkscape](https://inkscape.org))
and turned into the input files of Mandyoc with `tapioca.inputs.svg`:

```bash
tapioca-svg scenario.svg -o my_scenario
```

or, in Python:

```python
from tapioca.inputs.svg import SVGScenario
SVGScenario("scenario.svg").write_all("my_scenario")
```

The SVG must be an SVG 1.1 file saved by Inkscape (tested with Inkscape 1.4.4): tapioca reads the object
properties of Inkscape (label, title and description) and the shapes with `svgelements`, so curves,
transforms and groups may be used. A file that declares another SVG version, or that was saved by another
version of Inkscape, is read with a warning: check the layers (e.g. with `tapioca-svg-interfaces --plot`), since
a new version could change how the drawing is stored. The versions of the file are recorded in
`infos_<folder>.txt`.

The output folder receives `interfaces.txt`, `param.txt`, `input_temperature_0.txt`,
`input_velocity_0.txt`, `vel_bc.txt`, `velz_bc.txt`, `scale_bcv.txt` (accordion), `infos_<folder>.txt`,
a copy of the SVG and the figures `numerical_setup.png` and `initial_temperature.png`.
Examples are in `examples/svg_scenarios`.

It also receives the scripts to run the scenario (`--no-scripts` skips them):

- `run_linux.sh`, `run_mac.sh` or `run_hypatia.sh` (`--system`, default: the system that runs tapioca; see
  [Hypatia](#run-on-hypatia) below): runs Mandyoc with
  `$PETSC_DIR/$PETSC_ARCH/bin/mpirun` and then moves the outputs to one folder per variable with
  `0_organize_outputs.sh`. On the Mac, `caffeinate` keeps the computer awake during the run. `PETSC_DIR`,
  `PETSC_ARCH` and `MANDYOC` (the executable) set in the environment override the values of the script;
  `--ncores` and `--mandyoc-options` set the number of MPI processes and the options of Mandyoc. Each MPI process
  uses one OpenMP thread (`OMP_NUM_THREADS=1`, unless it is set): with the PETSc of conda, more threads make the run
  several times slower. After the run,
  the script post-processes the scenario (`--no-post-processing` skips it):
  1. creates the `.nc` files with `meshes2netcdf.jl` and, if there is a `steps/` folder, `particles2netcdf.jl` with
     the last step as reference step (`julia -t <ncores>`);
     if the outputs are Zarr stores (`zarr_output = True` in `param.txt`: one `<variable>.zarr` per variable, as in
     mandyocjll), it creates the same files with `src/postrunning/zarr2netcdf.py` instead; if Mandyoc already wrote the `.nc` files (`netcdf_output = True`), that script only writes `times.csv`;
  2. makes the snapshots (`plot_snapshots.py`) and the frames and the video (`frames_generator.py`) of the
     scenario with the scripts of [post_processing](https://github.com/jopmas/post_processing), if
     `lithology.nc` was created (`export_lithology = True`);
  3. zips the inputs and the outputs with `zipper.sh`;
  4. removes the folders of the text outputs (`time/`, `density/`, `lithos/`, `steps/`, ...) and the
     `bc_velocity_*.txt` files, only if the zip is not damaged (`unzip -t`) and has all of them. The inputs, the
     `.nc` files and the figures are kept.

  The lists of files are built with `find` and passed through files (`zip -@`, `comm`), never on the command line,
  so a scenario with many outputs does not give the error *argument list too long*. tapioca and post_processing
  are read from `~/opt/tapioca` and `~/opt/post_processing`, or from the variables `TAPIOCA_DIR` and
  `POST_PROCESSING_DIR` (given when the script is written or when it runs); `JULIA` and `PYTHON` set the
  executables (default: `julia` and `python`, so activate the `tapioca` environment before running). A step whose
  script is not found is skipped with a message;
- `0_organize_outputs.sh`: copy of `src/postrunning/0_organize_outputs.sh`;
- `zipper.sh`: zips the inputs and the outputs in `<folder>.zip`, skipping the files already in the zip,
  so it can be run again to add new outputs.

The scripts may call mandyocjll instead of Mandyoc (see [below](#run-with-mandyocjll)).


(run-with-mandyocjll)=
## Run with mandyocjll

`code = mandyocjll` in the `setup` shape (or `--code mandyocjll`, which overrides it) writes run scripts that call
mandyocjll, the port of Mandyoc to Julia, instead of Mandyoc, for any `--system` (`run_linux.sh`, `run_mac.sh` or
`run_hypatia.sh`):

```bash
tapioca-svg rifting.svg -o rifting --code mandyocjll --system mac --mandyoc-options="-seed 0,5 -strain_seed 0.0,1.0"
```

- the script runs `$MANDYOCJLL -n <ncores>` (default: `$HOME/opt/mandyocjll/bin/mandyocjll`), which starts the MPI
  processes itself, with the MPI it uses; on Hypatia, `mpirun -n <ncores> --map-by :OVERSUBSCRIBE $MANDYOCJLL`, with the
  `mpirun` of the `openmpi` module, since OpenMPI refuses the `mpiexec` started inside a SLURM job. PETSc is the one of its `LocalPreferences.toml`, so `PETSC_DIR` and
  `PETSC_ARCH` are not used;
- the outputs are one `.zarr` per variable, so there is no `0_organize_outputs.sh`. The post-processing creates the
  `.nc` files with `tools/zarr2nc.py` of mandyocjll, makes the snapshots and the video and zips the scenario; the
  `.zarr` outputs are kept. If the run fails, the script stops before it;
- the input files are the same for both codes. mandyocjll does not have every option of Mandyoc: tapioca
  would warn about the options of the scenario that mandyocjll does not have (none today).


(run-on-hypatia)=
## Run on Hypatia

`--system hypatia` writes `run_hypatia.sh`, a SLURM job for Hypatia, the cluster of the group, which can be written
on any computer (e.g. the Mac) and submitted on the cluster with `sbatch run_hypatia.sh`:

```bash
tapioca-svg compression.svg -o compression --system hypatia --mail-user name@usp.br
```

- the job asks for `--ncores` MPI processes (default: 48) in one node, with the quality of service, the time limit
  and the modules of `tapioca.inputs.svg._variables.HYPATIA`, and runs Mandyoc with the `mpirun` of the `openmpi`
  module (`--map-by :OVERSUBSCRIBE`); the number of processes of the run is `SLURM_NTASKS`;
- `--job-name` names the job (default: `svg-<folder>`); `--mail-user` (or the variable `TAPIOCA_MAIL_USER`, set
  when the script is written) receives the messages of the job (beginning, end and failure), which are not sent
  without it;
- the paths are those of the cluster, not of the computer that writes the script: `$HOME/opt/petsc` with the
  PETSc arch of `HYPATIA`, `$HOME/opt/mandyoc/bin/mandyoc`, `$HOME/opt/tapioca` and `$HOME/opt/post_processing`.
  `PETSC_ARCH` is written as a fixed value (`PETSC_ARCH='optimized-v3.24.1-mpich'`), so a `PETSC_ARCH` of the
  environment of the job does not change it;
- before the post-processing, the job activates the conda environment `tapioca` (`CONDA_ENV` overrides it).
## Units of rock

Each filled shape is a body of rock described by its object properties (Inkscape: *Object > Object Properties*):

- **Label**: name of the unit (`layer_label`). Shapes with the same label are the same unit.
- **Title**: name of the unit in the legend of the figures (optional).
- **Description**: the rheology in the first line, a material of `tapioca.DEFAULT_MATERIALS` (`wet olivine`,
  `dry olivine`, `wet quartz`, `wet anorthite`, `linear salt`, `dry quartz`, `basalt`, `plagioclase` or `air`)
  and the properties in the next lines:

```
wet quartz
C = 1.0
rho = 2800.0
H = 0.19e-6 / 2800.0
h = 10 km
```

`C` (viscosity scale factor), `rho` (density) and `H` (radiogenic heat production, W/kg) are required.
`k`, `weakening_seed`, `cohesion_min`, `cohesion_max`, `friction_angle_min` and `friction_angle_max` are also
accepted and, like `A`, `n`, `Q` and `V`, take the values of the rheology when they are not given:
`interfaces.txt` has the 13 parameters of `tapioca.DEFAULT_MATERIAL`. The keys are those of
`DEFAULT_MATERIAL` (`rho`, `C`, `H`, ...); their names in `tapioca.INTERFACES_PARAMETERS` (`density`,
`scale_factor`, `radiogenic_heat`, `thermal_diffusivity`, `weak_seed_strain`, ...) are also accepted.
`A`, `n`, `Q` and `V` are optional and override the values of the rheology in `DEFAULT_MATERIALS` (the
examples in `examples/svg_scenarios` give them, to keep the flow laws used before the materials were unified). A shape without description
inherits the one of the group (e.g. an Inkscape layer) that contains it; shapes without any description
(annotations, arrows) are ignored. The fill colour is used in the figures.

Shapes are painted in document order, as Inkscape renders them: a simple way to draw is a rectangle of
asthenosphere over the whole domain and the other units on top of it. Two labels are special:
`asthenosphere` (the bottom unit) and `weak_seed` (weak zones, which receive an initial strain of 1.0:
`weakening_seed = 1` in `interfaces.txt`, unless another value is given in the description).
The top unit must be the sticky air.

The shapes do not need to fill the setup shape exactly: points not covered by any unit (thin gaps between
shapes, shapes that stop short of the sides, the top or the bottom of the domain) take the unit of the
nearest covered point, first along the same depth and then, for depths without any unit, along the same
column. A warning gives the number of points filled and the largest distance, so that a forgotten shape
is not filled silently.

Shapes that overlap a little also leave thin layers: a crust drawn a bit below the base of the air leaves
a thin layer of the mantle painted under it, between the air and the crust. A layer of the stack thinner
than `min_thickness` (default 1 km) in every column is removed, and takes the unit right below it, when
its unit is thicker elsewhere. Units thin everywhere (e.g. a 1 km decollement) and the thin ends of thick
layers are kept. A warning lists the removed layers; set `min_thickness = 0 km` in the description of the
setup shape (or `--min-thickness 0`) to keep them.

## Thickness of the units (`h`)

The drawing does not need to be in vertical scale: `h` gives the reference thickness of a unit.

- **Layers** (units that reach both sides of the domain): their most common drawn thickness becomes `h`
  and the same factor is applied in every column, so thinned regions keep their drawn proportion.
- **Bodies** (seeds, basins, weak zones, keels, ...): without `h` they follow the scaling of the unit
  they are drawn over; with `h` they get that thickness and the unit around them absorbs the difference.
- The **bottom unit** (asthenosphere) fills the rest of the domain, so it can not have `h`.

## Domain and numerical experiment

A shape labelled `setup` (e.g. a rectangle without fill in its own Inkscape layer, named `domain` in the
examples, with the units in the layer `lithologies`) gives the model domain:
its bounding box is mapped to the domain and its description gives the dimensions, the resolution and,
optionally, the numerical experiment:

```
Lx = 1600 km
Lz = 400 km
dx = 2 km
dz = 2 km
regime = accordion
velocity = 1 cm/yr
moving_boundary = right
quiescence_time = 0 Myr
time_max = 500 Myr
magmatism = off
magmatism_extraction = off
magmatism_Ts0 = 1080
heat_capacity = 1250
thermal_expansion_coefficient = 3.28e-5
gravity_acceleration = 10
preset_initial_temperature = ../preliminary
custom_veloc_field = build_veloc.py
custom_temp_field = build_temp.py
code = mandyoc
temperature_solver = 2D
```

Only the shape labelled `setup` is read (older SVGs with a shape labelled `domain` must be renamed).

Every setting can also be given to `SVGScenario` (as a keyword argument, with or without units, e.g.
`SVGScenario("scenario.svg", quiescence_time="0 Myr")`) or on the command line (e.g. `--regime`, `--dx`),
which overrides the SVG. The units are those of `tapioca.UNITS` (km or m; Myr, kyr or yr; cm/yr or mm/yr; oC).
Unknown settings and invalid values are errors (`SVGInputError`). The thermal settings may also be given to
`write_all` (e.g. `scenario.write_all("my_scenario", heat_capacity=700)`), but a value different from the one of
an initial temperature already built is an error. On the command line they accept hyphens or underscores, with the
value after a space or `=` (`--heat-capacity 700`, `--heat_capacity=700`). Defaults:

| Setting | Default | |
|---|---|---|
| `regime` | `rifting` | `rifting` (extension), `compression` (convergence), `accordion` or `quiescence` |
| `velocity` | 1 cm/yr | velocity of the moving boundary (with `symmetric`, the sum of both boundaries) |
| `moving_boundary` | `right` | `left`, `right` or `symmetric` (both boundaries) |
| `quiescence_time` | 0 Myr | accordion and quiescence regimes |
| `time_max` | 60 Myr | rifting and compression; accordion: end of the second extension; quiescence: `quiescence_time` (or 1000 Myr) |
| `magmatism`, `magmatism_extraction` | `off` | with both `on`, a basalt layer receives the extracted melt (see below) |
| `magmatism_Ts0` | 1080 °C | |
| `heat_capacity` | 1250 J/kg/K | plain number; used in `param.txt` and in the initial temperature |
| `thermal_expansion_coefficient` | 3.28e-5 1/K | plain number; used in `param.txt` and in the initial temperature |
| `gravity_acceleration` | 10 m/s² | plain positive number; used in `param.txt`, in the initial temperature and in the yield strength envelopes |
| `magmatic_layer` | basalt at the top | label (or ID from the bottom) of the layer that receives the extracted melt |
| `water_layer` | none | label (or ID) of the unit drawn as water, right below the sticky air |
| `preset_initial_temperature` | none | folder of a preliminary scenario (see below) |
| `custom_veloc_field` | none | Python script that builds the velocity field instead of the kinematic regime (see below) |
| `custom_temp_field` | none | Python script that changes the initial temperature, e.g. a plume or a hot base (see below) |
| `code` | `mandyoc` | code that the run script calls: `mandyoc` or `mandyocjll` (see [above](#run-with-mandyocjll)) |
| `temperature_solver` | `2D` | `2D` or `columns` (see below) |
| `min_thickness` | 1 km | thin layers left by overlapping shapes (see above); `0 km` keeps them |

The accordion regime (as in the M300 experiments) scales the boundary velocity in time (`scale_bcv.txt`):
extension until 25 Myr, convergence until 75 Myr, quiescence during `quiescence_time` and extension again.

In the rifting and accordion regimes, the velocity is constant from the surface down to 20 km below the
thickest lithosphere of the domain; in the compression regime, down to 20 km below the lithosphere at the
moving boundary (e.g. an oceanic plate pushed towards a continent), and the opposite boundary is fixed.

With `moving_boundary = symmetric`, the reference frame is at the centre of the domain: both boundaries move
with `velocity`/2 (outwards in rifting and accordion, inwards in compression), each with its own return flow
below the constant velocity, so that the integral of the inflow is zero on each boundary. In compression, the
constant velocity goes down to 20 km below the thickest lithosphere of the two boundaries. The profiles are set by
`VelocityFieldBuilder.set_kinematic_regime`.

### Custom velocity field

`custom_veloc_field` replaces the velocity of the kinematic regime with a Python script (a relative path in the SVG
is relative to the folder of the SVG; on the command line, `--custom-veloc-field`). The script defines
`build_velocity(scenario)`, which sets the velocity at the boundaries of a
`VelocityFieldBuilder(scenario.builder, units='cm/y')` and returns it; tapioca then creates the fields with
`MandyocBuilder.create_velocity_field`. Optionally, `infos(scenario)` returns lines that describe the field in
`infos_<folder>.txt`. The script has the whole `SVGScenario`: `regime`, `velocity`, `moving_boundary`, `fac_air`,
`surface_id`, `thickness_litho`, `builder`, etc.

The net flux through the boundaries must be zero (e.g. with `conservate_veloc`); otherwise tapioca prints a warning.
The script is copied to the folder of the scenario and zipped with the inputs. It can not be used with the
quiescence regime, which has no velocity at the boundaries. When the velocity across the base is not zero,
`numerical_setup.png` shows it with vertical lines along the base.

Example: compression with the plate pushed from the left and the inflow leaving through the whole base:

```python
from tapioca._aux_functions import get_interface
from tapioca.inputs.generic_input_classes import VelocityFieldBuilder

def build_velocity(scenario):
    surface = get_interface(scenario.builder.DTree.interfaces.ds, scenario.surface_id)
    z_surf = float(surface.values[0])                 # m, z positive upwards (0 at the top)
    h_const = scenario.thickness_litho[0] + 20.0e3    # lithosphere at the left boundary + 20 km
    v = VelocityFieldBuilder(scenario.builder, units='cm/y')
    v.set_region('left', [z_surf - h_const, z_surf + scenario.fac_air - 1e-6], vx=scenario.velocity)
    v.conservate_veloc('bot')                         # uniform outflow along the base
    return v

def infos(scenario):
    return ['plate pushed from the left, outflow through the base']
```

### Custom temperature field

`custom_temp_field` changes the initial temperature with a Python script (a relative path in the SVG is relative to
the folder of the SVG; on the command line, `--custom-temp-field`). The script defines `build_temperature(scenario)`,
which receives the scenario with its temperature already built (steady-state conduction, preset or isothermal) in
`scenario.temperature_builder`, changes it and returns it; tapioca then creates the field with
`MandyocBuilder.create_temperature_field`. As in `custom_veloc_field`, `infos(scenario)` and
`write_files(scenario, output_dir)` are optional, and the script is copied to the folder of the scenario and zipped
with the inputs. Both scripts may be used together.

`TemperatureFieldBuilder` has three methods for the usual anomalies (z positive upwards: `-Lz` at the base, 0 at the
top of the sticky air); the sticky air is never changed:

| Method | Anomaly |
|---|---|
| `add_thermal_anomaly(dT, x0, z0, rx, rz=None)` | ellipse centred at (x0, z0), e.g. a hot or cold blob |
| `add_plume(dT, x0, z_head, head_radius, head_rz=None, tail_radius=None, z_base=None)` | head centred at (x0, z_head) and a tail from `z_base` (default: the base) up to the head |
| `add_basal_anomaly(dT, thickness, x0=None, width=None)` | hot (or cold) layer at the base, along the whole base or around x0 |

All of them take `shape` (`gaussian`, the default, `cosine`, which is zero outside the radii, or `tophat`) and `mode`
(`add`: `dT` is added, or `set`: the anomaly is at the temperature `dT`). Mandyoc usually keeps the temperature of
the base at its initial value, so a basal anomaly also heats the mantle from below during the run.

Example (`examples/svg_scenarios/plume/build_temp.py`): a plume 250 °C hotter than the mantle, at the centre of the
domain:

```python
def build_temperature(scenario):
    t = scenario.temperature_builder
    z_surface = -float(scenario.thickness_sa.max())          # base of the sticky air
    t.add_plume(250.0, x0=scenario.Lx / 2, z_head=z_surface - 300e3, head_radius=80e3, tail_radius=25e3)
    return t

def infos(scenario):
    return ['plume at the centre of the domain']
```

## Water and magmatic layers

tapioca does not guess which layer is the water or which one receives the melt: they are given by label (or by
the ID of the layer, from the bottom) in `water_layer` and `magmatic_layer`.

- `water_layer`: a unit drawn as water (e.g. with `air` rheology and `rho = 1000.0`), right below the sticky air.
  The surface (top of the solid layers), used by the temperature and the velocity, is then its base.
- `magmatic_layer`: by default, with `magmatism` and `magmatism_extraction` on, a basalt layer of zero thickness
  is added at the top of the solid layers: below the water when there is water, otherwise below the sticky air.
  A layer given in `magmatic_layer` (e.g. a basalt drawn in the SVG) is used as it is, and no basalt layer is
  added.

## Initial temperature

Without `preset_initial_temperature`, the initial temperature is the steady-state conduction in the lithosphere
(`TemperatureFieldBuilder`): from 0 °C at the surface to the mantle potential temperature (1350 °C) at the top of
the asthenosphere (LAB), with the conductivity and the radiogenic heat of each unit, and the mantle adiabat below
the LAB. With `temperature_solver = 2D` (default) the whole lithosphere is solved at once (`solve_heat_2D`), so heat
also flows sideways where the lithosphere changes along x (e.g. at the edge of a craton); with
`temperature_solver = columns` each column is solved alone (`solve_heat_1D`).

With `preset_initial_temperature` (folder with `temperature.nc`, read with `MandyocScen`, or with `param.txt` and
`temperature_*.txt`, or a NetCDF file with the temperature), the initial temperature is the horizontal mean of the final temperature of that
preliminary scenario, adapted to the lithosphere of each column: the columns with the lithosphere of the
preliminary scenario (read from its `interfaces.txt`) keep the profile; the others (keels, thinned or oceanic
lithosphere) keep it in the crust, get a linear geotherm in the lithospheric mantle down to the base of the
lithosphere and the asthenospheric profile below it.
