'''
Variables of the SVG scenarios (tapioca.inputs.svg.SVGScenario): regimes, parameters of param.txt and the
scripts written with the input files.
'''

import os

__all__ = ["REGIMES", "MANTLE_RHEOLOGIES", "SYSTEMS", "DEFAULT_PARAMS", "SP_MODES", "MANDYOCJLL_SP_MODES", "FASTSCAPE_PARAMS", "SEDIMENTATION_MODES", "SP_PARAMS", "SP_FORMATS",
           "ORGANIZE_SCRIPT", "RUN_SCRIPT", "POST_PROCESSING_SCRIPT", "NO_POST_PROCESSING_SCRIPT",
           "RUN_LAUNCHER", "PETSC_ENV", "PETSC_ENV_LOOKUP", "ZIP_SCRIPT", "HYPATIA", "HYPATIA_SCRIPT",
           "HYPATIA_CONDA_SCRIPT", "CODES", "MANDYOCJLL_RUN_SCRIPT", "MANDYOCJLL_HYPATIA_SCRIPT",
           "MANDYOCJLL_POST_PROCESSING_SCRIPT", "MANDYOCJLL_UNSUPPORTED"]

REGIMES:list = ['rifting', 'compression', 'accordion', 'quiescence']
"""list: Kinematic regimes of the SVG scenarios."""
MANTLE_RHEOLOGIES:list = ['wet_olivine', 'dry_olivine']
"""list: Rheologies of the lithospheric mantle (its thickness is the reference of the velocity with h_v_reference = 'lithospheric_mantle')."""
SYSTEMS:list = ['linux', 'mac', 'hypatia']
"""list: Systems of the run scripts (hypatia: SLURM job on Hypatia, the cluster of the group)."""
CODES:list = ['mandyoc', 'mandyocjll']
"""list: Codes of the run scripts: Mandyoc (C++) or mandyocjll (its port to Julia, zarr outputs)."""
MANDYOCJLL_UNSUPPORTED:tuple = ()
"""tuple: Switches of param.txt that stop mandyocjll when they are on (none today)."""

SP_MODES:list = ['none', 'diffusion', 'sedimentation_only', 'sedimentation_rate_limited', 'theunissen_sedimentation', 'fastscape']
"""list: Modes of surface processes of Mandyoc (sp_mode of param.txt); fastscape (erosion and sedimentation with
FastScape) only in mandyocjll."""
MANDYOCJLL_SP_MODES:list = ['fastscape']
"""list: Modes of surface processes that only mandyocjll has."""
FASTSCAPE_PARAMS:tuple = ('fastscape_kf', 'fastscape_kfsed', 'fastscape_m', 'fastscape_n', 'fastscape_kd', 'fastscape_kdsed',
                          'fastscape_g', 'fastscape_gsed', 'fastscape_p', 'fastscape_boundary', 'fastscape_dt_max',
                          'fastscape_strip_width', 'fastscape_marine', 'fastscape_porosity_silt', 'fastscape_porosity_sand',
                          'fastscape_porosity_depth_silt', 'fastscape_porosity_depth_sand', 'fastscape_sand_ratio',
                          'fastscape_mixed_layer', 'fastscape_kd_silt', 'fastscape_kd_sand')
"""tuple: Parameters of sp_mode = fastscape in param.txt (units of FastScape: m and yr; see docs/parameters.md of
mandyocjll)."""
SEDIMENTATION_MODES:list = ['sedimentation_rate_limited', 'theunissen_sedimentation']
"""list: Modes of surface processes that deposit layers of sediments (SP_vc.txt)."""
SP_FORMATS:list = ['ggciag', 'SP_vc']
"""list: Formats of the files of the sedimentation: ggciag (default; sediment_layers.txt and sedimentation_rate.txt, the
Mandyoc of ggciag) or SP_vc (SP_vc.txt, the Mandyoc with the sedimentation of Theunissen, mandyoc_tests)."""
SP_PARAMS:tuple = ('sp_surface_tracking', 'sp_d_c', 'plot_sediment', 'a2l', 'surface_particles_per_element',
                   'continental_slope', 'strain_sed', 'sea_level', 'K_fluvial', 'm_fluvial', 'air_threshold_density') + FASTSCAPE_PARAMS
"""tuple: Parameters of param.txt about the surface processes that may be given in the setup shape of the SVG (besides
sp_surface_processes and sp_mode); they are written to param.txt as given."""

#Script of tapioca that moves the outputs of Mandyoc to one folder per variable (copied to the scenario)
ORGANIZE_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', 'postrunning', '0_organize_outputs.sh')

#Run script of Mandyoc (@KEY@ are replaced in write_scripts). PETSC_DIR, PETSC_ARCH and MANDYOC
#set in the environment override the values of the script.
RUN_SCRIPT = '''#!/usr/bin/env bash
# Runs Mandyoc and moves the outputs to one folder per variable (0_organize_outputs.sh). Created by tapioca.
# PETSC_DIR, PETSC_ARCH and MANDYOC set in the environment override the values below.
@PETSC_ENV_LOOKUP@
PETSC_DIR=${PETSC_DIR:-@PETSC_DIR@}
PETSC_ARCH=${PETSC_ARCH-@PETSC_ARCH@}
MANDYOC=${MANDYOC:-@MANDYOC@}
NUMBER_OF_CORES=@NCORES@
MANDYOC_OPTIONS="@MANDYOC_OPTIONS@"
# One OpenMP (BLAS) thread per MPI process: more threads compete for the cores (5x slower with the PETSc of conda)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

echo "mpirun: $PETSC_DIR/$PETSC_ARCH/bin/mpirun"
touch FD.out
@LAUNCHER@$PETSC_DIR/$PETSC_ARCH/bin/mpirun -n $NUMBER_OF_CORES $MANDYOC $MANDYOC_OPTIONS | tee FD.out

# Moves the outputs to one folder per variable
bash 0_organize_outputs.sh
@POST_PROCESSING@'''

#End of the run script without post-processing (post_processing=False)
NO_POST_PROCESSING_SCRIPT = '''
# Zips the inputs and the outputs (skips the files already in the zip)
# bash zipper.sh
'''

#Post-processing of the run script (@POST_PROCESSING@ of RUN_SCRIPT, NO_POST_PROCESSING_SCRIPT with
#post_processing=False): the .nc files with the Julia scripts of tapioca, the snapshots and the video of the
#scenario with plot_snapshots.py and frames_generator.py of post_processing (https://github.com/jopmas/post_processing),
#then the zip of the scenario (zipper.sh) and the removal of the output files that are in the zip.
POST_PROCESSING_SCRIPT = '''
# Post-processing: .nc files (Julia scripts of tapioca, or zarr2netcdf.py for the Zarr outputs), snapshots and video of the scenario (plot_snapshots.py
# and frames_generator.py of post_processing), zip of the scenario and removal of the output files.
# TAPIOCA_DIR, POST_PROCESSING_DIR, JULIA and PYTHON set in the environment override the values below.
# A step is skipped, with a message, if what it needs is not found.
TAPIOCA_DIR=${TAPIOCA_DIR:-@TAPIOCA_DIR@}
POST_PROCESSING_DIR=${POST_PROCESSING_DIR:-@POST_PROCESSING_DIR@}
JULIA=${JULIA:-julia}
PYTHON=${PYTHON:-python}

# Zarr outputs of Mandyoc (zarr_output = True in param.txt: one <variable>.zarr per variable, as mandyocjll):
# zarr2netcdf.py writes the same .nc files as the Julia scripts below, which convert the text outputs. With
# netcdf_output = True, Mandyoc writes the .nc files itself and the script only writes times.csv.
if { [ -d temperature.zarr ] || [ -f temperature.nc ]; } && [ -f "$TAPIOCA_DIR/src/postrunning/zarr2netcdf.py" ]; then
    "$PYTHON" "$TAPIOCA_DIR/src/postrunning/zarr2netcdf.py" "$PWD"
elif command -v "$JULIA" > /dev/null && [ -f "$TAPIOCA_DIR/src/postrunning/meshes2netcdf.jl" ]; then
    "$JULIA" -t $NUMBER_OF_CORES "$TAPIOCA_DIR/src/postrunning/meshes2netcdf.jl" "$PWD"
    if [ -d steps ]; then
        # last step as reference step: the tracking scripts of post_processing select the particles there
        LAST_STEP=$(find time -maxdepth 1 -name "time_*.txt" | sed -E 's|.*time_([0-9]+)\\.txt|\\1|' | grep -E '^[0-9]+$' | sort -n | tail -1)
        "$JULIA" -t $NUMBER_OF_CORES "$TAPIOCA_DIR/src/postrunning/particles2netcdf.jl" "$PWD" "$LAST_STEP"
    fi
else
    echo "Julia ($JULIA) or $TAPIOCA_DIR/src/postrunning not found: the .nc files were not created."
fi

if [ -f lithology.nc ] && [ -f "$POST_PROCESSING_DIR/plot_snapshots.py" ]; then
    "$PYTHON" "$POST_PROCESSING_DIR/plot_snapshots.py"
    "$PYTHON" "$POST_PROCESSING_DIR/frames_generator.py"
else
    echo "lithology.nc or $POST_PROCESSING_DIR not found: the snapshots and the video were not made."
fi

# Zips the inputs and the outputs (skips the files already in the zip)
bash zipper.sh

# Removes the output files (folders of 0_organize_outputs.sh and bc_velocity_*.txt) only if the zip is fine and
# has all of them. The inputs, the .nc files and the figures are kept. The lists are made with find and compared
# in files, never expanded in the command line, to avoid the "argument list too long" error.
ZIP="$(basename "$PWD").zip"
OUTPUT_FOLDERS="time density heat pressure surface strain_rate strain temperature viscosity velocity thermal_diffusivity X_depletion Phi dPhi lithos steps"
LISTS=$(mktemp -d)
for folder in $OUTPUT_FOLDERS; do
    if [ -d "$folder" ]; then find "$folder" -type f; fi
done > "$LISTS/outputs"
find . -maxdepth 1 -type f -name "bc_velocity_*.txt" | sed 's|^\\./||' >> "$LISTS/outputs"
LC_ALL=C sort -u -o "$LISTS/outputs" "$LISTS/outputs"

if [ -f "$ZIP" ] && unzip -tq "$ZIP" > /dev/null; then
    zipinfo -1 "$ZIP" | LC_ALL=C sort -u > "$LISTS/zipped"
    MISSING=$(LC_ALL=C comm -23 "$LISTS/outputs" "$LISTS/zipped" | wc -l | tr -d ' ')
    if [ "$MISSING" -eq 0 ]; then
        for folder in $OUTPUT_FOLDERS; do
            if [ -d "$folder" ]; then rm -rf "./$folder"; fi
        done
        find . -maxdepth 1 -type f -name "bc_velocity_*.txt" -delete
        echo "Output files removed: they are in $ZIP"
    else
        echo "$MISSING output file(s) are not in $ZIP: the output files were kept."
    fi
else
    echo "$ZIP was not created or is damaged: the output files were kept."
fi
rm -rf "$LISTS"
'''

#Settings of the run script on Hypatia, the cluster of the group (run_hypatia.sh, a SLURM job): MPI processes,
#quality of service and time limit of the job, modules of the MPI that Mandyoc is linked to, PETSc arch and the
#conda environment of the post-processing
HYPATIA:dict = {
    'ncores': 48,
    'qos': 'qos_mid_cpu_long',
    'time': '5-00:00:00',
    'modules': ['gcc/13.2.0-gcc-8.5.0-tnbqzki', 'openmpi/5.0.3-gcc-8.5.0-no4tqjk', 'cmake/3.27.9-gcc-8.5.0-33534nt'],
    'petsc_arch': 'optimized-v3.24.1-mpich',
    'conda_env': 'tapioca',
}

#Run script of Mandyoc on Hypatia (@KEY@ are replaced in write_scripts): a SLURM job (sbatch run_hypatia.sh) that
#runs Mandyoc with the mpirun of the openmpi module, then the steps of RUN_SCRIPT after the run.
HYPATIA_SCRIPT = '''#!/usr/bin/env bash
@SBATCH_MAIL@#SBATCH --ntasks=@NCORES@
#SBATCH --qos=@QOS@
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time @TIME@
#SBATCH --job-name @JOB_NAME@
#SBATCH --output slurm_%j.log
#SBATCH --error=log_error_%j.log
#SBATCH --no-requeue
# Runs Mandyoc on Hypatia (sbatch run_hypatia.sh) and moves the outputs to one folder per variable
# (0_organize_outputs.sh). Created by tapioca.
# PETSC_DIR and MANDYOC set in the environment override the values below.
module purge
@MODULES@
PETSC_DIR=${PETSC_DIR:-@PETSC_DIR@}
PETSC_ARCH='@PETSC_ARCH@'
MANDYOC=${MANDYOC:-@MANDYOC@}
NUMBER_OF_CORES=${SLURM_NTASKS:-@NCORES@}
MANDYOC_OPTIONS="@MANDYOC_OPTIONS@"
# One OpenMP (BLAS) thread per MPI process: more threads compete for the cores (5x slower with the PETSc of conda)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

touch FD.out
mpirun -n $NUMBER_OF_CORES --map-by :OVERSUBSCRIBE $MANDYOC $MANDYOC_OPTIONS | tee FD.out

# Moves the outputs to one folder per variable
bash 0_organize_outputs.sh
@CONDA@@POST_PROCESSING@'''

#Conda environment of the post-processing on Hypatia (@CONDA@ of HYPATIA_SCRIPT, with the post-processing)
HYPATIA_CONDA_SCRIPT = '''
# Post-processing in the conda environment of tapioca (Python, ffmpeg of the video); conda activate needs
# the hook in a batch job. Julia comes from the PATH (JULIA overrides it).
CONDA_ENV=${CONDA_ENV:-@CONDA_ENV@}
if command -v conda > /dev/null; then
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV" || echo "conda environment $CONDA_ENV not found: post-processing with the current Python."
else
    echo "conda not found: post-processing with the current Python."
fi
'''

#Run script of mandyocjll (code = mandyocjll), the port of Mandyoc to Julia. It starts the MPI processes itself (-n)
#with the MPI it uses, so it needs no mpirun of PETSc, and writes one .zarr per variable (no 0_organize_outputs.sh).
_MANDYOCJLL_RUN = '''# MANDYOCJLL (the executable) set in the environment overrides the value below.
MANDYOCJLL=${MANDYOCJLL:-@MANDYOCJLL@}
NUMBER_OF_CORES=@CORES@
MANDYOC_OPTIONS="@MANDYOC_OPTIONS@"
# One OpenMP (BLAS) thread per MPI process: more threads compete for the cores (5x slower with the PETSc of conda)
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

# Restart: if the folder has a checkpoint (snapshot_interval in param.txt), continue from the latest one and append
# to FD.out; run the script again (sbatch run_hypatia.sh) after the time limit (time_max and step_max may be changed)
TEE=""
if ls -d checkpoint_* > /dev/null 2>&1; then
    MANDYOC_OPTIONS="$MANDYOC_OPTIONS -restart last"
    TEE="-a"
    echo "restart from the latest checkpoint: $(ls -d checkpoint_* | sort -t_ -k2 -n | tail -1)"
fi

# Stops here, without the post-processing, if the run fails
set -o pipefail
@LAUNCHER@"$MANDYOCJLL" -n $NUMBER_OF_CORES $MANDYOC_OPTIONS 2>&1 | tee $TEE FD.out || exit 1
'''
MANDYOCJLL_RUN_SCRIPT = '''#!/usr/bin/env bash
# Runs mandyocjll (Mandyoc in Julia), which writes one .zarr per variable. Created by tapioca.
''' + _MANDYOCJLL_RUN.replace('@CORES@', '@NCORES@') + '''@POST_PROCESSING@'''

#The same on Hypatia: the #SBATCH lines and the modules of HYPATIA_SCRIPT
MANDYOCJLL_HYPATIA_SCRIPT = HYPATIA_SCRIPT[:HYPATIA_SCRIPT.index('# Runs Mandyoc on Hypatia')] + '''\
# Runs mandyocjll (Mandyoc in Julia) on Hypatia (sbatch run_hypatia.sh), which writes one .zarr per variable.
# Created by tapioca.
module purge
@MODULES@
''' + _MANDYOCJLL_RUN.replace('@CORES@', '${SLURM_NTASKS:-@NCORES@}').replace(
    '@LAUNCHER@"$MANDYOCJLL" -n $NUMBER_OF_CORES',
    # in a SLURM job, the mpiexec started by -n is refused by the binding of OpenMPI: mpirun of the module, as for Mandyoc
    'mpirun -n $NUMBER_OF_CORES --map-by :OVERSUBSCRIBE "$MANDYOCJLL"') + '''@CONDA@@POST_PROCESSING@'''

#Post-processing of the runs of mandyocjll: the .nc files with tools/zarr2nc.py of mandyocjll, then the snapshots, the
#video and the zip of POST_PROCESSING_SCRIPT. The .zarr outputs are kept.
MANDYOCJLL_POST_PROCESSING_SCRIPT = '''
# Post-processing: .nc files (tools/zarr2nc.py of mandyocjll), snapshots and video of the scenario (plot_snapshots.py
# and frames_generator.py of post_processing) and zip of the scenario. The .zarr outputs are kept.
# MANDYOCJLL_DIR, POST_PROCESSING_DIR and PYTHON set in the environment override the values below.
# A step is skipped, with a message, if what it needs is not found.
MANDYOCJLL_DIR=${MANDYOCJLL_DIR:-$(dirname "$(dirname "$MANDYOCJLL")")}
POST_PROCESSING_DIR=${POST_PROCESSING_DIR:-@POST_PROCESSING_DIR@}
PYTHON=${PYTHON:-python}

if [ -f "$MANDYOCJLL_DIR/tools/zarr2nc.py" ]; then
    "$PYTHON" "$MANDYOCJLL_DIR/tools/zarr2nc.py" "$PWD"
else
    echo "$MANDYOCJLL_DIR/tools/zarr2nc.py not found: the .nc files were not created."
fi
''' + POST_PROCESSING_SCRIPT[POST_PROCESSING_SCRIPT.index('\nif [ -f lithology.nc ]'):POST_PROCESSING_SCRIPT.index('\n# Removes the output files')]

#caffeinate keeps the Mac awake while Mandyoc runs
RUN_LAUNCHER = {'linux': '', 'mac': 'caffeinate -i '}

PETSC_ENV:str = 'petsc-env'
"""str: Conda environment with the PETSc (and MPI) that Mandyoc is linked to on the Mac."""

#Lookup of the PETSc of a conda environment (@PETSC_ENV_LOOKUP@ of RUN_SCRIPT, written for the Mac): if
#PETSC_DIR is not set in the environment, the run script uses the PETSc of the conda environment PETSC_ENV
#(conda env list, then the usual conda folders) when it has bin/mpirun. The mpirun of another MPI starts
#N separate Mandyoc runs of 1 process each (singletons) that write the same files.
PETSC_ENV_LOOKUP = '''
# PETSc of the conda environment PETSC_ENV (the one Mandyoc is linked to), unless PETSC_DIR is set
PETSC_ENV=${PETSC_ENV:-@PETSC_ENV@}
if [ -z "$PETSC_DIR" ]; then
    PETSC_ENV_DIRS=""
    if command -v conda > /dev/null; then
        PETSC_ENV_DIRS=$(conda env list 2> /dev/null | awk -v env="$PETSC_ENV" '$1 == env {print $NF}')
    fi
    for prefix in $PETSC_ENV_DIRS "$HOME/miniconda3/envs/$PETSC_ENV" "$HOME/miniforge3/envs/$PETSC_ENV" \\
                  "$HOME/anaconda3/envs/$PETSC_ENV" "/opt/miniconda3/envs/$PETSC_ENV" \\
                  "/opt/homebrew/Caskroom/miniforge/base/envs/$PETSC_ENV"; do
        if [ -x "$prefix/bin/mpirun" ]; then
            PETSC_DIR="$prefix"
            PETSC_ARCH=""
            break
        fi
    done
    if [ -z "$PETSC_DIR" ]; then
        echo "PETSc of the conda environment $PETSC_ENV not found: using the PETSc below."
    fi
fi
'''

#Zips the scenario in <folder>.zip, skipping the files already in the zip. The outputs are in the
#folders created by 0_organize_outputs.sh.
ZIP_SCRIPT = '''#!/usr/bin/env bash
# Zips the files of Mandyoc in $DIRNAME.zip, skipping the files already in the zip. Created by tapioca.
set -eo pipefail

DIRNAME=${DIRNAME:-$(basename "$PWD")}
ZIP="${DIRNAME:?DIRNAME is not set}.zip"

# Patterns: files or folders (the folders are zipped with all their files)
patterns=(
"interfaces.txt"
"param.txt"
"input*_0.txt"
"vel_bc.txt"
"velz_bc.txt"
"scale_bcv.txt"
"SP_vc.txt"
"sediment_layers.txt"
"sedimentation_rate.txt"
"base_level.txt"
"infos_*.txt"
"*.svg"
"run*.sh"
"bc_velocity_*.txt"
"sp_surface_global_*.txt"
"FD.out"
"density"
"heat"
"pressure"
"surface"
"lithos"
"strain"
"strain_rate"
"temperature"
"time"
"velocity"
"viscosity"
"thermal_diffusivity"
"steps"
"Phi"
"dPhi"
"X_depletion"
"*.zarr"
"*.bin*.txt"
"bc*-1.txt"
"*.log"
# "_*.nc"
)

export LC_ALL=C   # same order for comm
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Files that match the patterns; in the folders, all their files
# (find avoids the "argument list too long" error)
for pat in "${patterns[@]}"; do
    find . -maxdepth 1 -name "$pat" ! -name "$ZIP" -exec find {} -type f \\;
done | sed 's|^\\./||' | sort -u > "$tmp/all"

# Files already in the zip
if [[ -f "$ZIP" ]]; then
    zipinfo -1 "$ZIP" | sort -u > "$tmp/zipped"
    grow=-g   # appends to the zip without rewriting it
else
    : > "$tmp/zipped"
    grow=
fi

# Only the files that are not in the zip yet
comm -23 "$tmp/all" "$tmp/zipped" > "$tmp/new"
n=$(wc -l < "$tmp/new" | tr -d ' ')

if [[ "$n" -eq 0 ]]; then
    echo "No new files for $ZIP"
else
    echo "Adding $n file(s) to $ZIP"
    zip -q $grow "$ZIP" -@ < "$tmp/new"
fi
'''

DEFAULT_PARAMS:dict = {
    # Simulation options
    "multigrid": 1,
    "solver": "direct",
    "denok": 1e-14,
    "particles_per_element": 40,
    "surface_particles_per_element": 6,   # about the particles per element along x: the cost of the diffusion of the surface grows with its square
    "particles_perturb_factor": 0.7,
    "rtol": 1.0e-7,
    "RK4": "Euler",
    "Xi_min": 1.0e-5,
    "random_initial_strain": 0.3,
    "pressure_const": -1.0,
    "initial_dynamic_range": True,
    "periodic_boundary": False,
    "high_kappa_in_asthenosphere": False,
    "K_fluvial": 2.0e-7,
    "m_fluvial": 1.0,
    "sea_level": 0.0,
    "basal_heat": 0.0,
    # Surface processes
    "sp_surface_tracking": True,
    "sp_surface_processes": False,
    "plot_sediment": False,
    "a2l": True,
    "free_surface_stab": True,
    "theta_FSSA": 0.5,
    # Time constraints
    "step_max": 800000,
    "dt_max": 10000.0,
    "step_print": 50,
    "sub_division_time_step": 0.5,
    "initial_print_step": 0,
    "initial_print_max_time": 1.0e6,
    # Viscosity
    "viscosity_reference": 1.0e26,
    "viscosity_max": 1.0e25,
    "viscosity_min": 1.0e18,
    "viscosity_per_element": "constant",
    "viscosity_mean_method": "arithmetic",
    "viscosity_dependence": "pressure",
    # External ASCII inputs/outputs
    "interfaces_from_ascii": True,
    "temperature_from_ascii": True,
    "binary_output": False,
    "sticky_blanket_air": True,
    "print_step_files": True,
    "checkered": False,
    "geoq": "on",
    "geoq_fac": 100.0,
    # Physical parameters
    "temperature_difference": 1500.0,
    "thermal_expansion_coefficient": 3.28e-5,
    "thermal_diffusivity_coefficient": 1.0e-6,
    "gravity_acceleration": 10.0,
    "density_mantle": 3300.0,
    "external_heat": 0.0e-12,
    "heat_capacity": 1250.0,
    "non_linear_method": "on",
    "adiabatic_component": "on",
    "radiogenic_component": "on",
    "export_lithology": True,
    # Velocity boundary conditions
    "top_normal_velocity": "fixed",
    "top_tangential_velocity": "free",
    "bot_normal_velocity": "fixed",
    "bot_tangential_velocity": "free",
    "left_normal_velocity": "fixed",
    "left_tangential_velocity": "fixed",
    "right_normal_velocity": "fixed",
    "right_tangential_velocity": "fixed",
    "surface_velocity": 0.0e-2,
    "multi_velocity": False,
    # Temperature boundary conditions
    "top_temperature": "fixed",
    "bot_temperature": "fixed",
    "left_temperature": "fixed",
    "right_temperature": "fixed",
    "rheology_model": 19,
    "T_initial": 3,
}
"""dict: Parameters of param.txt of the SVG scenarios that do not depend on the scenario (any of them can be
changed with keyword arguments of SVGScenario.write_all or SVGScenario.parameters)."""
