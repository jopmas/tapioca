'''
Command line interface of the scenario builder:

    tapioca-svg scenario.svg [-o output_dir] [--dx 1] [--dz 1] [--regime rifting] [--velocity 1]
                [--moving-boundary right] [--quiescence-time 0] [--time-max 500]
                [--ti-convergence 25] [--ti-quiescence 75] [--quiescence-scale 0.01] [--sticky-air on]
                [--magmatism off] [--magmatism-extraction off] [--magmatism-Ts0 1080]
                [--heat-capacity 1250] [--thermal-expansion-coefficient 3.28e-5] [--gravity-acceleration 10]
                [--preset-initial-temperature path/to/preliminary] [--preset-temperature-mode profile]
                [--preset-time 10] [--custom-veloc-field build_veloc.py] [--custom-temp-field build_temp.py]
                [--sp-surface-processes True] [--sp-mode theunissen_sedimentation] [--sp-format ggciag] [--sediment-layer sediments]
                [--ti-sed 0] [--tf-sed 70] [--dt-sed 1] [--sedimentation-rate "0 Myr: 25, 20 Myr: 50"] [--Ld 35000] [--base-level -500]
                [--min-thickness 1] [--sampling 100] [--no-plots]
                [--code mandyoc] [--system linux] [--ncores 20] [--job-name NAME] [--mail-user E-MAIL] [--mandyoc-options="-seed 0,5,8 -strain_seed 0.0,1.0,1.0"] [--no-scripts] [--no-zip]
                [--no-post-processing]

The options override the settings of the SVG (description of the shape labelled "setup"). The three thermal
options also accept underscores (--heat_capacity), and a value after a space or after = (--heat-capacity=700).
'''

import argparse
import os
import sys

from .reader import SVGInputError
from ._variables import CODES, REGIMES, SYSTEMS, SP_MODES, SP_FORMATS
from .scenario import SVGScenario
from .map_view import has_map_view, write_scenario_3d

__all__ = ["main"]


def main(argv=None):
    parser = argparse.ArgumentParser(prog='tapioca-svg',
                                     description='Create the Mandyoc input files of a scenario drawn in an SVG file.')
    parser.add_argument('svg_file', help='SVG file with the scenario')
    parser.add_argument('-o', '--output-dir', default='.', help='folder of the input files (default: current folder)')
    parser.add_argument('--dx', type=float, help='horizontal resolution [km] (default: from the setup shape of the SVG)')
    parser.add_argument('--dz', type=float, help='vertical resolution [km] (default: from the setup shape of the SVG)')
    parser.add_argument('--refine-x', help='refined mesh (mandyocjll): zones refined in x, "x1, x2, dx; ..." (km without unit; '
                        'whole columns of elements are refined; default: from the setup shape)')
    parser.add_argument('--refine-z', help='refined mesh (mandyocjll): zones refined in depth below the top of the domain, '
                        '"d1, d2, dz; ..." (km without unit; whole rows of elements)')
    parser.add_argument('--regime', choices=REGIMES, help='kinematic regime of the numerical experiment (default: from the SVG, or rifting)')
    parser.add_argument('--velocity', type=float, help='velocity at the boundary [cm/yr] (default: from the SVG, or 1 cm/yr)')
    parser.add_argument('--moving-boundary', choices=['left', 'right', 'symmetric'], help='boundary that moves; symmetric: both, with velocity/2 (default: from the SVG, or right)')
    parser.add_argument('--quiescence-time', type=float, help='duration of the quiescence [Myr] in the accordion and quiescence '
                                                              'regimes (default: from the SVG, or 0 Myr)')
    parser.add_argument('--time-max', type=float, help='duration of the simulation [Myr] (default: from the SVG, or 60 Myr in rifting '
                                                       'and compression, the end of the second extension in accordion and the '
                                                       'quiescence time (or 1000 Myr) in quiescence)')
    parser.add_argument('--ti-convergence', type=float, help='accordion: start of the convergence [Myr] (default: from the SVG, or 25 Myr)')
    parser.add_argument('--ti-quiescence', type=float, help='accordion: end of the convergence and start of the quiescence [Myr] '
                                                            '(default: from the SVG, or 75 Myr)')
    parser.add_argument('--quiescence-scale', type=float, help='accordion: velocity of the quiescence as a fraction of the velocity '
                                                               '(0 stops the boundaries; default: from the SVG, or 0.01)')
    parser.add_argument('--sticky-air', choices=['on', 'off'], help='off: the top unit drawn is a solid and a sticky air of zero '
                                                                    'thickness is added at the top (default: from the SVG, or on)')
    parser.add_argument('--magmatism', choices=['on', 'off'], help='melting in Mandyoc (default: from the SVG, or off)')
    parser.add_argument('--magmatism-extraction', choices=['on', 'off'],
                        help='extraction of the melt to a basalt layer below the sticky air (default: from the SVG, or off)')
    parser.add_argument('--magmatism-Ts0', type=float, help='magmatism_Ts0 in param.txt [oC] (default: from the SVG, or 1080)')
    parser.add_argument('--heat-capacity', '--heat_capacity', type=float,
                        help='heat capacity [J/kg/K] of param.txt and of the initial temperature (default: from the SVG, or 1250)')
    parser.add_argument('--thermal-expansion-coefficient', '--thermal_expansion_coefficient', type=float,
                        help='thermal expansion coefficient [1/K] of param.txt and of the initial temperature (default: '
                             'from the SVG, or 3.28e-5)')
    parser.add_argument('--gravity-acceleration', '--gravity_acceleration', type=float,
                        help='gravity (positive) [m/s2] of param.txt, of the initial temperature and of the yield strength '
                             'envelopes (default: from the SVG, or 10)')
    parser.add_argument('--preset-initial-temperature', help='folder (with temperature.nc) or NetCDF file of a preliminary scenario: the '
                                                             'horizontal mean of its final temperature, adapted to the lithosphere '
                                                             'of the SVG, is the initial temperature (default: from the SVG, or none)')
    parser.add_argument('--preset-temperature-mode', choices=['profile', 'field'],
                        help='use of the temperature of --preset-initial-temperature: profile (its horizontal mean, adapted to '
                             'the lithosphere of the SVG) or field (its 2D field, for a scenario that starts from its final '
                             'state, e.g. made by tapioca-svg-from-state) (default: from the SVG, or profile)')
    parser.add_argument('--preset-time', type=float, help='time of the field of --preset-initial-temperature [Myr] with '
                                                          '--preset-temperature-mode field (default: from the SVG, or the last one)')
    parser.add_argument('--custom-veloc-field', '--custom_veloc_field',
                        help='Python script with build_velocity(scenario) that builds the velocity field instead of the '
                             'kinematic regime (default: from the SVG, or none)')
    parser.add_argument('--custom-temp-field', '--custom_temp_field',
                        help='Python script with build_temperature(scenario) that changes the initial temperature, e.g. '
                             'a mantle plume or a thermal anomaly at the base (default: from the SVG, or none)')
    parser.add_argument('--water-layer', help='label (or ID) of the unit drawn as water, below the sticky air (default: from the SVG, or none)')
    parser.add_argument('--magmatic-layer', help='label (or ID) of the layer that receives the extracted melt (default: from the SVG, or '
                                                 'a basalt layer added at the top of the solid layers)')
    parser.add_argument('--temperature-solver', choices=['2D', 'columns'], help='steady-state conduction in the lithosphere: '
                                                                                '2D (whole lithosphere) or columns (each column '
                                                                                'alone) (default: from the SVG, or 2D)')
    parser.add_argument('--sp-surface-processes', choices=['True', 'False'], help='surface processes in Mandyoc (default: from the SVG, or False)')
    parser.add_argument('--sp-mode', choices=SP_MODES, help='sp_mode of param.txt (default: from the SVG, or none)')
    parser.add_argument('--sp-format', choices=SP_FORMATS, help='files of the sedimentation: ggciag (sediment_layers.txt and '
                                                                'sedimentation_rate.txt) or SP_vc (SP_vc.txt, mandyoc_tests) '
                                                                '(default: from the SVG, or ggciag)')
    parser.add_argument('--sediment-layer', help='label of the unit of the layers of sediments, drawn in the domain or as a '
                                                 'template outside it (default: from the SVG)')
    parser.add_argument('--ti-sed', type=float, help='time of the first layer of sediments [Myr] (default: from the SVG, or 0)')
    parser.add_argument('--tf-sed', type=float, help='end of the sedimentation [Myr] (default: from the SVG, or time_max)')
    parser.add_argument('--dt-sed', type=float, help='duration of each layer of sediments [Myr] (default: from the SVG, or 1)')
    parser.add_argument('--sedimentation-rate', help='sedimentation rate of SP_vc.txt: a number, or steps in time as '
                                                     '"0 Myr: 25, 20 Myr: 50" (default: from the SVG, or 25)')
    parser.add_argument('--Ld', type=float, help='Ld of SP_vc.txt [m] (default: from the SVG, or 35000)')
    parser.add_argument('--base-level', type=float, help='base level [m] of base_level.txt (default: from the SVG, or none)')
    parser.add_argument('--min-thickness', type=float, help='remove thinner pieces [km] of units drawn thicker elsewhere, left by '
                                                            'overlapping shapes; 0 keeps them (default: from the SVG, or 1 km)')
    parser.add_argument('--sampling', type=float, help='vertical sampling of the SVG to locate the interfaces [m] (default: from '
                                                       'the SVG, or 100 m)')
    parser.add_argument('--no-plots', action='store_true', help='do not create numerical_setup.png and initial_temperature.png')
    parser.add_argument('--code', choices=CODES, help='code that the run script calls: mandyoc (C++) or mandyocjll (its port to '
                                                      'Julia) (default: from the SVG, or mandyoc)')
    parser.add_argument('--system', choices=SYSTEMS, help='system of the run script of Mandyoc; hypatia: SLURM job on the '
                                                          'cluster of the group (default: the system that runs tapioca)')
    parser.add_argument('--ncores', type=int, help='number of MPI processes in the run script (default: number of cores of this '
                                                   'computer; 48 on hypatia)')
    parser.add_argument('--qos', help='quality of service of the SLURM job on hypatia (default: qos_mid_cpu_long)')
    parser.add_argument('--time-limit', help='time limit of the SLURM job on hypatia, e.g. 7-00:00:00 (default: 5-00:00:00)')
    parser.add_argument('--dy', type=float, help='3D scenarios: resolution along y [km] (default: from the setup shape of the SVG)')
    parser.add_argument('--job-name', help='name of the SLURM job on hypatia (default: svg-<folder>)')
    parser.add_argument('--mail-user', help='e-mail that receives the messages of the SLURM job on hypatia (default: '
                                            'TAPIOCA_MAIL_USER of the environment, or no messages)')
    parser.add_argument('--mandyoc-options', default='', help='command line options of Mandyoc in the run script')
    parser.add_argument('--no-scripts', action='store_true', help='do not create the run script, 0_organize_outputs.sh and zipper.sh')
    parser.add_argument('--no-zip', action='store_true', help='do not zip the input files in inputs_<folder>.zip')
    parser.add_argument('--no-post-processing', action='store_true', help='run script without the post-processing (.nc files, '
                                                                          'snapshots and video of the scenario)')
    args = parser.parse_args(argv)

    try:
        #3D scenario: its cross-section at y = 0, then the 3D files (a missing file is reported by SVGScenario)
        three_d = os.path.isfile(args.svg_file) and has_map_view(args.svg_file)
        scenario = SVGScenario(args.svg_file, section=three_d, dx=args.dx, dz=args.dz, regime=args.regime, velocity=args.velocity,
                               moving_boundary=args.moving_boundary, quiescence_time=args.quiescence_time,
                               time_max=args.time_max, ti_convergence=args.ti_convergence,
                               ti_quiescence=args.ti_quiescence, quiescence_scale=args.quiescence_scale,
                               sticky_air=args.sticky_air, magmatism=args.magmatism,
                               magmatism_extraction=args.magmatism_extraction, magmatism_Ts0=args.magmatism_Ts0,
                               heat_capacity=args.heat_capacity,
                               thermal_expansion_coefficient=args.thermal_expansion_coefficient,
                               gravity_acceleration=args.gravity_acceleration,
                               preset_initial_temperature=args.preset_initial_temperature,
                               preset_temperature_mode=args.preset_temperature_mode, preset_time=args.preset_time,
                               custom_veloc_field=args.custom_veloc_field,
                               custom_temp_field=args.custom_temp_field, code=args.code, refine_x=args.refine_x, refine_z=args.refine_z,
                               temperature_solver=args.temperature_solver, water_layer=args.water_layer,
                               magmatic_layer=args.magmatic_layer,
                               sp_surface_processes=args.sp_surface_processes, sp_mode=args.sp_mode, sp_format=args.sp_format,
                               sediment_layer=args.sediment_layer, ti_sed=args.ti_sed, tf_sed=args.tf_sed,
                               dt_sed=args.dt_sed, sedimentation_rate=args.sedimentation_rate, Ld=args.Ld,
                               base_level=args.base_level,
                               min_thickness=args.min_thickness, sampling=args.sampling)
        options = dict(plots=not args.no_plots, scripts=not args.no_scripts, system=args.system,
                       ncores=args.ncores, mandyoc_options=args.mandyoc_options,
                       post_processing=not args.no_post_processing, zip_inputs=not args.no_zip,
                       job_name=args.job_name, mail_user=args.mail_user, qos=args.qos, time_limit=args.time_limit)
        if three_d:
            write_scenario_3d(args.svg_file, args.output_dir, scenario=scenario, dy=args.dy, **options)
        else:
            scenario.write_all(args.output_dir, **options)
    except SVGInputError as err:
        sys.exit(f"Error: {err}")


if __name__ == '__main__':
    main()
