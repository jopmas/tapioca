# 3D scenarios from SVG files

These examples show the format of 3D scenarios (`docs/source/abstractions/svg_scenarios.md`, section 5, map view).
`tapioca-svg` writes all their input files, for Mandyoc with `dimensions = 3` (e.g. mandyocjll); the velocity of
the cross-section at y = 0 is extruded along y, and the temperature is solved in each row y with the layers of that
row (bodies with the material of the asthenosphere move the LAB; `dT` in a shape of the map view adds an excess of
temperature, e.g. a plume). With the figures, it writes `preview_3d.html`, an interactive 3D view of the units and
the initial temperature (open it in a browser):

```bash
cd rifting_offset_seeds
tapioca-svg rifting_offset_seeds.svg -o inputs --code mandyocjll --system hypatia
tapioca-svg-interfaces rifting_offset_seeds.svg -o interfaces.txt --plot numerical_setup.png   # interfaces only
```

3D meshes grow fast: 4 x 4 x 2 km in this domain is 9.1M nodes, too heavy for one node of Hypatia; use
`--dx`, `--dy` and `--dz` (e.g. 8, 20 and 5 km: 0.38M nodes), `solver = iterative` and, with mandyocjll,
`--mandyoc-options "-veloc_ksp_type gmres -veloc_pc_type gamg"`. With `snapshot_interval` in the setup shape,
mandyocjll writes checkpoints, and the run script restarts from the latest one when it is run again.

A 3D scenario is a 2D cross-section (layers `lithologies` and `domain`, as in `examples/svg_scenarios`) plus a map
view (layer `map`). The cross-section is the cut at y = 0, the south face of the block. The shapes of the map view
labelled as a body of the cross-section give where that body is in (x, y), and the cross-section gives its material,
depth and thickness, unless the description of a shape of the map view gives its own `depth` (of the top, below the
surface) or `h`. `Ly` and `dy` go in the `setup` rectangle.

| Folder | Scenario |
|---|---|
| `rifting_offset_seeds` | the lithosphere of `rifting`, 600 km along y, with a weak seed in two offset segments (the second oblique) that overlap between y = 260 and 340 km; the cross-section is the cut at y = 0, where only the first segment passes; the second segment gives `depth = 12 km` in its description and sits in the upper crust |

`rifting_offset_seeds/preview_3d.html` draws, by hand, the domain that tapioca builds from the SVG: open
it in a browser, drag to rotate and move the slider to see the cross-section at each y.
