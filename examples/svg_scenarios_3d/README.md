# 3D scenarios from SVG files (proposal)

**Not implemented yet.** These examples show the format proposed for 3D scenarios in
`docs/source/abstractions/svg_scenarios.md` (section 5, map view); `tapioca-svg` does not read them yet.

A 3D scenario is a 2D cross-section (layers `lithologies` and `domain`, as in `examples/svg_scenarios`) plus a map
view (layer `map`). The cross-section is the cut at y = 0, the south face of the block. The shapes of the map view
labelled as a body of the cross-section give where that body is in (x, y), and the cross-section gives its material,
depth and thickness, unless the description of a shape of the map view gives its own `depth` (of the top, below the
surface) or `h`. `Ly` and `dy` go in the `setup` rectangle.

| Folder | Scenario |
|---|---|
| `rifting_offset_seeds` | the lithosphere of `rifting`, 600 km along y, with a weak seed in two offset segments (the second oblique) that overlap between y = 260 and 340 km; the cross-section is the cut at y = 0, where only the first segment passes; the second segment gives `depth = 12 km` in its description and sits in the upper crust |

`rifting_offset_seeds/preview_3d.html` draws, by hand, the domain that the proposal would build from the SVG: open
it in a browser, drag to rotate and move the slider to see the cross-section at each y.
