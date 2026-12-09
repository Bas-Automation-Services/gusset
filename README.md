# Gusset

An open sheet metal kernel in Rust: describe a part as JSON, get the folded solid, the flat
pattern and its measurements.

Folding, unfolding and measuring sheet metal is something only CAD packages do. Software that
quotes, nests or configures sheet metal parts needs a CAD licence and its API for it, and so
does a web page or an AI agent. Gusset does it as a library: in Rust, in the browser, from C or
.NET, or as an MCP server.

**[Try it in your browser](https://bas-automation-services.github.io/gusset/)**: edit a part,
see it folded and flat as you type.

[![Gusset Workbench: a part as JSON, folded in 3D, its flat pattern, bend table and shop checks](docs/workbench.png)](https://bas-automation-services.github.io/gusset/)

- **Folded solid** as an exact B-rep, exported as STEP or a mesh
- **Flat pattern** as DXF or SVG, by K-factor or a bend table, with bend lines, bend order and notes
- **Measurements:** volume, surface area and centre of mass, integrated (not meshed); for
  quoting, the blank's smallest box, cut length, pierces and bend count
- **Features:** flanges, hems, contour flanges, folds, jogs, faces joined by bends, rolled cones,
  lofts, holes, cut-outs, punches, embosses, louvers, flanged holes, gussets, tabs and slots
- **Shop checks** for bend radius, leg length and hole distances, and parts that fold into
  themselves refused with the place they clash
- **Never approximates:** what it can't build yet, it refuses with a clear message

Made by [Bas Automation Services](https://www.basautomationservices.com).

## Quick start

In JavaScript, from npm ([`gusset-wasm`](https://www.npmjs.com/package/gusset-wasm)):

```js
import init, { flat, flatDxf, step } from "gusset-wasm";
await init(); // in Node: init({ module_or_path: <the .wasm file's bytes> })

const part = JSON.stringify({
  id: "bracket", thickness: 2, bend_radius: 2, k_factor: 0.4,
  base: { outline: [[0, 0], [100, 0], [100, 60], [0, 60]],
          holes: [{ center: [50, 30], diameter: 8 }] },
  flanges: [{ id: "f", on: { base: 2 }, angle: 90, length: 30,
              datum: "outer", position: "outside", side: "up" }]
});
console.log(flat(part));   // blank size and bends
const dxf = flatDxf(part); // flat pattern
const stp = step(part);    // folded solid
```

In Rust, from this repository:

    cargo add --git https://github.com/Bas-Automation-Services/gusset gusset-sheet gusset-export

For an AI agent: build `gusset-mcp` and add it as an MCP server
([crates/gusset-mcp](crates/gusset-mcp/README.md)).

## What it builds

- **Base plates** of lines and arcs (rounded corners), or a **profile** run along a width
  (a contour flange as the first feature: channels, hats, Z-sections).
- **Flanges** at any angle, every height datum, up or down, positioned inside or outside, the
  bend outside the edge, the outer virtual sharp on it or the bend tangent to its plane, full or
  partial width with straight, round or tear reliefs; bend transitions (intersection, arc,
  trim to bend) where a flange ends next to a slanted edge; lips on their tips; rounded or
  chamfered tip corners.
- **Corners** between flanges at any angle: trim to bend with a miter gap, round, square,
  weld or tear reliefs, obround reliefs (a slot on the bisector; the bends run on to their
  flanges' ends), constant width (the bends end on the miter, the gap apart, from their
  starts on), overlapping or butt seams; flanges, hems and contours with different settings
  meeting by build order, or joined by a corner seam. Lips on both flanges at a corner are mitered there like one contour
  along both edges when flanges and lips are alike (one feature on two edges).
- **Hems:** single, double, teardrop, rolled, full or partial width.
- **Contour flanges** of lines and tangent arcs on a base edge or a flange's tip, full or
  partial width, or along several edges in one go, mitered at each corner (every leg and
  bend cut exactly, with corner reliefs).
- **Rolled cones and cylinders:** the sheet between two coaxial arcs (a lofted flange
  between them, or a straight line rolled around an axis), material on either side, unrolled
  on its neutral surface; holes, cut-outs and punches cut in the flat, also across its edges
  as notches and however far round the axis, their walls square to the rolled sheet.
  Or made on a press brake (step bent): planar facets joined by bends, as many as a bend
  count, chord tolerance, facet angle, facet distance or pitch asks for, each bend's ends cut exactly where the arcs lie;
  holes, cut-outs and punches cut in the flat across facets and bends alike.
- **Lofts** between two open polylines (a rectangle to a smaller or shifted one, an open U, any
  convex polygon open at a gap), made on a press brake: a planar facet between each pair of
  matching segments, joined by bends along the lines between matching corners, each bend's
  ends cut exactly where the polylines lie; holes, cut-outs and punches in the flat.
- **Folds** along a line across the plate or a flange, nested, at any angle to the outline; **jogs**
  (Z-steps by an offset).
- **Step (bump) bending:** a flange's bend, an arc in a contour flange or profile, or a fold
  made as small bends with flat facets between them, as many as a bend count, chord
  tolerance, facet angle, facet distance or pitch asks for. The facets touch the arc, so a
  flange's or contour's legs stay where the single bend puts them; a fold keeps its blank.
- **Faces joined by bends:** plates on planes of their own, anywhere in 3D, each joined to the
  base or an earlier face by a bend between two parallel edges. The faces are extended or
  trimmed to meet the bend, with bend reliefs where a face carries on beside it. Faces at an
  angle get one bend; parallel faces two (fixed edges or 45 degrees side by side, 90 degrees or
  a full radius facing each other). Holes and cut-outs on a face, flanges and hems on its edges.
- **Holes and cut-outs** anywhere in the flat, across bends, and across the outline as
  notches, also through a mitered bend's curved end; or placed on a flange's face, measured
  along its edge and up from the mold line.
- **Punches:** a shape of holes and cut-outs stamped at several points, turned by an angle,
  in the flat or on a flange's or face's own face; the flat pattern marks each stamp's centre
  and punch ID.
- **Embosses:** round or rectangular embosses (pads) pressed out of any flat plate (the base,
  a flange, a face), either way, at the sheet's thickness: a drafted or straight wall between
  two rounded corners, or none where the corners meet; domes (a spherical cap) and beads (a
  cylindrical crown with spherical ends) met straight from the corner. Exact (tori, cones,
  cylinders, spheres); the flat pattern marks the footprint.
- **Flanges on a cut-out's edge:** a tab bent out of a window (`on: {"cutout": ...}`), any
  angle and position, up or down, partial or full width, lips on its tip; a bend inside the
  plate gets bend reliefs beside it. The flat holds the tab inside the cut-out; where a full-width tab's side
  lies along the cut-out's edge the flat has a slit (cut through, nothing taken out: a DXF
  line on the cut layer, counted once in the cut length).
- **Flanged holes:** a round or rectangular hole's edge pressed out of any flat plate into a
  collar, either way: a corner (sharp or rounded) and a straight or drafted wall, its end cut
  square to it; exact. The flat pattern holds the pre-hole, the collar developed along its
  neutral fibre.
- **Louvers:** a hood pressed out of any flat plate beside a lance, either way, at the sheet's
  thickness: a quarter round hood (cylinders) with spherical ends, leaving the plate over a
  rounded or sharp corner (tori), closed at the lance by two plane faces; exact. The flat
  pattern marks the footprint, the lance one of its sides.
- **Gussets** across a flange's bend: a rib pressed into the bend's inside, its inner face a
  plane across the corner (by depth from the bend or by its legs), a groove behind it, side
  walls square to the bend; any bend angle below 180, up or down, a wall of its own thickness;
  the flat pattern marks the footprint.
- **Tabs and slots** within one part: tabs on a flange's tip through slots where it lands on
  another flange's face (a self-locating box), the tip standing a gap off the face; count,
  length, height (through by default), clearances, offsets.
- **Cross breaks** on the base or a flange: marked in the flat (DXF layer CrossBreak, SVG),
  corner to corner of the face; no geometry.
- **Bend order:** every bend numbered in the order it's made (outermost first, or as you
  list them), with a note at each bend line in the flat DXF and SVG.
- **Unfolding** by K-factor (per part or per feature) or by a bend table (DIN 6935 style: bend deduction by radius and angle).
- **Shop checks:** bend radius, leg length, hole distance to bends and edges, hole size.
- **Quoting numbers:** the flat's smallest box at any rotation (arcs exact), its area with
  the holes out, cut length (outline and inner cuts apart), pierces and bend count (a fold
  broken by the outline counts once).
- **Parts that fold into themselves** are refused, naming the features and where they meet;
  `clash::clashes` gives the overlapping areas on the flat pattern, `clash::preview` the
  folded sheet anyway with the clash marked.
- **Assemblies** (`gusset-asm`, `schema/assembly.schema.json`): parts inline or from their own
  files, placed by an origin and two axes, or by name: a grid of lines and levels
  (`A`, `B`, `1`, `2`, `deck`) and planes offset from them, through three points or turned
  about a line, with points where three planes meet (`A/1/deck`). An instance goes `on` a
  plane, `at` a point, its x `toward` another. One STEP with a product structure (each part
  once, every instance placed, so CAD opens it as an assembly), a parts list, and the mass of
  the whole.
- **Parameters:** a part declares named numbers with defaults (`"params": { "w": 800 }`) and
  any number in it may be an expression over them (`"=w/2"`, `+ - * /` and brackets), so a
  part stays valid on its own. An assembly instance sets them from the grid
  (`"params": { "w": "B - A - 7" }`); each set of values becomes its own part (`shelf[w=1000]`)
  in the parts list and the STEP.

## A part

The bracket in the quick start is a 2 mm plate of 100 x 60 with an 8 mm hole in the middle,
and a 30 mm flange bent up 90 degrees along base edge 2. A part is a base plate and the
features built on it, in millimetres and degrees; the full description is
[`schema/part.schema.json`](schema/part.schema.json), and the
[demo](https://bas-automation-services.github.io/gusset/) has 18 example parts to start from.

## Crates

| Crate | What |
|---|---|
| `gusset-sheet` | The kernel: `flat::flat_pattern`, `fold::fold` (an exact B-rep), `fold::exact_mass`, `check::check`, `clash::clashes` |
| `gusset-export` | Flat pattern as DXF and SVG (bend notes, punch marks); the folded part as STEP AP214 |
| `gusset-wasm` | All of it for the browser (wasm-bindgen): flat DXF/SVG, STEP, mesh, mass, checks, clashes |
| `gusset-capi` | A C library (`gusset.dll`): `include/gusset.h`, and `dotnet/Gusset.cs` for .NET 8 |
| `gusset-mcp` | An MCP server over stdio, so AI agents can model parts: `build_part`, `flat_svg`, `part_schema` |

```rust
let part: PartSpec = serde_json::from_str(json)?;
let flat = gusset_sheet::flat::flat_pattern(&part)?;   // outline, holes, bend lines
let solid = gusset_sheet::fold::fold(&part)?;           // exact B-rep
let dxf = gusset_export::dxf::flat_dxf(&flat);
let step = gusset_export::step::part_step(&part)?;
```

```csharp
var (volume, area, centre) = Gusset.Mass(json);
File.WriteAllText("flat.dxf", Gusset.FlatDxf(json));
```

## Demo

`demo/` is the static page behind the [live demo](https://bas-automation-services.github.io/gusset/) that runs the kernel as WebAssembly: edit a part, see it folded
and flat, its mass, bend table and shop checks. A part that folds into itself shows the
clash in red, folded and flat.

    wasm-pack build crates/gusset-wasm --target web --release --out-dir ../../demo/pkg
    python -m http.server -d demo 8000

## Tests

`cargo test` checks flat patterns, folded solids, mass properties and exports of the main
cases against known values. `examples/measure.rs` prints flat size, flat area and folded
volume of any parts, for comparing with another CAD system; `examples/fuzz.rs` throws random
parts at the kernel.

The geometry kernel is a fork of [OpenGeometry](https://github.com/OpenGeometry-io/OpenGeometry)
(KERNEL.md: why, and what the fork changes).

## License

MPL-2.0.
