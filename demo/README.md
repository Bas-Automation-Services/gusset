# Gusset Workbench

A static page that runs the kernel as WebAssembly: edit a part as JSON and see it folded,
its flat pattern, mass and bend table; copy the flat DXF or the STEP. JSON with `instances`
is an assembly: its parts are placed on the grid and named planes, with a parts list, the
mass of the whole and a STEP that keeps the product structure.

Build the package next to the page, then serve the folder:

    wasm-pack build crates/gusset-wasm --target web --release --out-dir ../../demo/pkg
    python -m http.server -d demo 8000

The part examples in `index.html` are from Gusset's tests; the two assemblies are made for
the page. An example may carry `"view"`, the direction from the model to the camera.
