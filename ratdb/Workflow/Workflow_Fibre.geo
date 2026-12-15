{
name: "GEO",
index: "world",
run_range: [0, 0],

mother: "",
type: "box",
material: "workflow_air",

size: [30.0, 30.0, 70.0],
invisible: 1,
}

//------------------------------------------------//
// Outer cladding
//------------------------------------------------//

{
name: "GEO",
index: "fibre_outer",
run_range: [0, 0],

mother: "world",
type: "tube",
material: "workflow_fibre_outer",

r_max: 0.50,
size_z: 50.0,
position: [0.0, 0.0, 0.0],
color: [0.25, 0.45, 0.95, 0.35],
}

//------------------------------------------------//
// Inner cladding
//------------------------------------------------//

{
name: "GEO",
index: "fibre_inner",
run_range: [0, 0],

mother: "fibre_outer",
type: "tube",
material: "workflow_fibre_inner",

r_max: 0.48,
size_z: 50.0,
position: [0.0, 0.0, 0.0],
color: [0.15, 0.75, 0.85, 0.45],
}

//------------------------------------------------//
// Fibre core
//------------------------------------------------//

{
name: "GEO",
index: "fibre_core",
run_range: [0, 0],

mother: "fibre_inner",
type: "tube",
material: "workflow_fibre_core_clear",

r_max: 0.46,
size_z: 50.0,
position: [0.0, 0.0, 0.0],
color: [0.15, 0.85, 0.25, 1.0],
}
