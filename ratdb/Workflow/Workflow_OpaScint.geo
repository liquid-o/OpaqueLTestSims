// C: 30 x 30 x 40 mm liquid, 2 mm acrylic shell, nine continuous 100 mm fibres.
// World is mother of shell, liquid and each fibre outer layer. Through-holes exactly match outer radius.
// Source (3,3,0) is in liquid, not a fibre. Ends z = +/-50 mm; vessel ends +/-22 mm.

{
  name: "GEO",
  index: "world",
  run_range: [0, 0],
  mother: "",
  type: "box",
  material: "workflow_air",
  size: [40.0, 40.0, 70.0],
  position: [0.0, 0.0, 0.0],
  color: [0.8, 0.8, 0.8, 0.1],
  invisible: 1
}

{
  name: "GEO",
  index: "vessel",
  run_range: [0, 0],
  mother: "world",
  type: "perfbox",
  material: "workflow_acrylic",
  size: [17.0, 17.0, 22.0],
  thickness: 2.0,
  position: [0.0, 0.0, 0.0],
  r_hole: [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5],
  x_hole: [-10.0, 0.0, 10.0, -10.0, 0.0, 10.0, -10.0, 0.0, 10.0],
  y_hole: [-10.0, -10.0, -10.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0],
  color: [0.7, 0.85, 1.0, 0.22]
}

{
  name: "GEO",
  index: "scintillator",
  run_range: [0, 0],
  mother: "world",
  type: "perfbox",
  material: "workflow_opaque",
  size: [15.0, 15.0, 20.0],
  position: [0.0, 0.0, 0.0],
  r_hole: [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5],
  x_hole: [-10.0, 0.0, 10.0, -10.0, 0.0, 10.0, -10.0, 0.0, 10.0],
  y_hole: [-10.0, -10.0, -10.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0],
  color: [0.9, 0.8, 0.25, 0.2]
}

{
  name: "GEO",
  index: "fibre_00_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [-10.0, -10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_00_inner",
  run_range: [0, 0],
  mother: "fibre_00_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_00_core",
  run_range: [0, 0],
  mother: "fibre_00_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_01_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [0.0, -10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_01_inner",
  run_range: [0, 0],
  mother: "fibre_01_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_01_core",
  run_range: [0, 0],
  mother: "fibre_01_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_02_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [10.0, -10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_02_inner",
  run_range: [0, 0],
  mother: "fibre_02_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_02_core",
  run_range: [0, 0],
  mother: "fibre_02_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_03_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [-10.0, 0.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_03_inner",
  run_range: [0, 0],
  mother: "fibre_03_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_03_core",
  run_range: [0, 0],
  mother: "fibre_03_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_04_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_04_inner",
  run_range: [0, 0],
  mother: "fibre_04_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_04_core",
  run_range: [0, 0],
  mother: "fibre_04_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_05_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [10.0, 0.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_05_inner",
  run_range: [0, 0],
  mother: "fibre_05_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_05_core",
  run_range: [0, 0],
  mother: "fibre_05_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_06_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [-10.0, 10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_06_inner",
  run_range: [0, 0],
  mother: "fibre_06_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_06_core",
  run_range: [0, 0],
  mother: "fibre_06_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_07_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [0.0, 10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_07_inner",
  run_range: [0, 0],
  mother: "fibre_07_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_07_core",
  run_range: [0, 0],
  mother: "fibre_07_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

{
  name: "GEO",
  index: "fibre_08_outer",
  run_range: [0, 0],
  mother: "world",
  type: "tube",
  material: "workflow_fibre_outer",
  r_max: 0.5,
  size_z: 50.0,
  position: [10.0, 10.0, 0.0],
  color: [0.25, 0.45, 0.95, 0.35]
}

{
  name: "GEO",
  index: "fibre_08_inner",
  run_range: [0, 0],
  mother: "fibre_08_outer",
  type: "tube",
  material: "workflow_fibre_inner",
  r_max: 0.48,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.75, 0.85, 0.45]
}

{
  name: "GEO",
  index: "fibre_08_core",
  run_range: [0, 0],
  mother: "fibre_08_inner",
  type: "tube",
  material: "workflow_fibre_core_wls",
  r_max: 0.46,
  size_z: 50.0,
  position: [0.0, 0.0, 0.0],
  color: [0.15, 0.85, 0.25, 1.0]
}

