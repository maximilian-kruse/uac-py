# Concepts

This page describes the idea of universal atrial coordinates and how uac-py constructs them. The tutorials show the same steps on example data.

## Universal atrial coordinates

The surface of an atrium is a curved two-dimensional manifold with a few openings: the pulmonary veins (PVs), the mitral valve (MV) and the left atrial appendage (LAA). A UAC parameterization represents it in a plane. The surface is cut into *segments* along anatomically defined lines, and every segment is mapped onto its own region of the $(\alpha, \beta)$ plane, the *chart* of the segment. The arrangement of the charts is the same for all patients, so a point has the same coordinates $(\alpha, \beta)$ in every atrium of the same topology. Fields are transferred between patients by identifying points with the same coordinates.

The segments are chosen such that each of them can be mapped onto a convex chart. The map of a segment is computed with mean value coordinates (Floater), which are bijective for a convex boundary. Each segment therefore has a one-to-one correspondence to its chart, without fold-overs.

## Pipeline

The pipeline has three stages, which correspond to the three tutorials.

1. **Construction** ([UAC construction](tutorials/la_construction)). A tagged surface mesh and an anatomy configuration give the charts. The mesh carries an integer tag per cell for each anatomical structure (mitral valve, appendage and the four PVs). The pipeline extracts the boundaries of these structures, places markers and paths on the mesh, cuts it into segments and computes the $(\alpha, \beta)$ coordinates of every segment. The result is a UAC submesh per segment.
2. **Tangent basis** ([Per-cell tangent basis](tutorials/la_basis)). A smooth parameterization of the whole mesh gives every cell a consistent local frame, a basis of its tangent plane. Vector fields on the mesh, such as fiber orientations, can be expressed in this basis by an angle.
3. **Mapping** ([Mapping fibers between patients](tutorials/la_mapping)). A vector field is moved from the mesh of a source patient to its UAC charts with the cell-wise Jacobians, copied to the charts of the target patient (nearest neighbor in $(\alpha, \beta)$), and moved back to the target mesh. The vectors keep their direction relative to the chart axes, while the geometry of each patient is respected. The mapped vectors are normalized to unit length.

## Anatomy configuration

The construction pipeline is generic. The anatomy enters through a configuration of plain data objects, which is written down in a subpackage of `uacpy.anatomies`. A configuration has five parts:

- **Markers** are single mesh vertices, for example the points on the ring of a vein where lines meet.
- **Paths** are lines on the mesh, such as the rim of a vein or a connector between two veins.
- **Parameterizations** place markers at prescribed relative lengths along a path.
- **UAC charts** assign $(\alpha, \beta)$ coordinates to the paths.
- **Segments** are the regions enclosed by paths, which are mapped to the charts.

The entries refer to each other by key sequences, such as `("LIPV", "inner", "mitral")`, so a configuration can be written in any order. The references are resolved when the configuration is linked, and a missing reference is an error at that point. Identifiers are members of enumerations in `uacpy.construction.names`, so a typo fails at import time.

### Left atrium with four pulmonary veins

The included configuration `uacpy.anatomies.left_atrium_4_pvs` describes a left atrium with four PVs, an appendage and a mitral valve. The atrium is cut open along the mitral valve and flattened into a cross-shaped domain with $\alpha \in [0, 3]$ and $\beta \in [0, 2.5]$, plus a separate square patch for the appendage. The four PVs sit in a 2×2 grid in the middle. Lines between the PVs, the appendage and the mitral valve cut the rest of the atrium into segments. There are 20 segments in total: three around each PV, the roof, the anterior and septal regions, the posterior roof and the posterior mitral region, the lateral roof and the lateral mitral region, and the appendage. The module documentation of `uacpy.anatomies.left_atrium_4_pvs` shows the chart layout.

## Checks

Three independent checks guard the result, each of them catching a defect the others cannot:

- `uacpy.construction.check.check_uac_mesh_validity` finds fold-overs in the charts, from the area of their cells.
- `uacpy.construction.check.check_segment_boundary_multiplicity` is purely structural and needs no mesh: every boundary portion that a segment refers to must be shared by one or two segments.
- `uacpy.construction.check.check_uac_tiling` checks that the charts of different segments do not overlap. It does not check for gaps, since the chart has holes at the openings of the veins, the valve and the appendage.
