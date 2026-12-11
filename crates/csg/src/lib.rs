//! Constructive solid geometry (`libsrc/csg`): solids built from
//! half-space primitives (planes, spheres, cylinders, cones, ellipsoids,
//! tori, bricks) by intersection, union and complement, read from `.geo`
//! files, and meshed: special points are found by box subdivision, edges
//! traced between them, surfaces meshed in tangent planes, and the volume
//! meshed.

pub mod algprim;
pub mod brick;
pub mod csgeom;
pub mod edgeflw;
pub mod extrusion;
pub mod gencyl;
pub mod genmesh;
pub mod identify;
pub mod loadsurf;
pub mod meshsurf;
pub mod parser;
pub mod polyhedra;
pub mod revolution;
pub mod solid;
pub mod specpoin;
pub mod spline3d;
pub mod splinesurface;
pub mod surface;
pub mod triapprox;
pub mod zrefine;
