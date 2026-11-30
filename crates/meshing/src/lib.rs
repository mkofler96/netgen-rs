//! Mesh generation algorithms of netgen: a port of the algorithmic side of
//! `libsrc/meshing`, built on the data structures of `netgen-mesh`.

pub mod adfront2;
pub mod adfront3;
pub mod basegeom;
pub mod bisect;
pub mod boundarylayer;
pub mod curvedelems;
pub mod delaunay;
pub mod delaunay2d;
pub mod findip;
pub mod geometry;
pub mod hpref_tables;
pub mod hprefinement;
pub mod identify;
pub mod improve2;
pub mod improve2gen;
pub mod improve3;
pub mod index;
pub mod linalg;
pub mod meshfunc;
pub mod meshfunc2d;
pub mod meshing2;
pub mod meshing3;
pub mod meshtool;
pub mod mini;
pub mod occmeshsize;
pub mod opti;
pub mod params;
pub mod refine;
pub mod rule2;
pub mod rule3;
pub mod secondorder;
pub mod smoothing2;
pub mod smoothing3;
pub mod surfacechart;
pub mod validate;
