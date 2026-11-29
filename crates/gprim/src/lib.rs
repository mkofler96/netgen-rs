//! Geometric primitives of netgen: a port of `libsrc/gprim`.
//!
//! | Module | Upstream |
//! |---|---|
//! | [`point`] | `Point<D>`, `Vec<D>` (`geomobjects.hpp`), operators (`geomops.hpp`), helpers (`geomfuncs.hpp`) |
//! | [`math`] | ngcore's `sin`, `cos`, `atan2`, `acos`, `cbrt` (`core/simd_math.hpp`), which netgen uses instead of libm |
//! | [`mat`] | `Mat<H,W>`, products, `CalcInverse`, `Det`, `EigenValues`, `StableSolve` |
//! | [`bbox`] | `Box<D>`, `BoxSphere<D>` |
//! | [`geom3d`] | `geom3d.cpp` helpers and the 2D angle functions of `geom2d.cpp` |
//! | [`geomtest3d`] | `geomtest3d.cpp`: intersection tests, circumcenters, distances |
//! | [`transform`] | `Transformation<D>` (`transform3d.hpp`) |
//! | [`adtree`] | `Point3dTree`, `BoxTree` (`adtree.hpp`) |
//!
//! ## Fidelity
//!
//! The port keeps upstream's arithmetic: same operation order, same
//! tolerances, same quirks (each documented where it occurs). The golden tests
//! in `tests/golden.rs` check results **bit for bit** against the C++ build.
//! Keep it that way: when a refactor changes a result, it must be a deliberate,
//! documented change.
//!
//! ## Not ported (yet)
//!
//! - Legacy duplicates nothing outside gprim needs: `Transformation3d`,
//!   `ADTree`, `ADTree3Div/M/F/FM`, `ADTree6`, `T_ADTree`, `ROTDenseMatrix3D`.
//! - `Box3d` / `Box3dSphere` (37 uses, mostly older meshing code). They differ
//!   from `Box<3>` in details (1-based corner numbering, `inner` halved), so
//!   they will be ported or folded into [`bbox::BBox`] together with their
//!   call sites.
//! - `Line2d`, `TRIANGLE2D` and the other legacy 2D classes of `geom2d.hpp`.
//! - `DelaunayTree` (only used by `meshing/delaunay*.cpp`).
//! - `spline.hpp` / `splinegeometry.hpp`: they belong with the `geom2d` and
//!   `csg` geometry modules.
//! - Generic scalar types (`Point<D, SIMD<double>>`): everything is `f64`.

pub mod adtree;
pub mod bbox;
pub mod geom3d;
pub mod geomtest3d;
pub mod mat;
pub mod math;
pub mod point;
pub mod transform;

pub use adtree::{BoxTree, PointTree3};
pub use bbox::{BBox, BoxSphere};
pub use mat::{Inverse, Mat, Mat2, Mat3};
pub use point::{dist, dist2, Point, Point2, Point3, Vec2, Vec3, Vector};
pub use transform::Transformation;

/// ngcore's `min2`: `if a < b { a } else { b }`.
///
/// Unlike [`f64::min`] it returns `b` when the arguments compare equal (so
/// `min2(0.0, -0.0)` is `-0.0`) or when either is NaN. Use it wherever
/// upstream uses `min2`, so results stay bit-identical.
#[inline]
pub fn min2(a: f64, b: f64) -> f64 {
    if a < b {
        a
    } else {
        b
    }
}

/// ngcore's `max2`: `if a > b { a } else { b }`. See [`min2`].
#[inline]
pub fn max2(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}
