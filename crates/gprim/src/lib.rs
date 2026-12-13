//! Geometric primitives of netgen: a port of `libsrc/gprim`.
//!
//! | Module | Upstream |
//! |---|---|
//! | [`point`] | `Point<D>`, `Vec<D>` (`geomobjects.hpp`), operators (`geomops.hpp`), helpers (`geomfuncs.hpp`) |
//! | [`math`] | ngcore's `sin`, `cos`, `atan2`, `acos`, `cbrt` (`core/simd_math.hpp`), which netgen uses instead of libm |
//! | [`mat`] | `Mat<H,W>`, products, `CalcInverse`, `Det`, `EigenValues`, `StableSolve` |
//! | [`bbox`] | `Box<D>`, `BoxSphere<D>` |
//! | [`box3d`] | the legacy `Box3d` |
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
//! - `Box3dSphere`. (`Box3d` is in [`box3d`], ported with the volume mesher
//!   that uses it.)
//! - `Line2d`, `TRIANGLE2D` and the other legacy 2D classes of `geom2d.hpp`.
//! - `DelaunayTree<3>` (the 3D Delaunay mesher searches a [`BoxTree`]);
//!   the 2D tree is [`DelaunayTree2`].
//! - `spline.hpp` / `splinegeometry.hpp`: they belong with the `geom2d` and
//!   `csg` geometry modules.
//! - Generic scalar types (`Point<D, SIMD<double>>`): everything is `f64`.

pub mod adtree;
pub mod bbox;
pub mod box3d;
pub mod fxhash;
pub mod geom3d;
pub mod geomtest3d;
pub mod hilbert;
pub mod mat;
pub mod math;
pub mod point;
pub mod predicates;
pub mod spline;
pub mod spline3d;
pub mod transform;

pub use adtree::{BoxTree, DelaunayTree2, PointTree3};
pub use bbox::{BBox, BoxSphere};
pub use box3d::Box3d;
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
