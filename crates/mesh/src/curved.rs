//! The coefficients of curved (high-order) elements as a mesh stores them
//! (`CurvedElements` of `curvedelems.hpp`, its `DoArchive` layout): per
//! topology edge and face its polynomial order and the coefficients of its
//! bubble functions, which `netgen-meshing` computes from the geometry
//! (`BuildCurvedElements`).

use netgen_gprim::Vec3;

/// Curved element coefficients (`CurvedElements`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CurvedElements {
    /// Polynomial order of each topology edge.
    pub edgeorder: Vec<i32>,
    /// Polynomial order of each topology face.
    pub faceorder: Vec<i32>,
    /// First coefficient of each edge, one more entry at the end.
    pub edgecoeffsindex: Vec<i32>,
    /// First coefficient of each face, one more entry at the end.
    pub facecoeffsindex: Vec<i32>,
    /// Edge bubble coefficients.
    pub edgecoeffs: Vec<Vec3>,
    /// Face bubble coefficients.
    pub facecoeffs: Vec<Vec3>,
    /// Weights of rational second-order edges.
    pub edgeweight: Vec<f64>,
    /// The order.
    pub order: i32,
    /// Rational splines?
    pub rational: bool,
    /// Are the elements of higher order (`IsHighOrder`)?
    pub ishighorder: bool,
}

impl CurvedElements {
    /// Order 1, not rational, not high order (`CurvedElements(mesh)`).
    pub fn new() -> Self {
        Self { order: 1, ..Self::default() }
    }
}
