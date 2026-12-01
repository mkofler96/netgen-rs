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

impl crate::Mesh {
    /// Sets the curved flags of the surface and volume elements from the
    /// curving (`SetCurved (GetCurvedElements().IsCurved (...))`, as
    /// `BuildCurvedElements` and `Load` do). Needs an up-to-date topology
    /// numbering.
    pub fn update_curved_flags(&mut self) {
        use crate::{ElementType, PointIndex};
        use std::collections::HashMap;
        let t = self.topology_numbering();
        let edge_of: HashMap<[PointIndex; 2], usize> = t.edges.iter().enumerate().map(|(i, e)| (*e, i)).collect();
        let face_of: HashMap<Vec<PointIndex>, usize> = t
            .faces
            .iter()
            .enumerate()
            .map(|(i, f)| {
                let mut k: Vec<PointIndex> = f.iter().copied().filter(|p| p.is_valid()).collect();
                k.sort();
                (k, i)
            })
            .collect();
        let c = &self.curved;
        let ecount = |a: PointIndex, b: PointIndex| -> i32 {
            let k = if a < b { [a, b] } else { [b, a] };
            let e = edge_of[&k];
            c.edgecoeffsindex[e + 1] - c.edgecoeffsindex[e]
        };
        let fcount = |v: &[PointIndex]| -> i32 {
            let mut k = v.to_vec();
            k.sort();
            let f = face_of[&k];
            c.facecoeffsindex[f + 1] - c.facecoeffsindex[f]
        };
        let surf: Vec<bool> = self
            .surface_elements()
            .iter()
            .map(|el| {
                if el.typ() != ElementType::Trig {
                    return true;
                }
                if !c.ishighorder {
                    return false;
                }
                let mut ndof = 3;
                if c.order > 1 {
                    for e in el.typ().edges() {
                        ndof += ecount(el[e[0] as usize], el[e[1] as usize]);
                    }
                    ndof += fcount(el.vertices());
                }
                ndof > 3
            })
            .collect();
        let vol: Vec<bool> = self
            .volume_elements()
            .iter()
            .map(|el| {
                if el.typ() != ElementType::Tet {
                    return true;
                }
                let mut ndof = 4;
                if c.order > 1 {
                    for e in el.typ().edges() {
                        ndof += ecount(el[e[0] as usize], el[e[1] as usize]);
                    }
                    for f in el.typ().faces() {
                        let v: Vec<PointIndex> = f[..3].iter().map(|&k| el[k as usize]).collect();
                        ndof += fcount(&v);
                    }
                }
                ndof > 4
            })
            .collect();
        for (i, curved) in surf.into_iter().enumerate() {
            self.surface_element_mut(crate::index::SurfaceElementIndex::from_usize(i))
                .expect("element")
                .set_curved(curved);
        }
        for (i, curved) in vol.into_iter().enumerate() {
            self.volume_element_mut(crate::index::ElementIndex::from_usize(i)).expect("element").set_curved(curved);
        }
    }
}
