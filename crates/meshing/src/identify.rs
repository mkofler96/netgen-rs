//! Shape identifications of a geometry (`ShapeIdentification`,
//! `GeometryShape::identifications` / `primary` / `primary_to_me` and
//! `NetgenGeometry::ProcessIdentifications` of `basegeom.cpp`).
//!
//! A face identified with another by a transformation (a periodic boundary)
//! is meshed by mapping its primary's mesh instead of meshing it, and its
//! edges and vertices follow: [`NetgenGeometry::process_identifications`]
//! derives the identifications of the edges and vertices from those of the
//! faces and finds every shape's primary, the identified shape with the
//! smallest number, with the transformation from it.

use std::collections::BTreeMap;

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::transform::Transformation;
use netgen_gprim::{dist, BBox, Point3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::PointIndex;

use crate::basegeom::{GeometryEdge, NetgenGeometry};

/// One identification of a shape with another (`ShapeIdentification`).
#[derive(Clone, Debug)]
pub struct ShapeIdentification {
    /// The identified shape (number in its kind).
    pub from: usize,
    /// The shape it is identified with.
    pub to: usize,
    /// The map from `from` to `to`, if any.
    pub trafo: Option<Transformation<3>>,
    /// The kind of identification.
    pub typ: IdType,
    /// Its name.
    pub name: String,
}

/// The identifications of one kind of shapes (vertices, edges or faces).
#[derive(Clone, Debug, Default)]
pub struct Identified {
    /// Per shape, its identifications (empty: none).
    pub idents: Vec<Vec<ShapeIdentification>>,
    /// Per shape, its primary (empty: every shape is its own).
    pub primary: Vec<usize>,
    /// Per shape, the map from its primary to it (`primary_to_me`).
    pub primary_to_me: Vec<Option<Transformation<3>>>,
}

impl Identified {
    /// The identifications of shape `i`.
    pub fn of(&self, i: usize) -> &[ShapeIdentification] {
        self.idents.get(i).map_or(&[], Vec::as_slice)
    }

    /// The primary of shape `i`.
    pub fn primary(&self, i: usize) -> usize {
        self.primary.get(i).copied().unwrap_or(i)
    }

    /// The map from shape `i`'s primary to it.
    pub fn primary_to_me(&self, i: usize) -> Option<Transformation<3>> {
        self.primary_to_me.get(i).copied().flatten()
    }

    fn push(&mut self, n: usize, i: usize, ident: ShapeIdentification) {
        if self.idents.len() < n {
            self.idents.resize(n, Vec::new());
        }
        self.idents[i].push(ident);
    }

    /// Appends each identification `s -> t` to `t` as well
    /// (`mirror_identifications`).
    fn mirror(&mut self, n: usize) {
        for i in 0..self.idents.len() {
            let mut k = 0;
            while k < self.idents[i].len() {
                let ident = self.idents[i][k].clone();
                if ident.from == i && ident.to != i {
                    self.push(n, ident.to, ident);
                }
                k += 1;
            }
        }
    }

    /// Finds every shape's primary (`find_primary`): repeatedly, a shape
    /// takes an identified shape's primary if that has a smaller number,
    /// combining the transformations.
    fn find_primary(&mut self, n: usize) {
        self.primary = (0..n).collect();
        self.primary_to_me = vec![None; n];
        let identity = Transformation::translation(netgen_gprim::Vec3::splat(0.0));
        let mut changed = true;
        while changed {
            changed = false;
            for s in 0..n {
                for k in 0..self.of(s).len() {
                    let ident = self.idents[s][k].clone();
                    let need_inverse = ident.from == s;
                    let other = if need_inverse { ident.to } else { ident.from };
                    if self.primary[other] < self.primary[s] {
                        self.primary[s] = self.primary[other];
                        if let Some(t) = ident.trafo {
                            let trafo = if need_inverse { t.inverse() } else { t };
                            if self.primary_to_me[s].is_none() {
                                self.primary_to_me[s] = Some(identity);
                            }
                            if self.primary_to_me[other].is_none() {
                                self.primary_to_me[other] = Some(identity);
                            }
                            let o = self.primary_to_me[other].unwrap_or(identity);
                            self.primary_to_me[s] = Some(Transformation::combine(&trafo, &o));
                            changed = true;
                        }
                    }
                }
            }
        }
    }
}

/// The identifications of a geometry's shapes.
#[derive(Clone, Debug, Default)]
pub struct GeometryIdentifications {
    /// Of the vertices.
    pub vertices: Identified,
    /// Of the edges.
    pub edges: Identified,
    /// Of the faces.
    pub faces: Identified,
}

/// Points in boxes, one tree per index (`PointTree`).
pub(crate) struct PointTree {
    trees: BTreeMap<i32, BoxTree<3, PointIndex>>,
    bbox: BBox<3>,
}

impl PointTree {
    pub(crate) fn new(bbox: BBox<3>) -> Self {
        Self { trees: BTreeMap::new(), bbox }
    }

    pub(crate) fn insert(&mut self, p: Point3, pi: PointIndex, index: i32) {
        let bb = self.bbox;
        self.trees.entry(index).or_insert_with(|| BoxTree::new(bb.pmin(), bb.pmax())).insert(&p, &p, pi);
    }

    /// The first point at `p` in tree `index`.
    ///
    /// # Panics
    ///
    /// If there is none (upstream throws "cannot find mapped point").
    pub(crate) fn find(&self, p: Point3, index: i32) -> PointIndex {
        let pts = self.trees.get(&index).map(|t| t.get_intersecting(&p, &p)).unwrap_or_default();
        *pts.first().unwrap_or_else(|| panic!("cannot find mapped point {p:?}"))
    }
}

/// Does `trafo` map edge `a` onto edge `b` (`GeometryEdge::IsMappedShape`)?
pub(crate) fn edge_is_mapped(
    geo: &NetgenGeometry,
    a: &dyn GeometryEdge,
    b: &dyn GeometryEdge,
    trafo: &Transformation<3>,
    tol: f64,
) -> bool {
    if a.is_degenerated(tol) || b.is_degenerated(tol) {
        return false;
    }
    if tol < dist(&trafo.apply(&a.center()), &b.center()) {
        return false;
    }
    let vp = |i: usize| geo.vertices[i].point();
    let v0 = trafo.apply(&vp(a.start_vertex()));
    let mut v1 = trafo.apply(&vp(a.end_vertex()));
    let w0 = vp(b.start_vertex());
    let mut w1 = vp(b.end_vertex());
    if dist(&v0, &v1) < tol && dist(&w0, &w1) < tol {
        v1 = trafo.apply(&a.point(0.5));
        w1 = b.point(0.5);
    }
    (dist(&v0, &w0) < tol && dist(&v1, &w1) < tol) || (dist(&v0, &w1) < tol && dist(&v1, &w0) < tol)
}

impl NetgenGeometry {
    /// Identifies face `from` with face `to` (0-based), mapped by `trafo`
    /// (`face.identifications.Append(...)` upstream); call
    /// [`NetgenGeometry::process_identifications`] afterwards.
    pub fn identify_faces(
        &mut self,
        from: usize,
        to: usize,
        trafo: Option<Transformation<3>>,
        typ: IdType,
        name: &str,
    ) {
        let n = self.faces.len();
        self.identifications.faces.push(n, from, ShapeIdentification { from, to, trafo, typ, name: name.to_owned() });
    }

    /// Derives the edges' and vertices' identifications from the faces',
    /// mirrors all of them and finds the primaries
    /// (`ProcessIdentifications`).
    pub fn process_identifications(&mut self) {
        let (nv, ne, nf) = (self.vertices.len(), self.edges.len(), self.faces.len());
        let tol = 1e-6 * self.bounding_box.diam();
        let mut ids = std::mem::take(&mut self.identifications);
        if ids.faces.idents.len() < nf {
            ids.faces.idents.resize(nf, Vec::new());
        }
        if ids.edges.idents.len() < ne {
            ids.edges.idents.resize(ne, Vec::new());
        }
        if ids.vertices.idents.len() < nv {
            ids.vertices.idents.resize(nv, Vec::new());
        }

        for f in 0..nf {
            for ident in ids.faces.of(f).to_vec() {
                for &e in self.faces[ident.from].edges() {
                    for &e_other in self.faces[ident.to].edges() {
                        if let Some(t) = &ident.trafo {
                            if edge_is_mapped(self, self.edges[e].as_ref(), self.edges[e_other].as_ref(), t, tol) {
                                ids.edges.push(
                                    ne,
                                    e,
                                    ShapeIdentification {
                                        from: e,
                                        to: e_other,
                                        trafo: ident.trafo,
                                        typ: ident.typ,
                                        name: ident.name.clone(),
                                    },
                                );
                            }
                        }
                    }
                }
            }
        }

        for e in 0..ne {
            for ident in ids.edges.of(e).to_vec() {
                let Some(t) = ident.trafo else { continue };
                let (from, to) = (&self.edges[ident.from], &self.edges[ident.to]);
                let pfrom = [from.start_vertex(), from.end_vertex()];
                let mut pto = [to.start_vertex(), to.end_vertex()];
                let vp = |i: usize| self.vertices[i].point();
                let p_from0 = t.apply(&vp(from.start_vertex()));
                let p_from1 = t.apply(&vp(from.end_vertex()));
                let p_to0 = vp(to.start_vertex());
                if dist(&p_from1, &p_to0) < dist(&p_from0, &p_to0) {
                    pto.swap(0, 1);
                }
                for i in 0..2 {
                    ids.vertices.push(
                        nv,
                        pfrom[i],
                        ShapeIdentification {
                            from: pfrom[i],
                            to: pto[i],
                            trafo: ident.trafo,
                            typ: ident.typ,
                            name: ident.name.clone(),
                        },
                    );
                }
            }
        }

        ids.vertices.mirror(nv);
        ids.edges.mirror(ne);
        ids.faces.mirror(nf);
        ids.vertices.find_primary(nv);
        ids.edges.find_primary(ne);
        ids.faces.find_primary(nf);
        self.identifications = ids;
    }
}
