//! Identifications of surfaces (`identify.hpp` / `identify.cpp`): periodic
//! surfaces get identical meshes.

use std::collections::HashSet;

use netgen_gprim::{dist2, Point3, Transformation, Vec3};
use netgen_mesh::element::{Element2d, Segment};
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::{FaceRegionIndex, PointIndex};
use netgen_mesh::Mesh;

use crate::csgeom::{CsGeometry, Flags};
use crate::specpoin::SpecialPoint;

/// The kind of an identification.
#[derive(Clone, Debug)]
pub enum IdentKind {
    /// `PeriodicIdentification`: surface `s1` maps to `s2` by `trafo`.
    Periodic {
        /// First surface.
        s1: usize,
        /// Second surface.
        s2: usize,
        /// From `s1` to `s2`.
        trafo: Transformation<3>,
        /// From `s2` to `s1`.
        inv_trafo: Transformation<3>,
    },
    /// `CloseSurfaceIdentification` (not ported yet).
    CloseSurfaces {
        /// First surface.
        s1: usize,
        /// Second surface.
        s2: usize,
        /// The domain, a top-level object.
        domain: Option<usize>,
        /// The flags.
        flags: Flags,
    },
}

/// An identification (`Identification`).
#[derive(Clone, Debug)]
pub struct Identification {
    /// 1-based number.
    pub nr: i32,
    /// The kind.
    pub kind: IdentKind,
    /// Identified face pairs, sorted (`identfaces`).
    pub identfaces: HashSet<(i32, i32)>,
}

fn sorted2(a: i32, b: i32) -> (i32, i32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

fn pt(mesh: &Mesh, pi: PointIndex) -> Point3 {
    *mesh.points()[pi.idx().expect("invalid point")].point()
}

fn seg_fdi(mesh: &Mesh, s: &Segment) -> i32 {
    mesh.edge_descriptor(s.index()).map_or(-1, |ed| ed.index().nr1())
}

impl Identification {
    /// `PeriodicIdentification (nr, geom, s1, s2)` with the identity map.
    pub fn periodic(nr: i32, s1: usize, s2: usize) -> Self {
        let trafo = Transformation::translation(Vec3::new(0., 0., 0.));
        let inv_trafo = trafo.inverse();
        Self { nr, kind: IdentKind::Periodic { s1, s2, trafo, inv_trafo }, identfaces: HashSet::new() }
    }

    /// `CloseSurfaceIdentification (nr, geom, s1, s2, domain, flags)`
    pub fn close_surfaces(nr: i32, s1: usize, s2: usize, domain: Option<usize>, flags: Flags) -> Self {
        Self { nr, kind: IdentKind::CloseSurfaces { s1, s2, domain, flags }, identfaces: HashSet::new() }
    }

    /// Is this a periodic identification?
    pub fn is_periodic(&self) -> bool {
        matches!(self.kind, IdentKind::Periodic { .. })
    }

    /// `IdentifiableCandidate`
    pub fn identifiable_candidate(&self, _sp: &SpecialPoint) -> bool {
        true
    }

    /// `ShortEdge`
    pub fn short_edge(&self, _sp1: &SpecialPoint, _sp2: &SpecialPoint) -> bool {
        false
    }

    /// Can the special points be identified? (`Identifiable (sp1, sp2, ...)`)
    pub fn identifiable_sp(&self, geom: &CsGeometry, sp1: &SpecialPoint, sp2: &SpecialPoint) -> bool {
        let IdentKind::Periodic { s1, s2, trafo, .. } = &self.kind else {
            return false;
        };
        let (s1, s2) = (geom.surface(*s1), geom.surface(*s2));
        if !s1.point_on_surface(&sp1.p, 1e-6) {
            return false;
        }
        let mut n1 = s1.normal_vector(&sp1.p);
        n1 /= n1.length();
        if (n1 * sp1.v).abs() > 1e-3 {
            return false;
        }
        if !s2.point_on_surface(&sp2.p, 1e-6) {
            return false;
        }
        let mut n2 = s2.normal_vector(&sp2.p);
        n2 /= n2.length();
        if (n2 * sp2.v).abs() > 1e-3 {
            return false;
        }
        if (trafo.apply_vec(&sp1.v) - sp2.v).length2() > 1e-12 {
            return false;
        }
        let d2typ = dist2(&sp1.p, &sp2.p);
        if dist2(&trafo.apply(&sp1.p), &sp2.p) < 1e-18 * d2typ {
            return true;
        }
        if dist2(&sp1.p, &trafo.apply(&sp1.p)) < 1e-18 * d2typ {
            let v = sp2.p - sp1.p;
            let vl = v.length();
            let cl = (v * n1).abs();
            let val1 = 1. - cl * cl / (vl * vl);
            let val2 = (sp1.v - sp2.v).length();
            if val1 < 1e-10 && val2 < 1e-6 {
                return true;
            }
        }
        false
    }

    /// Can the points be identified? (`Identifiable (p1, p2)`)
    pub fn identifiable_pts(&self, geom: &CsGeometry, p1: &Point3, p2: &Point3) -> bool {
        let IdentKind::Periodic { s1, s2, .. } = &self.kind else {
            return false;
        };
        geom.surface(*s1).point_on_surface(p1, 1e-6) && geom.surface(*s2).point_on_surface(p2, 1e-6)
    }

    /// The point identified with `pi`, added if missing
    /// (`GetIdentifiedPoint`).
    pub fn get_identified_point(&self, geom: &CsGeometry, mesh: &mut Mesh, pi: PointIndex) -> PointIndex {
        let IdentKind::Periodic { s1, s2, trafo, inv_trafo } = &self.kind else {
            panic!("GetIdentifiedPoint: only periodic identifications are ported");
        };
        let p = pt(mesh, pi);
        let (snew, mut hp) = if geom.surface(*s1).point_on_surface(&p, 1e-6) {
            (*s2, trafo.apply(&p))
        } else if geom.surface(*s2).point_on_surface(&p, 1e-6) {
            (*s1, inv_trafo.apply(&p))
        } else {
            panic!("GetIdenfifiedPoint: Not possible");
        };
        geom.surface(snew).project(&mut hp);
        let newpi = match mesh.points().iter().position(|q| dist2(q.point(), &hp) < 1e-12) {
            Some(i) => PointIndex::from_usize(i),
            None => mesh.add_point(hp),
        };
        if snew == *s2 {
            mesh.identifications_mut().add(pi, newpi, self.nr);
        } else {
            mesh.identifications_mut().add(newpi, pi, self.nr);
        }
        mesh.identifications_mut().set_type(self.nr, IdType::PERIODIC);
        newpi
    }

    /// `IdentifyPoints`
    pub fn identify_points(&self, geom: &CsGeometry, mesh: &mut Mesh) {
        let IdentKind::Periodic { s1, s2, trafo, .. } = &self.kind else {
            return;
        };
        let (p1, p2) = mesh.get_box(-1);
        let eps = 1e-6 * (p2 - p1).length();
        let np = mesh.points().len();
        for i in 0..np {
            let p = pt(mesh, PointIndex::from_usize(i));
            if geom.surface(*s1).point_on_surface(&p, 1e-6) {
                let mut pp = trafo.apply(&p);
                geom.surface(*s2).project(&mut pp);
                for j in 0..np {
                    if dist2(&pt(mesh, PointIndex::from_usize(j)), &pp) < eps {
                        mesh.identifications_mut().add(PointIndex::from_usize(i), PointIndex::from_usize(j), self.nr);
                    }
                }
            }
        }
        mesh.identifications_mut().set_type(self.nr, IdType::PERIODIC);
    }

    /// The identified face pairs (`IdentifyFaces`).
    pub fn identify_faces(&self, geom: &CsGeometry, mesh: &Mesh) -> HashSet<(i32, i32)> {
        let mut identfaces = HashSet::new();
        let IdentKind::Periodic { s1, s2, .. } = &self.kind else {
            return identfaces;
        };
        let (r1, r2) = (geom.surf_ref(*s1), geom.surf_ref(*s2));
        let nfd = mesh.nfd() as i32;
        let ids = mesh.identifications();
        for i in 1..=nfd {
            for j in 1..=nfd {
                let surfi = mesh.face_descriptors()[(i - 1) as usize].surfnr();
                let surfj = mesh.face_descriptors()[(j - 1) as usize].surfnr();
                if surfi == surfj {
                    continue;
                }
                if geom.surf_ref(surfi as usize) != r1 || geom.surf_ref(surfj as usize) != r2 {
                    continue;
                }
                let mut idok = true;
                for side in 1..=2 {
                    if !idok {
                        break;
                    }
                    let (fi1, fi2) = if side == 1 { (i, j) } else { (j, i) };
                    for seg1 in mesh.segments() {
                        if seg_fdi(mesh, seg1) != fi1 {
                            continue;
                        }
                        let mut foundother = false;
                        for seg2 in mesh.segments() {
                            if seg_fdi(mesh, seg2) != fi2 {
                                continue;
                            }
                            let (a, b) = if side == 1 { (seg1, seg2) } else { (seg2, seg1) };
                            if (ids.used(a[0], b[0]) && ids.used(a[1], b[1]))
                                || (ids.used(a[0], b[1]) && ids.used(a[1], b[0]))
                            {
                                foundother = true;
                                break;
                            }
                        }
                        if !foundother {
                            idok = false;
                            break;
                        }
                    }
                }
                if idok {
                    identfaces.insert(sorted2(i, j));
                }
            }
        }
        identfaces
    }

    /// `GetIdentifiedFaces`
    pub fn identified_faces(&self) -> Vec<(i32, i32)> {
        let mut v: Vec<(i32, i32)> = self.identfaces.iter().copied().collect();
        v.sort_unstable();
        v
    }

    /// Copies the surface elements of an identified face; clears `segs`
    /// if it did (`BuildSurfaceElements`).
    pub fn build_surface_elements(&self, geom: &CsGeometry, segs: &mut Vec<Segment>, mesh: &mut Mesh) {
        let IdentKind::Periodic { s1, s2, .. } = &self.kind else {
            return;
        };
        let Some(first) = segs.first() else {
            return;
        };
        let facei = seg_fdi(mesh, first);
        let surfnr = mesh.face_descriptors()[(facei - 1) as usize].surfnr();
        let sr = geom.surf_ref(surfnr as usize);
        if sr != geom.surf_ref(*s1) && sr != geom.surf_ref(*s2) {
            return;
        }
        let mut copy_points: Vec<PointIndex> = Vec::new();
        for sel in mesh.surface_elements() {
            if self.identfaces.contains(&sorted2(facei, sel.index().nr1())) {
                for &p in sel.pnums() {
                    if !copy_points.contains(&p) {
                        copy_points.push(p);
                    }
                }
            }
        }
        copy_points.sort();
        for &p in &copy_points {
            self.get_identified_point(geom, mesh, p);
        }
        let mut found = false;
        let nse = mesh.surface_elements().len();
        for sei in 0..nse {
            let sel = mesh.surface_elements()[sei];
            if self.identfaces.contains(&sorted2(facei, sel.index().nr1())) {
                found = true;
                let mut newel = Element2d::new(sel.typ()).expect("element type");
                newel.set_index(FaceRegionIndex::from_nr1(facei));
                for k in 0..sel.np() {
                    newel[k] = self.get_identified_point(geom, mesh, sel[k]);
                }
                let (q0, q1, q2) = (pt(mesh, newel[0]), pt(mesh, newel[1]), pt(mesh, newel[2]));
                let nt = (q1 - q0).cross(&(q2 - q0));
                let nsurf = geom.surface(surfnr as usize).normal_vector(&q0);
                if nsurf * nt < 0.0 {
                    let t = newel[0];
                    newel[0] = newel[2];
                    newel[2] = t;
                }
                mesh.add_surface_element(newel);
            }
        }
        if found {
            segs.clear();
        }
    }
}
