//! Identifications of surfaces (`identify.hpp` / `identify.cpp`): periodic
//! surfaces get identical meshes, close surfaces are connected by a layer
//! of quads and prisms.

use std::cell::{Cell, RefCell};
use std::collections::HashSet;

use netgen_gprim::point::center2;
use netgen_gprim::{dist, dist2, Point3, Transformation, Vec3};
use netgen_mesh::element::{Element2d, Segment};
use netgen_mesh::identifications::IdType;
use netgen_mesh::index::{FaceRegionIndex, PointIndex};
use netgen_mesh::Mesh;

use crate::csgeom::{CsGeometry, Flags};
use crate::specpoin::SpecialPoint;

/// The data of a close surface identification (`CloseSurfaceIdentification`).
#[derive(Clone, Debug)]
pub struct CloseSurfaces {
    /// First surface.
    pub s1: usize,
    /// Second surface.
    pub s2: usize,
    /// The domain, a top-level object.
    pub domain: Option<usize>,
    /// Refinement levels (`reflevels`).
    pub ref_levels: i32,
    /// Refinement levels at the first surface (`reflevels1`).
    pub ref_levels_s1: i32,
    /// Refinement levels at the second surface (`reflevels2`).
    pub ref_levels_s2: i32,
    /// Relative positions of slices between the surfaces (`slices`).
    pub slices: Vec<f64>,
    eps_n: f64,
    /// Skew direction (`direction`), if given.
    pub direction: Option<Vec3>,
    /// The surfaces of the domain, computed when the geometry is ready.
    domain_surfaces_pre: Vec<i32>,
    dom_surf_valid: Cell<bool>,
}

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
    /// `CloseSurfaceIdentification`
    CloseSurfaces(CloseSurfaces),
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
    domain_surfaces: RefCell<Vec<i32>>,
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

/// The tables the edge calculation gives identifications: per special
/// point the top-level objects its edge enters and the surfaces through it.
pub struct SpecPointTables<'a> {
    /// `specpoint2solid`
    pub tlo: &'a [Vec<usize>],
    /// `specpoint2surface`
    pub surface: &'a [Vec<usize>],
}

impl Identification {
    /// `PeriodicIdentification (nr, geom, s1, s2)` with the identity map.
    pub fn periodic(nr: i32, s1: usize, s2: usize) -> Self {
        let trafo = Transformation::translation(Vec3::new(0., 0., 0.));
        let inv_trafo = trafo.inverse();
        Self {
            nr,
            kind: IdentKind::Periodic { s1, s2, trafo, inv_trafo },
            identfaces: HashSet::new(),
            domain_surfaces: RefCell::new(Vec::new()),
        }
    }

    /// `CloseSurfaceIdentification (nr, geom, s1, s2, domain, flags)`
    ///
    /// # Errors
    ///
    /// If the slices are not ascending in `(0, 1)`.
    pub fn close_surfaces(nr: i32, s1: usize, s2: usize, domain: Option<usize>, flags: &Flags) -> Result<Self, String> {
        let slices = flags.num_list("slices").map(<[f64]>::to_vec).unwrap_or_default();
        for i in 0..slices.len() {
            if (i == 0 && slices[i] <= 0.) || (i > 0 && slices[i] <= slices[i - 1]) || slices[i] >= 1. {
                return Err("slices have to be in ascending order, between 0 and 1".into());
            }
        }
        let direction = flags.num_list("direction").map(|d| {
            let mut v = Vec3::new(d[0], d[1], d[2]);
            v.normalize();
            v
        });
        let cs = CloseSurfaces {
            s1,
            s2,
            domain,
            ref_levels: flags.num("reflevels", 2.) as i32,
            ref_levels_s1: flags.num("reflevels1", 0.) as i32,
            ref_levels_s2: flags.num("reflevels2", 0.) as i32,
            slices,
            eps_n: 1e-6,
            direction,
            domain_surfaces_pre: Vec::new(),
            dom_surf_valid: Cell::new(false),
        };
        Ok(Self {
            nr,
            kind: IdentKind::CloseSurfaces(cs),
            identfaces: HashSet::new(),
            domain_surfaces: RefCell::new(Vec::new()),
        })
    }

    /// Is this a periodic identification?
    pub fn is_periodic(&self) -> bool {
        matches!(self.kind, IdentKind::Periodic { .. })
    }

    /// The surfaces of the domain, as upstream computes them lazily on the
    /// first `Identifiable` call; to be set while the geometry can be
    /// reduced.
    pub fn set_domain_surfaces(&mut self, surfs: Vec<i32>) {
        if let IdentKind::CloseSurfaces(cs) = &mut self.kind {
            cs.domain_surfaces_pre = surfs;
        }
    }

    /// The domain of a close surface identification.
    pub fn domain(&self) -> Option<usize> {
        match &self.kind {
            IdentKind::CloseSurfaces(cs) => cs.domain,
            IdentKind::Periodic { .. } => None,
        }
    }

    /// `IdentifiableCandidate`
    pub fn identifiable_candidate(&self, geom: &CsGeometry, sp1: &SpecialPoint) -> bool {
        let IdentKind::CloseSurfaces(cs) = &self.kind else {
            return true;
        };
        if let Some(d) = cs.domain {
            if !geom.toplevelobjects[d].solid.is_in(&geom.prims, &sp1.p, 1e-6) {
                return false;
            }
        }
        for s in [cs.s1, cs.s2] {
            let surf = geom.surface(s);
            if surf.point_on_surface(&sp1.p, 1e-6) {
                let mut n1 = surf.normal_vector(&sp1.p);
                n1.normalize();
                return (n1 * sp1.v).abs() <= cs.eps_n;
            }
        }
        false
    }

    /// `ShortEdge`
    pub fn short_edge(&self, geom: &CsGeometry, sp1: &SpecialPoint, sp2: &SpecialPoint) -> bool {
        let IdentKind::CloseSurfaces(cs) = &self.kind else {
            return false;
        };
        let on = |s: usize, p: &Point3| geom.surface(s).point_on_surface(p, 1e-6);
        (on(cs.s1, &sp1.p) && on(cs.s2, &sp2.p)) || (on(cs.s1, &sp2.p) && on(cs.s2, &sp1.p))
    }

    /// Can the special points `i1` and `i2` be identified?
    /// (`Identifiable (sp1, sp2, specpoint2solid, specpoint2surface)`)
    pub fn identifiable_sp(
        &self,
        geom: &CsGeometry,
        sp1: &SpecialPoint,
        sp2: &SpecialPoint,
        i1: usize,
        i2: usize,
        tables: &SpecPointTables<'_>,
    ) -> bool {
        match &self.kind {
            IdentKind::Periodic { s1, s2, trafo, .. } => {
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
            IdentKind::CloseSurfaces(cs) => {
                if !cs.dom_surf_valid.get() {
                    cs.dom_surf_valid.set(true);
                    *self.domain_surfaces.borrow_mut() = if cs.domain.is_some() {
                        cs.domain_surfaces_pre.clone()
                    } else {
                        (0..geom.n_surf() as i32).collect()
                    };
                }
                if let Some(d) = cs.domain {
                    if !tables.tlo[i1].contains(&d) || !tables.tlo[i2].contains(&d) {
                        return false;
                    }
                }
                let (s1, s2) = (geom.surface(cs.s1), geom.surface(cs.s2));
                if !s1.point_on_surface(&sp1.p, 1e-6) {
                    return false;
                }
                let mut n1 = s1.normal_vector(&sp1.p);
                n1.normalize();
                if (n1 * sp1.v).abs() > cs.eps_n {
                    return false;
                }
                if !s2.point_on_surface(&sp2.p, 1e-6) {
                    return false;
                }
                let mut n2 = s2.normal_vector(&sp2.p);
                n2.normalize();
                if (n2 * sp2.v).abs() > cs.eps_n {
                    return false;
                }
                let (sf1, sf2) = (&tables.surface[i1], &tables.surface[i2]);
                let domain_surfaces = self.domain_surfaces.borrow();
                let mut joint = false;
                let (mut j, mut k) = (0, 0);
                // upstream reads the first entries without checking for empty lists
                if !sf1.is_empty() && !sf2.is_empty() {
                    loop {
                        let snr1 = sf1[j];
                        let snr2 = sf2[k];
                        if snr1 < snr2 {
                            j += 1;
                            if j == sf1.len() {
                                break;
                            }
                        } else if snr2 < snr1 {
                            k += 1;
                            if k == sf2.len() {
                                break;
                            }
                        } else {
                            if domain_surfaces.contains(&(snr1 as i32)) {
                                let hn1 = geom.surface(snr1).normal_vector(&sp1.p);
                                let hn2 = geom.surface(snr1).normal_vector(&sp2.p);
                                if hn1 * hn2 > 0.0 {
                                    joint = true;
                                    break;
                                }
                            }
                            j += 1;
                            if j == sf1.len() {
                                break;
                            }
                            k += 1;
                            if k == sf2.len() {
                                break;
                            }
                        }
                    }
                }
                if !joint {
                    return false;
                }
                let v = sp2.p - sp1.p;
                let vl = v.length();
                let cl = match cs.direction {
                    Some(d) => (v * d).abs(),
                    None => (v * n1).abs(),
                };
                if cl <= (1. - cs.eps_n * cs.eps_n) * vl {
                    return false;
                }
                let dl = match cs.direction {
                    Some(d) => {
                        let mut v1 = sp1.v - (sp1.v * d) * d;
                        v1.normalize();
                        let mut v2 = sp2.v - (sp2.v * d) * d;
                        v2.normalize();
                        (v1 - v2).length()
                    }
                    None => (sp1.v - sp2.v).length(),
                };
                dl < 0.1
            }
        }
    }

    fn surfaces(&self) -> (usize, usize) {
        match &self.kind {
            IdentKind::Periodic { s1, s2, .. } => (*s1, *s2),
            IdentKind::CloseSurfaces(cs) => (cs.s1, cs.s2),
        }
    }

    /// Can the points be identified? (`Identifiable (p1, p2)`)
    pub fn identifiable_pts(&self, geom: &CsGeometry, p1: &Point3, p2: &Point3) -> bool {
        let (s1, s2) = self.surfaces();
        geom.surface(s1).point_on_surface(p1, 1e-6) && geom.surface(s2).point_on_surface(p2, 1e-6)
    }

    /// The point identified with `pi`, added if missing
    /// (`GetIdentifiedPoint`).
    ///
    /// # Panics
    ///
    /// If `pi` is on neither surface.
    pub fn get_identified_point(&self, geom: &CsGeometry, mesh: &mut Mesh, pi: PointIndex) -> PointIndex {
        let p = pt(mesh, pi);
        let (s1, s2) = self.surfaces();
        let (snew, hp) = match &self.kind {
            IdentKind::Periodic { trafo, inv_trafo, .. } => {
                let (snew, mut hp) = if geom.surface(s1).point_on_surface(&p, 1e-6) {
                    (s2, trafo.apply(&p))
                } else if geom.surface(s2).point_on_surface(&p, 1e-6) {
                    (s1, inv_trafo.apply(&p))
                } else {
                    panic!("GetIdenfifiedPoint: Not possible");
                };
                geom.surface(snew).project(&mut hp);
                (snew, hp)
            }
            IdentKind::CloseSurfaces(cs) => {
                let identmap = mesh.identifications().map(self.nr, mesh.points().len(), false);
                let mapped = identmap[pi.idx().expect("invalid point")];
                if mapped.is_valid() {
                    return mapped;
                }
                let snew = if geom.surface(s1).point_on_surface(&p, 1e-6) {
                    s2
                } else if geom.surface(s2).point_on_surface(&p, 1e-6) {
                    s1
                } else {
                    panic!("GetIdenfifiedPoint: Not possible");
                };
                let mut hp = p;
                match cs.direction {
                    Some(d) => geom.surface(snew).skew_project(&mut hp, &d),
                    None => geom.surface(snew).project(&mut hp),
                }
                (snew, hp)
            }
        };
        let newpi = match mesh.points().iter().position(|q| dist2(q.point(), &hp) < 1e-12) {
            Some(i) => PointIndex::from_usize(i),
            None => mesh.add_point(hp),
        };
        if snew == s2 {
            mesh.identifications_mut().add(pi, newpi, self.nr);
        } else {
            mesh.identifications_mut().add(newpi, pi, self.nr);
        }
        let typ = if self.is_periodic() { IdType::PERIODIC } else { IdType::CLOSESURFACES };
        mesh.identifications_mut().set_type(self.nr, typ);
        newpi
    }

    /// `IdentifyPoints`
    pub fn identify_points(&self, geom: &CsGeometry, mesh: &mut Mesh) {
        match &self.kind {
            IdentKind::Periodic { s1, s2, trafo, .. } => {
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
                                mesh.identifications_mut().add(
                                    PointIndex::from_usize(i),
                                    PointIndex::from_usize(j),
                                    self.nr,
                                );
                            }
                        }
                    }
                }
                mesh.identifications_mut().set_type(self.nr, IdType::PERIODIC);
            }
            IdentKind::CloseSurfaces(cs) => {
                let np = mesh.points().len();
                let points_on_surf2: Vec<usize> = (0..np)
                    .filter(|&i| geom.surface(cs.s2).point_on_surface(&pt(mesh, PointIndex::from_usize(i)), 1e-6))
                    .collect();
                let domain_surfaces = self.domain_surfaces.borrow().clone();
                for i1 in 0..np {
                    let p1 = pt(mesh, PointIndex::from_usize(i1));
                    if let Some(d) = cs.domain {
                        if !geom.toplevelobjects[d].solid.is_in(&geom.prims, &p1, 1e-6) {
                            continue;
                        }
                    }
                    if !geom.surface(cs.s1).point_on_surface(&p1, 1e-6) {
                        continue;
                    }
                    let mut candi2: Option<usize> = None;
                    let mut mindist = 1e10;
                    let mut n1 = geom.surface(cs.s1).normal_vector(&p1);
                    n1.normalize();
                    let surfs_of_p1: Vec<usize> = domain_surfaces
                        .iter()
                        .map(|&j| j as usize)
                        .filter(|&j| geom.surface(j).point_on_surface(&p1, 1e-6))
                        .collect();
                    for &i2 in &points_on_surf2 {
                        if i2 == i1 {
                            continue;
                        }
                        let p2 = pt(mesh, PointIndex::from_usize(i2));
                        let mut n = p2 - p1;
                        n.normalize();
                        let mut joint = false;
                        for &j in &surfs_of_p1 {
                            if geom.surface(j).point_on_surface(&p2, 1e-6) {
                                let hn1 = geom.surface(j).normal_vector(&p1);
                                let hn2 = geom.surface(j).normal_vector(&p2);
                                if hn1 * hn2 > 0.0 {
                                    joint = true;
                                    break;
                                }
                            }
                        }
                        if !joint {
                            continue;
                        }
                        match cs.direction {
                            Some(d) => {
                                if (n * d).abs() > 0.9 {
                                    let p1p2 = p2 - p1;
                                    let ndist = p1p2.length2() - (p1p2 * d) * (p1p2 * d);
                                    if ndist < mindist {
                                        candi2 = Some(i2);
                                        mindist = ndist;
                                    }
                                }
                            }
                            None => {
                                if (n * n1).abs() > 0.9 && dist(&p1, &p2) < mindist {
                                    candi2 = Some(i2);
                                    mindist = dist(&p1, &p2);
                                }
                            }
                        }
                    }
                    if let Some(c) = candi2 {
                        let ids = mesh.identifications_mut();
                        ids.add(PointIndex::from_usize(i1), PointIndex::from_usize(c), self.nr);
                        ids.set_type(self.nr, IdType::CLOSESURFACES);
                    }
                }
            }
        }
    }

    /// The identified face pairs (`IdentifyFaces`).
    pub fn identify_faces(&self, geom: &CsGeometry, mesh: &Mesh) -> HashSet<(i32, i32)> {
        let mut identfaces = HashSet::new();
        let nfd = mesh.nfd() as i32;
        let ids = mesh.identifications();
        let fd = |i: i32| &mesh.face_descriptors()[(i - 1) as usize];
        let segs_match = |fi1: i32, fi2: i32, side: i32| {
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
                    if (ids.used(a[0], b[0]) && ids.used(a[1], b[1])) || (ids.used(a[0], b[1]) && ids.used(a[1], b[0]))
                    {
                        foundother = true;
                        break;
                    }
                }
                if !foundother {
                    return false;
                }
            }
            true
        };
        match &self.kind {
            IdentKind::Periodic { s1, s2, .. } => {
                let (r1, r2) = (geom.surf_ref(*s1), geom.surf_ref(*s2));
                for i in 1..=nfd {
                    for j in 1..=nfd {
                        let surfi = fd(i).surfnr();
                        let surfj = fd(j).surfnr();
                        if surfi == surfj {
                            continue;
                        }
                        if geom.surf_ref(surfi as usize) != r1 || geom.surf_ref(surfj as usize) != r2 {
                            continue;
                        }
                        if segs_match(i, j, 1) && segs_match(j, i, 2) {
                            identfaces.insert(sorted2(i, j));
                        }
                    }
                }
            }
            IdentKind::CloseSurfaces(cs) => {
                let mut s1rep = -1;
                let mut s2rep = -1;
                for i in 0..geom.n_surf() {
                    if geom.surf_ref(i) == geom.surf_ref(cs.s1) {
                        s1rep = geom.surface_class_representant(i as i32);
                    }
                    if geom.surf_ref(i) == geom.surf_ref(cs.s2) {
                        s2rep = geom.surface_class_representant(i as i32);
                    }
                }
                for i in 1..=nfd {
                    let fdi = fd(i);
                    let surfi = fdi.surfnr();
                    if s1rep != surfi {
                        continue;
                    }
                    if let Some(d) = cs.domain {
                        let d = d as i32;
                        if d != fdi.domain_in() - 1 && d != fdi.domain_out() - 1 {
                            continue;
                        }
                    }
                    for j in 1..=nfd {
                        let fdj = fd(j);
                        let surfj = fdj.surfnr();
                        if surfi == surfj || s2rep != surfj {
                            continue;
                        }
                        let mut have_common = false;
                        if fdi.domain_in() != 0
                            && (fdi.domain_in() == fdj.domain_in() || fdi.domain_in() == fdj.domain_out())
                        {
                            have_common = true;
                        }
                        if fdi.domain_out() != 0
                            && (fdi.domain_out() == fdj.domain_in() || fdi.domain_out() == fdj.domain_out())
                        {
                            have_common = true;
                        }
                        if !have_common {
                            continue;
                        }
                        if segs_match(i, j, 1) && segs_match(j, i, 2) {
                            identfaces.insert(sorted2(i, j));
                        }
                    }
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

    /// Copies the surface elements of an identified face onto the face of
    /// `segs`, `flip` choosing which corners to swap for orientation.
    fn copy_identified_face(&self, geom: &CsGeometry, segs: &mut Vec<Segment>, mesh: &mut Mesh, flip: (usize, usize)) {
        let Some(first) = segs.first() else {
            return;
        };
        let facei = seg_fdi(mesh, first);
        let surfnr = mesh.face_descriptors()[(facei - 1) as usize].surfnr();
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
                    let t = newel[flip.0];
                    newel[flip.0] = newel[flip.1];
                    newel[flip.1] = t;
                }
                mesh.add_surface_element(newel);
            }
        }
        if found {
            segs.clear();
        }
    }

    /// Builds the surface elements of the face of `segs` (on surface
    /// `surf`) from the identification; clears `segs` if it did
    /// (`BuildSurfaceElements`).
    pub fn build_surface_elements(&self, geom: &CsGeometry, segs: &mut Vec<Segment>, mesh: &mut Mesh, surf: usize) {
        match &self.kind {
            IdentKind::Periodic { s1, s2, .. } => {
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
                self.copy_identified_face(geom, segs, mesh, (0, 2));
            }
            IdentKind::CloseSurfaces(cs) => {
                let np = mesh.points().len();
                let mut identmap = mesh.identifications().map(self.nr, np, false);
                for i in 0..identmap.len() {
                    let m = identmap[i];
                    if m.is_valid() {
                        identmap[m.idx().expect("point")] = PointIndex::from_usize(i);
                    }
                }
                let valid = |pi: PointIndex| identmap[pi.idx().expect("point")].is_valid();
                let dom_nr = cs.domain.map_or(-1, |d| d as i32);
                let mut found = false;
                for i1 in 0..segs.len() {
                    let s1 = segs[i1];
                    if !(valid(s1[0]) && valid(s1[1])) {
                        continue;
                    }
                    for i2 in 0..i1 {
                        let s2 = segs[i2];
                        if cs.domain.is_some() {
                            let ed1 = mesh.edge_descriptor(s1.index()).expect("edge descriptor");
                            let ed2 = mesh.edge_descriptor(s2.index()).expect("edge descriptor");
                            if !((ed1.domain_in() == dom_nr || ed1.domain_out() == dom_nr)
                                && (ed2.domain_in() == dom_nr || ed2.domain_out() == dom_nr))
                            {
                                continue;
                            }
                        }
                        let ids = mesh.identifications();
                        let nr = self.nr;
                        if (ids.has(s1[0], s2[1], nr) && ids.has(s1[1], s2[0], nr))
                            || (ids.has(s2[0], s1[1], nr) && ids.has(s2[1], s1[0], nr))
                        {
                            let ns = geom.surface(surf).normal_vector(&pt(mesh, s1[0]));
                            let t1 = pt(mesh, s1[1]) - pt(mesh, s1[0]);
                            let nst1 = t1.cross(&ns);
                            let dvec = center2(&pt(mesh, s1[0]), &pt(mesh, s1[1]))
                                - center2(&pt(mesh, s2[0]), &pt(mesh, s2[1]));
                            if nst1 * dvec < 0.0 {
                                continue;
                            }
                            let mut el = Element2d::quad([s1[0], s1[1], s2[0], s2[1]]);
                            let fdi = seg_fdi(mesh, &s1);
                            el.set_index(if fdi > 0 {
                                FaceRegionIndex::from_nr1(fdi)
                            } else {
                                FaceRegionIndex::INVALID
                            });
                            let n = (pt(mesh, el[1]) - pt(mesh, el[0])).cross(&(pt(mesh, el[3]) - pt(mesh, el[0])));
                            if n * ns < 0.0 {
                                let (a, b, c, d) = (el[0], el[1], el[2], el[3]);
                                el[0] = b;
                                el[1] = a;
                                el[2] = d;
                                el[3] = c;
                            }
                            mesh.add_surface_element(el);
                            found = true;
                        }
                    }
                }
                if found {
                    segs.clear();
                } else {
                    // BuildSurfaceElements2
                    let Some(first) = segs.first() else {
                        return;
                    };
                    let facei = seg_fdi(mesh, first);
                    if self.identfaces.iter().any(|&(a, b)| a == facei || b == facei) {
                        self.copy_identified_face(geom, segs, mesh, (1, 2));
                    }
                }
            }
        }
    }
}
