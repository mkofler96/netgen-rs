//! Meshing of 2D spline geometries (`genmesh2d.cpp`): the curves are
//! divided by the mesh size (`PartitionBoundary`), each domain is meshed by
//! the advancing front (or as a tensor-product grid), then the mesh is
//! optimized.

use std::fmt;

use netgen_gprim::adtree::PointTree3;
use netgen_gprim::{dist, dist2, min2, Box3d, Point2, Point3, Vec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::{
    EdgeRegion, Element0d, Element2d, ElementType, FaceRegion, FaceRegionIndex, Mesh, PointGeomInfo, PointIndex,
    PointType, Segment, SurfaceElementIndex, VertexRegionIndex,
};
use netgen_meshing::boundarylayer::{finalize_boundary_layers_2d, insert_boundary_layers_2d};
use netgen_meshing::meshfunc2d::optimize_2d;
use netgen_meshing::meshing2::{Meshing2, Meshing2Result};
use netgen_meshing::params::{MeshSizePoint, MeshingParameters};

use crate::{SplineGeometry2d, SplineSegExt};

/// Why meshing a 2D geometry failed.
#[derive(Clone, Debug, PartialEq)]
pub enum MeshFromSpline2dError {
    /// The advancing front gave up on a domain (upstream's "meshing
    /// failed").
    MeshingFailed {
        /// The domain (1-based).
        domain: i32,
    },
    /// Inserting a boundary layer failed.
    BoundaryLayer(String),
    /// Delaunay meshing (`mp.delaunay2d`) found a point in no circumcircle
    /// (upstream's "point not in any circle", with the 1-based number of
    /// the point in the temporary mesh).
    PointNotInAnyCircle(i32),
}

impl fmt::Display for MeshFromSpline2dError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MeshingFailed { domain } => write!(f, "meshing failed (domain {domain})"),
            Self::BoundaryLayer(s) => f.write_str(s),
            Self::PointNotInAnyCircle(p) => write!(f, "point not in any circle {p}"),
        }
    }
}

impl std::error::Error for MeshFromSpline2dError {}

fn p3(p: Point2) -> Point3 {
    Point3::from([p[0], p[1], 0.0])
}

fn pidx(pi: PointIndex) -> usize {
    pi.idx().expect("invalid point index")
}

/// The division of `spline` by the mesh size, as arc lengths
/// (`CalcPartition`): the size is sampled at `4^k` points and graded until
/// neighbouring samples differ by less than a factor 2, then the curve is
/// divided into pieces of equal integrated `1/h`.
fn calc_partition(spline: &SplineSegExt, mp: &MeshingParameters, mesh: &Mesh, elto0: f64) -> Vec<f64> {
    let mut n: usize = 1;
    let mut xi: Vec<Point2> = Vec::new();
    let mut hi: Vec<f64> = Vec::new();
    let mut not_fine_enough = 2;
    while not_fine_enough > 0 && n < 10000 {
        not_fine_enough -= 1;
        n *= 4;
        xi.resize(n, Point2::default());
        hi.resize(n, 0.0);
        for i in 0..n {
            xi[i] = spline.seg.point((i as f64 + 0.5) / n as f64);
            hi[i] = mesh.get_h(p3(xi[i]), 1);
        }
        // limit slope
        let a = 1.0 / elto0;
        let gradh = if mp.grading < a { mp.grading } else { a };
        for i in 0..n - 1 {
            let hnext = hi[i] + gradh * (xi[i + 1] - xi[i]).length();
            if hnext > 2.0 * hi[i] {
                not_fine_enough = 2;
            }
            if hnext < hi[i + 1] {
                hi[i + 1] = hnext;
            }
        }
        let mut i = n - 1;
        while i > 1 {
            let hnext = hi[i] + gradh * (xi[i - 1] - xi[i]).length();
            if hnext > 2.0 * hi[i] {
                not_fine_enough = 2;
            }
            if hnext < hi[i - 1] {
                hi[i - 1] = hnext;
            }
            i -= 1;
        }
    }

    let len = spline.length();
    let dt = len / n as f64;
    let mut sum = 0.0;
    for i in 1..=n {
        sum += dt / hi[i - 1];
    }
    let mut nel = (sum + 0.5) as i32;
    if nel == 0 {
        nel = 1;
    }
    let fperel = sum / f64::from(nel);

    let mut points = vec![0.0];
    let mut i = 1;
    let mut oldf = 0.0;
    let mut j = 1;
    while j <= n && i < nel {
        let fun = hi[j - 1];
        let f = oldf + dt / fun;
        while f64::from(i) * fperel < f && i < nel {
            points.push(dt * (j - 1) as f64 + (f64::from(i) * fperel - oldf) * fun);
            i += 1;
        }
        oldf = f;
        j += 1;
    }
    points.push(len);
    points
}

/// The point of `layer` near `p` in the tree (the last one found), within
/// `1e-4 h` per coordinate.
fn find_point(mesh: &Mesh, tree: &PointTree3<PointIndex>, p: Point3, v: Vec3, layer: i32) -> PointIndex {
    let mut found = PointIndex::INVALID;
    for pk in tree.get_intersecting(&(p - v), &(p + v)) {
        if mesh.points()[pidx(pk)].layer() == layer {
            found = pk;
        }
    }
    found
}

/// Divides curve `segnr` (1-based) into segments (`Partition`), reusing
/// points already in `tree`.
fn partition(
    spline: &SplineSegExt,
    layer: i32,
    mp: &MeshingParameters,
    elto0: f64,
    mesh: &mut Mesh,
    tree: &mut PointTree3<PointIndex>,
    segnr: i32,
) {
    let n = 100;
    let mut ed = EdgeRegion::default();
    ed.set_edgenr(segnr);
    ed.set_surfnr(0, spline.leftdom);
    ed.set_surfnr(1, spline.rightdom);
    ed.set_domain_in(spline.leftdom);
    ed.set_domain_out(spline.rightdom);
    ed.name.set(Some("default".to_owned()));
    ed.set_sing_edge_left(spline.hpref_left);
    ed.set_sing_edge_right(spline.hpref_right);
    let edsi = mesh.add_edge_descriptor(ed);
    mesh.edge_descriptor_mut(edsi).unwrap_or_else(|| unreachable!()).set_index(FaceRegionIndex::from_nr1(spline.bc));

    let curvepoints = calc_partition(spline, mp, mesh, elto0);
    let dt = 1.0 / f64::from(n);
    let mut j = 1;
    let mut pold = spline.seg.point(0.0);
    let mut lold = 0.0;
    let mut oldmark = pold;
    let mut edgelengthold = 0.0;
    for i in 1..=n {
        let p = spline.seg.point(f64::from(i) * dt);
        let l = lold + dist(&p, &pold);
        while j < curvepoints.len() && (l >= curvepoints[j] || i == n) {
            let frac = (curvepoints[j] - lold) / (l - lold);
            let edgelength = f64::from(i) * dt + (frac - 1.0) * dt;
            let mark = spline.seg.point(edgelength);
            let mark3 = p3(mark);
            let oldmark3 = p3(oldmark);
            let h = mesh.get_h(oldmark3, 1);
            let v = Vec3::splat(1e-4 * h);
            let mut pi1 = find_point(mesh, tree, oldmark3, v, layer);
            let mut pi2 = find_point(mesh, tree, mark3, v, layer);
            if !pi1.is_valid() {
                pi1 = mesh.add_point_with(oldmark3, layer, PointType::Inner);
                tree.insert(&oldmark3, pi1);
            }
            if !pi2.is_valid() {
                pi2 = mesh.add_point_with(mark3, layer, PointType::Inner);
                tree.insert(&mark3, pi2);
            }
            let mut seg = Segment::new(pi1, pi2);
            seg.epgeominfo_mut(0).dist = edgelengthold;
            seg.epgeominfo_mut(1).dist = edgelength;
            seg.set_index(edsi);
            mesh.add_segment(seg);
            oldmark = mark;
            edgelengthold = edgelength;
            j += 1;
        }
        pold = p;
        lold = l;
    }
}

impl SplineGeometry2d {
    /// Copies the edge mesh of curve `from` to curve `to` (both 1-based) by
    /// parameter, identifying the points periodically (`CopyEdgeMesh`).
    fn copy_edge_mesh(&self, from: i32, to: i32, mesh: &mut Mesh, tree: &mut PointTree3<PointIndex>) {
        let np = mesh.points().len();
        let mut mappoints = vec![PointIndex::INVALID; np];
        let mut param = vec![0.0; np];
        let (pmin, pmax) = mesh.get_box(-1);
        let diam2 = dist2(&pmin, &pmax);
        let edgenr = |mesh: &Mesh, seg: &Segment| {
            if mesh.has_edge_descriptor(seg) {
                mesh.edge_descriptor(seg.index()).map_or(-1, EdgeRegion::edgenr)
            } else {
                -1
            }
        };
        for seg in mesh.segments() {
            if edgenr(mesh, seg) == from {
                mappoints[pidx(seg[0])] = seg[0];
                param[pidx(seg[0])] = seg.epgeominfo(0).dist;
                mappoints[pidx(seg[1])] = seg[1];
                param[pidx(seg[1])] = seg.epgeominfo(1).dist;
            }
        }
        let mut mapped = false;
        for i in 0..np {
            if !mappoints[i].is_valid() {
                continue;
            }
            let newp3 = p3(self.splines[to as usize - 1].seg.point(param[i]));
            let mut npi = PointIndex::INVALID;
            for (k, mp) in mesh.points().iter().enumerate() {
                if dist2(mp.point(), &newp3) < 1e-12 * diam2 {
                    npi = PointIndex::from_usize(k);
                }
            }
            if !npi.is_valid() {
                npi = mesh.add_point(newp3);
                tree.insert(&newp3, npi);
            }
            mappoints[i] = npi;
            mesh.identifications_mut().add(PointIndex::from_usize(i), npi, to);
            mapped = true;
        }
        if mapped {
            mesh.identifications_mut().set_type(to, IdType::PERIODIC);
        }

        let tos = &self.splines[to as usize - 1];
        let mut ed = EdgeRegion::default();
        ed.set_edgenr(to);
        ed.set_surfnr(0, tos.leftdom);
        ed.set_surfnr(1, tos.rightdom);
        ed.set_domain_in(tos.leftdom);
        ed.set_domain_out(tos.rightdom);
        ed.name.set(Some("default".to_owned()));
        let copy_edsi = mesh.add_edge_descriptor(ed);
        mesh.edge_descriptor_mut(copy_edsi)
            .unwrap_or_else(|| unreachable!())
            .set_index(FaceRegionIndex::from_nr1(tos.bc));

        let nseg = mesh.segments().len();
        for i in 0..nseg {
            let seg = mesh.segments()[i];
            if edgenr(mesh, &seg) == from {
                let mut nseg = Segment::new(mappoints[pidx(seg[0])], mappoints[pidx(seg[1])]);
                nseg.epgeominfo_mut(0).dist = param[pidx(seg[0])];
                nseg.epgeominfo_mut(1).dist = param[pidx(seg[1])];
                nseg.set_index(copy_edsi);
                mesh.add_segment(nseg);
            }
        }
    }

    /// Meshes the curves (`PartitionBoundary`): mesh size restrictions from
    /// points, curves and curvature, a point per curve end, then the curves
    /// divided or copied.
    fn partition_boundary(&self, mp: &MeshingParameters, h: f64, mesh: &mut Mesh) {
        let (bmin, bmax) = self.bounding_box();
        let d = dist(&bmin, &bmax);
        let pmin = Point3::from([bmin[0], bmin[1], -d]);
        let pmax = Point3::from([bmax[0], bmax[1], d]);
        let mut tree: PointTree3<PointIndex> = PointTree3::new(&pmin, &pmax);

        let mut layers: Vec<i32> = self.splines.iter().map(|s| s.layer).collect();
        for (i, s) in self.splines.iter().enumerate() {
            for dom in [s.leftdom, s.rightdom] {
                if dom != 0 {
                    layers[i] = self.domain_layer(dom);
                }
            }
        }

        // mesh size restrictions
        for point in &self.geompoints {
            mesh.restrict_local_h(p3(point.p), point.hmax, 1);
        }
        for s in &self.splines {
            let gp1 = s.seg.start_pi();
            let gp2 = s.seg.end_pi();
            let a = h / gp1.refatpoint;
            let h1 = if a < gp1.hmax { a } else { gp1.hmax };
            mesh.restrict_local_h(p3(gp1.p), h1, 1);
            let a = h / gp2.refatpoint;
            let h2 = if a < gp2.hmax { a } else { gp2.hmax };
            mesh.restrict_local_h(p3(gp2.p), h2, 1);

            let len = s.length();
            mesh.restrict_local_h_line(p3(gp1.p), p3(gp2.p), len / mp.segmentsperedge, 1);

            let a = h / s.reffak;
            let mut hcurve = if a < s.hmax { a } else { s.hmax };
            let hl = self.domain_maxh(s.leftdom);
            if hl > 0.0 {
                hcurve = min2(hcurve, hl);
            }
            let hr = self.domain_maxh(s.rightdom);
            if hr > 0.0 {
                hcurve = min2(hcurve, hr);
            }

            // skip curvature restrictions for straight lines
            if s.seg.max_curvature() == 0.0 {
                mesh.restrict_local_h_line(p3(gp1.p), p3(gp2.p), hcurve, 1);
            } else {
                let np = 1000;
                let mut t = 0.5 / f64::from(np);
                while t < 1.0 {
                    let x = s.seg.point(t);
                    let hc = 1.0 / mp.curvaturesafety / (1e-99 + s.curvature(t));
                    mesh.restrict_local_h(p3(x), min2(hc, hcurve), 1);
                    t += 1.0 / f64::from(np);
                }
            }
        }
        for mspnt in &mp.meshsize_points {
            mesh.restrict_local_h(mspnt.pnt, mspnt.h, mspnt.layer);
        }

        // add point elements
        for point in &self.geompoints {
            if !point.name.is_empty() {
                let newp = p3(point.p);
                let npi = mesh.add_point_with(newp, 1, PointType::Fixed);
                mesh.add_locked_point(npi);
                let mut el = Element0d::new(npi, VertexRegionIndex::from_nr1(npi.nr1()));
                el.name = point.name.clone();
                mesh.set_cd2_name(npi.nr1(), &point.name);
                mesh.pointelements.push(el);
                tree.insert(&newp, npi);
            }
        }

        // first add all vertices (for compatible orientation on periodic bnds)
        let diam2 = dist2(&pmin, &pmax);
        for (i, s) in self.splines.iter().enumerate() {
            for gp in [s.seg.start_pi(), s.seg.end_pi()] {
                let newp = p3(gp.p);
                let layer = layers[i];
                let mut npi = PointIndex::INVALID;
                for (k, mp) in mesh.points().iter().enumerate() {
                    if dist2(mp.point(), &newp) < 1e-12 * diam2 && mp.layer() == layer {
                        npi = PointIndex::from_usize(k);
                    }
                }
                if !npi.is_valid() {
                    npi = mesh.add_point_with(newp, layer, PointType::Inner);
                    tree.insert(&newp, npi);
                    mesh.add_locked_point(npi);
                    mesh.pointelements.push(Element0d::new(npi, VertexRegionIndex::from_nr1(npi.nr1())));
                    mesh.set_cd2_name(npi.nr1(), "");
                }
            }
        }

        for (i, s) in self.splines.iter().enumerate() {
            if s.copyfrom == -1 {
                partition(s, layers[i], mp, self.elto0, mesh, &mut tree, i as i32 + 1);
            } else {
                self.copy_edge_mesh(s.copyfrom, i as i32 + 1, mesh, &mut tree);
            }
        }
    }
}

/// The edge descriptor of `seg`.
fn edge_of<'m>(mesh: &'m Mesh, seg: &Segment) -> &'m EdgeRegion {
    mesh.edge_descriptor(seg.index()).expect("segment without edge descriptor")
}

/// Meshes domain `domnr` as a tensor-product grid of quads: its boundary
/// must have four corners (points between two edge descriptors).
fn tensor_mesh_domain(geometry: &SplineGeometry2d, mesh: &mut Mesh, domnr: i32, bnp: usize) {
    let mut nextpi = vec![PointIndex::INVALID; bnp];
    let mut si1 = vec![-1i32; bnp];
    let mut si2 = vec![-1i32; bnp];
    for seg in mesh.segments() {
        let ed = edge_of(mesh, seg);
        let (mut p1, mut p2) = (PointIndex::INVALID, PointIndex::INVALID);
        if ed.domain_in() == domnr {
            p1 = seg[0];
            p2 = seg[1];
        }
        if ed.domain_out() == domnr {
            p1 = seg[1];
            p2 = seg[0];
        }
        if !p1.is_valid() {
            continue;
        }
        nextpi[pidx(p1)] = p2;
        let index = seg.index().nr1();
        for q in [p1, p2] {
            let q = pidx(q);
            if si1[q] != index && si2[q] != index {
                si2[q] = si1[q];
                si1[q] = index;
            }
        }
    }
    let next = |pi: PointIndex| nextpi[pidx(pi)];
    let corner = |pi: PointIndex| si2[pidx(pi)] != -1;
    let c1 = PointIndex::from_usize(si2.iter().position(|&s| s != -1).expect("tensor domain without corners"));
    let (mut nex, mut ney) = (1usize, 1usize);
    let mut c2 = next(c1);
    while !corner(c2) {
        c2 = next(c2);
        nex += 1;
    }
    let mut c3 = next(c2);
    while !corner(c3) {
        c3 = next(c3);
        ney += 1;
    }
    let mut c4 = next(c3);
    while !corner(c4) {
        c4 = next(c4);
    }

    let w = nex + 1;
    let mut pts = vec![PointIndex::INVALID; w * (ney + 1)];
    let walk = |from: PointIndex, to: PointIndex, f: &mut dyn FnMut(usize, PointIndex)| {
        let mut i = 0;
        let mut pi = from;
        while pi != to {
            f(i, pi);
            pi = next(pi);
            i += 1;
        }
    };
    walk(c1, c2, &mut |i, pi| pts[i] = pi);
    walk(c2, c3, &mut |i, pi| pts[w * i + nex] = pi);
    walk(c3, c4, &mut |i, pi| pts[w * (ney + 1) - i - 1] = pi);
    walk(c4, c1, &mut |i, pi| pts[w * (ney - i)] = pi);

    let pt = |mesh: &Mesh, pi: PointIndex| *mesh.points()[pidx(pi)].point();
    let mut ix = 0;
    let mut pix = next(c1);
    while pix != c2 {
        let px = pt(mesh, pix);
        let mut iy = 0;
        let mut piy = next(c2);
        while piy != c3 {
            let lam = dist(&pt(mesh, piy), &pt(mesh, c2)) / dist(&pt(mesh, c3), &pt(mesh, c2));
            let pix1 = pts[w * ney + ix + 1];
            let pnew = px + lam * (pt(mesh, pix1) - px);
            pts[w * (iy + 1) + ix + 1] = mesh.add_point_with(pnew, 1, PointType::Fixed);
            piy = next(piy);
            iy += 1;
        }
        pix = next(pix);
        ix += 1;
    }

    for i in 0..ney {
        for j in 0..nex {
            let mut el = Element2d::new(ElementType::Quad).unwrap_or_else(|_| unreachable!());
            el[0] = pts[i * w + j];
            el[1] = pts[i * w + j + 1];
            el[2] = pts[(i + 1) * w + j + 1];
            el[3] = pts[(i + 1) * w + j];
            el.set_index(FaceRegionIndex::from_nr1(domnr));
            mesh.add_surface_element(el);
        }
    }
    if let Some(m) = geometry.material(domnr) {
        mesh.set_material(domnr, m);
    }
}

/// Meshes a 2D spline geometry (`SplineGeometry2d::GenerateMesh` and
/// `MeshFromSpline2D`): the curves are divided by the mesh size, each
/// domain is meshed by the advancing front (quads for `mp.quad` or quad
/// domains) or as a tensor-product grid, then the mesh is optimized twice
/// (`smcm` and `Smcm`, half of `mp.optsteps2d` each).
///
/// # Errors
///
/// If the advancing front gives up on a domain, a boundary layer fails, or
/// Delaunay meshing (`mp.delaunay2d`) finds a point in no circle.
///
/// # Panics
///
/// If a tensor-product domain does not have four corners.
pub fn mesh_from_spline_2d(
    geometry: &SplineGeometry2d,
    mesh: &mut Mesh,
    mparam: &MeshingParameters,
) -> Result<(), MeshFromSpline2dError> {
    let mut mp = mparam.clone();
    for &(pnt, h) in &geometry.restricted_h {
        mp.meshsize_points.push(MeshSizePoint { pnt, h, layer: 1 });
    }
    mesh_from_spline_2d_with(geometry, mesh, &mp, geometry)
}

/// `MeshFromSpline2D` itself, as nglib calls it: without the geometry's
/// restricted mesh sizes, and optimized with `optgeo`, the mesh's geometry
/// upstream (for a mesh without one, the base geometry, whose zero normals
/// and failing projections leave the mesh unchanged).
///
/// # Errors
///
/// As [`mesh_from_spline_2d`].
///
/// # Panics
///
/// As [`mesh_from_spline_2d`].
pub fn mesh_from_spline_2d_with(
    geometry: &SplineGeometry2d,
    mesh: &mut Mesh,
    mparam: &MeshingParameters,
    optgeo: &dyn netgen_meshing::geometry::SurfaceGeometry,
) -> Result<(), MeshFromSpline2dError> {
    let mut mp = mparam.clone();

    let (mut bmin, mut bmax) = geometry.bounding_box();
    let inc = 1e-2 * dist(&bmin, &bmax);
    for k in 0..2 {
        bmin[k] -= inc;
        bmax[k] += inc;
    }
    let diam = dist(&bmin, &bmax);
    if diam < mp.maxh {
        mp.maxh = diam;
    }
    mesh.set_dimension(2);
    let pmin = Point3::from([bmin[0], bmin[1], -diam]);
    let pmax = Point3::from([bmax[0], bmax[1], diam]);
    mesh.set_local_h_box(pmin, pmax, mp.grading, 1);
    mesh.set_global_h(mp.maxh);

    geometry.partition_boundary(&mp, mp.maxh, mesh);

    mesh.calc_local_h(mp.grading, 1);

    let bl_infos = insert_boundary_layers_2d(mesh, &mp.boundary_layers, &[])
        .map_err(|e| MeshFromSpline2dError::BoundaryLayer(e.to_string()))?;

    // marks mesh points for hp-refinement
    for gp in &geometry.geompoints {
        if gp.hpref != 0.0 {
            let mut mindist = 1e99;
            let mut mpi = None;
            let gp3 = p3(gp.p);
            for (k, mpt) in mesh.points().iter().enumerate() {
                let d2 = dist2(&gp3, mpt.point());
                if d2 < mindist {
                    mpi = Some(k);
                    mindist = d2;
                }
            }
            if let Some(k) = mpi {
                mesh.point_mut(PointIndex::from_usize(k)).unwrap_or_else(|| unreachable!()).set_singularity(gp.hpref);
            }
        }
    }

    let mut maxdomnr = 0;
    for seg in mesh.segments() {
        let ed = edge_of(mesh, seg);
        maxdomnr = maxdomnr.max(ed.domain_in()).max(ed.domain_out());
    }
    let mut is_layer_domain = vec![false; maxdomnr as usize + 1];
    for info in &bl_infos {
        if info.new_domain <= maxdomnr {
            is_layer_domain[info.new_domain as usize] = true;
        }
    }

    let mut dom2seg: Vec<Vec<usize>> = vec![Vec::new(); maxdomnr as usize + 1];
    for (si, seg) in mesh.segments().iter().enumerate() {
        let ed = edge_of(mesh, seg);
        dom2seg[ed.domain_in() as usize].push(si);
        if ed.domain_in() != ed.domain_out() {
            dom2seg[ed.domain_out() as usize].push(si);
        }
    }

    mesh.clear_face_descriptors();
    for i in 1..=maxdomnr {
        mesh.add_face_descriptor(FaceRegion::new(i, 0, 0, i));
    }

    for edi in 0..mesh.edge_descriptors().len() {
        let ed = &mut mesh.edge_descriptors_mut()[edi];
        let enr = ed.edgenr();
        // not from the geometry, e.g. in front of a boundary layer
        if enr < 1 || enr as usize > geometry.splines.len() {
            continue;
        }
        let name = geometry.bc_name(geometry.splines[enr as usize - 1].bc).to_owned();
        ed.name.set(Some(name));
    }

    let bnp = mesh.points().len();
    let hquad = mp.quad;

    for domnr in 1..=maxdomnr {
        if geometry.domain_tensor_meshing(domnr) {
            tensor_mesh_domain(geometry, mesh, domnr, bnp);
        }
    }

    for domnr in 1..=maxdomnr {
        if is_layer_domain[domnr as usize] || geometry.domain_tensor_meshing(domnr) {
            continue;
        }
        let mut h = mp.maxh;
        if geometry.domain_maxh(domnr) > 0.0 {
            h = geometry.domain_maxh(domnr);
        }
        let oldnf = mesh.surface_elements().len();
        mp.quad = hquad || geometry.domain_quad_meshing(domnr);

        let mut meshing = Meshing2::new(geometry, &mp, &Box3d::from_points(&pmin, &pmax));
        let mut added = vec![false; mesh.points().len()];
        let mut cnt = 0;
        for &si in &dom2seg[domnr as usize] {
            let seg = mesh.segments()[si];
            let ed = edge_of(mesh, &seg);
            if ed.domain_in() == domnr || ed.domain_out() == domnr {
                for pi in [seg[0], seg[1]] {
                    if !added[pidx(pi)] {
                        meshing.add_point(*mesh.points()[pidx(pi)].point(), pi, None, true);
                        cnt += 1;
                        added[pidx(pi)] = true;
                    }
                }
            }
        }
        let gi = PointGeomInfo { trignum: 1, ..PointGeomInfo::default() };
        for &si in &dom2seg[domnr as usize] {
            let seg = mesh.segments()[si];
            let ed = edge_of(mesh, &seg);
            if ed.domain_in() == domnr {
                meshing.add_boundary_element(seg[0], seg[1], &gi, &gi);
            }
            if ed.domain_out() == domnr {
                meshing.add_boundary_element(seg[1], seg[0], &gi, &gi);
            }
        }

        if mp.delaunay2d && cnt > 1 {
            meshing.delaunay(mesh, domnr, &mp).map_err(|e| MeshFromSpline2dError::PointNotInAnyCircle(e.0.nr1()))?;
        } else if meshing.generate_mesh(mesh, &mp, h, domnr, 1) != Meshing2Result::Ok {
            return Err(MeshFromSpline2dError::MeshingFailed { domain: domnr });
        }
        for sei in oldnf..mesh.surface_elements().len() {
            mesh.surface_element_mut(SurfaceElementIndex::from_usize(sei))
                .unwrap_or_else(|| unreachable!())
                .set_index(FaceRegionIndex::from_nr1(domnr));
        }
        if let Some(m) = geometry.material(domnr) {
            mesh.set_material(domnr, m);
        }
    }
    mesh.compress();

    mp.quad = hquad;
    let hsteps = mp.optsteps2d;
    mp.optimize2d = "smcm".into();
    mp.optsteps2d = hsteps / 2;
    optimize_2d(mesh, optgeo, &mp, FaceRegionIndex::INVALID);
    mp.optimize2d = "Smcm".into();
    mp.optsteps2d = (hsteps + 1) / 2;
    optimize_2d(mesh, optgeo, &mp, FaceRegionIndex::INVALID);

    finalize_boundary_layers_2d(mesh, &bl_infos);

    mesh.compress();
    mesh.order_elements();
    Ok(())
}
