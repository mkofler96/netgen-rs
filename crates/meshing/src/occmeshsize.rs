//! The mesh size of OpenCascade geometries (`OCCSetLocalMeshSize`,
//! `RestrictHTriangle` and `ComputeH` of `libsrc/occ/occgenmesh.cpp`), over
//! the generic geometry interface: the curvature comes from
//! [`GeometryEdge::curvature`] and [`GeometryFace::curvature_uv`], and the
//! face triangulation OpenCascade's `BRepMesh_IncrementalMesh` builds from
//! [`GeometryFace::uv_triangulation`].
//!
//! Unlike the generic analysis ([`NetgenGeometry::analyse`]) it honours
//! the shapes' maximal sizes and layers, samples every edge by its own
//! division, the edges' curvature on 20 sections, and the faces' curvature
//! on their triangulation, refined where the curvature asks for it.

use netgen_gprim::adtree::BoxTree;
use netgen_gprim::{max2, min2, BBox, Point3};
use netgen_mesh::{Mesh, PointGeomInfo};

use crate::basegeom::{GeometryFace, Line, NetgenGeometry};
use crate::params::MeshingParameters;

/// `IGNORECURVELENGTH`: edges shorter than this get no size from their
/// length (none are, upstream).
const IGNORECURVELENGTH: f64 = 0.0;

/// `VSMALL`.
const VSMALL: f64 = 1e-10;

/// A shape's layer as the mesh's size layer.
fn layer_of(layer: i32) -> usize {
    layer.max(1) as usize
}

/// The mesh size for the curvature `kappa` (`ComputeH`).
pub fn compute_h(kappa: f64, mp: &MeshingParameters) -> f64 {
    let kappa = kappa * mp.curvaturesafety;
    max2(mp.minh, if mp.maxh * kappa < 1.0 { mp.maxh } else { 1.0 / kappa })
}

/// Restricts the mesh size on the parameter triangle `par` of `face` by
/// its curvature, halving the longest side while the size is smaller than
/// it (`RestrictHTriangle`): the curvature is taken at the corners and the
/// centre on every third level.
#[allow(clippy::too_many_arguments)]
pub fn restrict_h_triangle(
    face: &dyn GeometryFace,
    par: [[f64; 2]; 3],
    mesh: &mut Mesh,
    depth: i32,
    mut h: f64,
    layer: usize,
    mp: &MeshingParameters,
) {
    let value = |p: [f64; 2]| face.point(&PointGeomInfo { trignum: 0, u: p[0], v: p[1] });
    let [par0, par1, par2] = par;
    let (pnt0, pnt1, pnt2) = (value(par0), value(par1), value(par2));

    let mut maxside = (pnt0 - pnt1).length();
    let mut ls = 2;
    let aux = (pnt1 - pnt2).length();
    if aux > maxside {
        maxside = aux;
        ls = 0;
    }
    let aux = (pnt2 - pnt0).length();
    if aux > maxside {
        maxside = aux;
        ls = 1;
    }

    let parmid = [(par0[0] + par1[0] + par2[0]) / 3.0, (par0[1] + par1[1] + par2[1]) / 3.0];

    if depth % 3 == 0 {
        let mut curvature = 0.0f64;
        for p in [parmid, par0, par1, par2] {
            match face.curvature_uv(p[0], p[1]) {
                Some(c) => curvature = curvature.max(c),
                None => return,
            }
        }
        if curvature < 1e-3 {
            return;
        }
        h = compute_h(curvature + 1e-10, mp);
        if h < 1e-4 * maxside {
            return;
        }
    }

    if h < maxside && depth < 10 {
        let mid = |a: [f64; 2], b: [f64; 2]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        match ls {
            0 => {
                let pm = mid(par1, par2);
                restrict_h_triangle(face, [pm, par2, par0], mesh, depth + 1, h, layer, mp);
                restrict_h_triangle(face, [pm, par0, par1], mesh, depth + 1, h, layer, mp);
            }
            1 => {
                let pm = mid(par0, par2);
                restrict_h_triangle(face, [pm, par1, par2], mesh, depth + 1, h, layer, mp);
                restrict_h_triangle(face, [pm, par0, par1], mesh, depth + 1, h, layer, mp);
            }
            _ => {
                let pm = mid(par0, par1);
                restrict_h_triangle(face, [pm, par1, par2], mesh, depth + 1, h, layer, mp);
                restrict_h_triangle(face, [pm, par2, par0], mesh, depth + 1, h, layer, mp);
            }
        }
    } else {
        mesh.restrict_local_h(value(parmid), h, layer);
        mesh.restrict_local_h(pnt0, h, layer);
        mesh.restrict_local_h(pnt1, h, layer);
        mesh.restrict_local_h(pnt2, h, layer);
    }
}

impl NetgenGeometry {
    /// Sets up the mesh size of an OpenCascade-style geometry
    /// (`OCCSetLocalMeshSize`, with OpenCascade's default parameters:
    /// no minimal edge length): the solids' maximal sizes, a size tree per
    /// layer over the enlarged bounding box, the vertices' maximal sizes,
    /// every edge divided into `segmentsperedge` pieces (at most its
    /// maximal size), the edges' and faces' curvature, and close edges.
    /// Mesh-size points and files are not supported.
    pub fn occ_set_local_mesh_size(&self, mesh: &mut Mesh, mp: &MeshingParameters) {
        mesh.set_global_h(mp.maxh);
        mesh.set_minimal_h(mp.minh);

        let mut maxhdom = vec![mp.maxh; self.solids.len()];
        let mut maxlayer = 1;
        for (dom, props) in self.solids.iter().enumerate() {
            maxhdom[dom] = min2(maxhdom[dom], props.maxh);
            maxlayer = maxlayer.max(props.layer);
        }
        for f in &self.faces {
            maxlayer = maxlayer.max(f.properties().layer);
        }
        for e in &self.edges {
            maxlayer = maxlayer.max(e.properties().layer);
        }
        mesh.set_max_h_domain(&maxhdom);

        let mut bb = self.bounding_box;
        bb.increase(bb.diam() / 10.0);

        if !mp.uselocalh {
            return;
        }
        for layer in 1..=maxlayer {
            mesh.set_local_h_box(*bb.pmin(), *bb.pmax(), mp.grading, layer_of(layer));
        }
        for v in &self.vertices {
            let props = v.properties();
            if props.maxh < 1e99 {
                if let Some(loch) = mesh.local_h_mut(layer_of(props.layer)) {
                    loch.set_h(v.point(), props.maxh);
                }
            }
        }

        // elements per edge
        let mincurvelength = IGNORECURVELENGTH;
        for edge in &self.edges {
            if edge.degenerated() {
                continue;
            }
            let len = edge.length();
            if len < mincurvelength {
                continue;
            }
            let props = edge.properties();
            let mut localh = len / mp.segmentsperedge;
            localh = min2(localh, props.maxh);
            localh = max2(localh, mp.minh);
            let maxj = ((len / localh).ceil() as i32 * 2).max(2);
            for j in 0..=maxj {
                mesh.restrict_local_h(edge.point(f64::from(j) / f64::from(maxj)), localh, layer_of(props.layer));
            }
        }

        // edge curvature
        const NSECTIONS: i32 = 20;
        for edge in &self.edges {
            if edge.degenerated() {
                continue;
            }
            let layer = layer_of(edge.properties().layer);
            for j in 1..=NSECTIONS {
                let s = f64::from(j) / f64::from(NSECTIONS);
                let curvature = edge.curvature(s);
                if curvature >= 1e99 {
                    continue;
                }
                mesh.restrict_local_h(edge.point(s), compute_h(curvature.abs(), mp), layer);
            }
        }

        // face curvature
        for face in &self.faces {
            let Some(tri) = face.uv_triangulation() else { continue };
            let layer = layer_of(face.properties().layer);
            for t in &tri.trigs {
                let par = [tri.uv[t[0]], tri.uv[t[1]], tri.uv[t[2]]];
                restrict_h_triangle(face.as_ref(), par, mesh, 0, 0.0, layer, mp);
            }
        }

        // close edges
        if let Some(closeedgefac) = mp.closeedgefac {
            const SECTIONS: i32 = 100;
            let mut lines: Vec<(Line, usize, usize)> = Vec::new(); // line, layer, edge
            let mut searchtree: BoxTree<3, usize> = BoxTree::new(bb.pmin(), bb.pmax());
            for (en, edge) in self.edges.iter().enumerate() {
                let layer = layer_of(edge.properties().layer);
                if edge.degenerated() {
                    continue;
                }
                let unit = |mut d: netgen_gprim::Vec3| {
                    if d.length() > f64::MIN_POSITIVE {
                        d.normalize();
                    }
                    d
                };
                let mut d0 = unit(edge.tangent(0.0));
                let mut s_start = 0.0;
                for j in 1..=SECTIONS {
                    let s = f64::from(j) / f64::from(SECTIONS);
                    let d1 = unit(edge.tangent(s));
                    let cosalpha = (d0 * d1).abs();
                    if j == SECTIONS || cosalpha < 0.984_807_753_012_208_1 {
                        let line = Line { p0: edge.point(s_start), p1: edge.point(s) };
                        let mut b = BBox::<3>::from_point(line.p0);
                        b.add(&line.p1);
                        searchtree.insert(b.pmin(), b.pmax(), lines.len());
                        lines.push((line, layer, en));
                        s_start = s;
                        d0 = d1;
                    }
                }
            }

            let is_identified_edge = |e0: usize, e1: usize| {
                if e0 == e1 {
                    return true;
                }
                let (a, b) = (&self.edges[e0], &self.edges[e1]);
                let v0 = [a.start_vertex(), a.end_vertex()];
                let v1 = [b.start_vertex(), b.end_vertex()];
                v0.iter().any(|x| v1.contains(x))
            };

            let close = |p: Point3, q: Point3| (p - q).length2() < 1e-15;
            for i in 0..lines.len() {
                let (line, layer, en) = lines[i];
                let mut b = BBox::<3>::from_point(line.p0);
                b.add(&line.p1);
                let maxhline = max2(mesh.get_h(*b.pmin(), layer), mesh.get_h(*b.pmax(), layer));
                b.increase(maxhline);

                let mut mindist = 1e99;
                for num in searchtree.get_intersecting(b.pmin(), b.pmax()) {
                    if i == num {
                        continue;
                    }
                    let (other, olayer, oen) = &lines[num];
                    if layer != *olayer || is_identified_edge(en, *oen) {
                        continue;
                    }
                    if close(line.p0, other.p0)
                        || close(line.p0, other.p1)
                        || close(line.p1, other.p0)
                        || close(line.p1, other.p1)
                    {
                        continue;
                    }
                    mindist = min2(mindist, line.dist(other));
                }
                mindist /= closeedgefac + VSMALL;
                if mindist < 1e-3 * bb.diam() {
                    mindist = 1e-3 * bb.diam();
                }
                mesh.restrict_local_h_line(line.p0, line.p1, mindist, layer);
            }
        }
    }
}
