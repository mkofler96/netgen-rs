//! The JCMwave format (`writejcm.cpp`): tetrahedra and prisms, with
//! periodic boundary triangles and quads.

use std::path::Path;

use netgen_mesh::cpp_io::Ostream;
use netgen_mesh::element::Element;
use netgen_mesh::index::PointIndex;
use netgen_mesh::Mesh;

use crate::writeuser::{bcprop, pt};
use crate::{save, FormatError, WriteOptions};

fn signed_volume(mesh: &Mesh, el: &Element) -> f64 {
    let p0 = pt(mesh, el[0]);
    let d = |k: usize| pt(mesh, el[k]) - p0;
    let (a, b, c) = (d(1), d(2), d(3));
    let (dx1, dx2, dx3) = (a[0], b[0], c[0]);
    let (dy1, dy2, dy3) = (a[1], b[1], c[1]);
    let (dz1, dz2, dz3) = (a[2], b[2], c[2]);
    (dy1 * dz2 - dz1 * dy2) * dx3 + (dz1 * dx2 - dx1 * dz2) * dy3 + (dx1 * dy2 - dy1 * dx2) * dz3
}

/// `WriteJCMFormat`; meshes the format cannot hold give no file, or a
/// truncated one where upstream stops after opening it.
pub fn write_jcm_format(mesh: &Mesh, path: &Path, _opts: &WriteOptions) -> Result<(), FormatError> {
    if mesh.dimension() != 3 {
        return Ok(());
    }
    let bc_at_infinity = 0;
    let np = mesh.points().len();
    let ids = mesh.identifications();
    let maps = [ids.map(1, np, false), ids.map(2, np, false), ids.map(3, np, false)];
    let idm = |m: usize, p: PointIndex| maps[m][p.idx().expect("point")];
    let ne = mesh.volume_elements().len();
    let mut ntets = 0;
    let mut nprisms = 0;
    for el in mesh.volume_elements() {
        if el.np() == 4 {
            ntets += 1;
            for j in 0..4 {
                for jj in 0..4 {
                    if (0..3).any(|m| idm(m, el[j]) == el[jj]) {
                        return Ok(());
                    }
                }
            }
        } else if el.np() == 6 {
            nprisms += 1;
        }
    }
    if ne != ntets + nprisms {
        return Ok(());
    }
    let nse = mesh.surface_elements().len();
    let mut on_tetras = vec![false; np];
    for el in mesh.volume_elements() {
        if el.np() == 4 {
            for &p in el.pnums() {
                on_tetras[p.idx().expect("point")] = true;
            }
        }
    }
    let ot = |p: PointIndex| on_tetras[p.idx().expect("point")];
    let boundary = |el: &netgen_mesh::element::Element2d| {
        let fd = mesh.face_descriptor(el.index()).expect("face descriptor");
        fd.domain_in() == 0 || fd.domain_out() == 0
    };
    let mut nbtri = 0;
    let mut nbquad = 0;
    for el in mesh.surface_elements() {
        if el.np() == 3 && boundary(el) {
            nbtri += 1;
        } else if el.np() == 4 && boundary(el) {
            nbquad += 1;
        }
    }
    let mut o = Ostream::default();
    o.precision(6);
    o.fixed();
    o.showpoint();
    o.s("/* <BLOBHead>\n__BLOBTYPE__=Grid\n__OWNER__=JCMwave\n<I>SpaceDim=3\n<I>ManifoldDim=3\n<I>NRefinementSteps=0\n");
    o.s("<I>NPoints=").i(np as i64).s("\n");
    o.s("<I>NTetrahedra=").i(ntets as i64).s("\n");
    o.s("<I>NPrisms=").i(nprisms as i64).s("\n");
    o.s("<I>NBoundaryTriangles=").i(nbtri).s("\n");
    o.s("<I>NBoundaryQuadrilaterals=").i(nbquad).s("\n");
    o.s("*/\n\n# output from Netgen\n\n");
    for i in 1..=mesh.n_domains() {
        o.s("#").s(mesh.region_name(3, i)).s(": Material ID = ").i(i).s("\n");
    }
    o.s("# Points\n");
    for (i, mp) in mesh.points().iter().enumerate() {
        let p = mp.point();
        o.i(i as i64 + 1).s("\n");
        o.f(p[0]).s("e-6\n").f(p[1]).s("e-6\n").f(p[2]).s("e-6\n\n");
    }
    o.s("\n# Tetrahedra\n");
    let put = |o: &mut Ostream, el: &Element, order: &[usize]| {
        for &k in order {
            o.i(el[k].nr1()).s("\n");
        }
    };
    for el in mesh.volume_elements() {
        if el.np() == 4 {
            let vol = signed_volume(mesh, el);
            put(&mut o, el, if vol > 0.0 { &[0, 1, 2, 3] } else { &[1, 0, 2, 3] });
            o.i(el.index().nr1()).s("\n\n");
        }
    }
    o.s("\n# Prisms\n");
    for el in mesh.volume_elements() {
        if el.np() == 6 {
            let vol = signed_volume(mesh, el);
            if ot(el[0]) && ot(el[1]) && ot(el[2]) {
                put(&mut o, el, if vol > 0.0 { &[0, 1, 2, 3, 4, 5] } else { &[2, 1, 0, 5, 4, 3] });
            } else if ot(el[3]) && ot(el[4]) && ot(el[5]) {
                put(&mut o, el, if vol < 0.0 { &[3, 4, 5, 0, 1, 2] } else { &[5, 4, 3, 2, 1, 0] });
            } else {
                return save(path, o);
            }
            o.i(el.index().nr1()).s("\n\n");
        }
    }
    // upstream counts every direction into npid1
    let npid1: usize = maps.iter().map(|m| m.iter().filter(|p| p.is_valid()).count()).sum();
    o.s("\n# Boundary triangles\n");
    o.s("# Number of identified points in 1-direction: ").i(npid1 as i64).s("\n");
    o.s("# Number of identified points in 2-direction: 0\n");
    o.s("# Number of identified points in 3-direction: 0\n");
    let ident_dir = |pnums: &[PointIndex]| (0..3).find(|&m| pnums.iter().all(|&p| idm(m, p).is_valid()));
    for el in mesh.surface_elements() {
        if el.np() == 3 && boundary(el) {
            o.s("# T\n");
            for &p in el.pnums() {
                o.i(p.nr1()).s("\n");
            }
            let bc = bcprop(mesh, el.index());
            o.i(if bc == bc_at_infinity { 1000 } else { bc }).s("\n");
            if bc == bc_at_infinity {
                o.s("-2\n\n");
            } else if let Some(m) = ident_dir(el.pnums()) {
                o.s("-1\n");
                for &p in el.pnums() {
                    o.i(idm(m, p).nr1()).s("\n");
                }
                o.s("\n");
            } else {
                o.s("1\n\n");
            }
        }
    }
    o.s("\n# Boundary quadrilaterals\n");
    // kept from the previous quad if none of the cases applies, like upstream
    let mut ct = 0;
    for el in mesh.surface_elements() {
        if el.np() == 4 && boundary(el) {
            if ot(el[0]) && ot(el[1]) {
                ct = 0;
            } else if ot(el[1]) && ot(el[2]) {
                ct = 1;
            } else if ot(el[2]) && ot(el[3]) {
                ct = 2;
            } else if ot(el[3]) && ot(el[0]) {
                ct = 3;
            }
            let order: Vec<usize> = (0..4).map(|j| (j + ct) % 4).collect();
            for &k in &order {
                o.i(el[k].nr1()).s("\n");
            }
            let bc = bcprop(mesh, el.index());
            o.i(bc).s("\n");
            if bc == bc_at_infinity {
                o.s("-2\n\n");
            } else if let Some(m) = ident_dir(el.pnums()) {
                o.s("-1\n");
                for &k in &order {
                    o.i(idm(m, el[k]).nr1()).s("\n");
                }
                o.s("\n");
            } else {
                o.s("1\n\n");
            }
        }
    }
    save(path, o)
}
