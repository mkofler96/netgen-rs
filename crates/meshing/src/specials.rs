//! Special mesh operations (`specials.cpp`).

use netgen_gprim::Box3d;
use netgen_mesh::index::{ElementIndex, PointIndex};
use netgen_mesh::region::FaceRegion;
use netgen_mesh::Mesh;

fn el_box(points: &[netgen_mesh::MeshPoint], pnums: &[PointIndex]) -> Box3d {
    let pt = |p: PointIndex| *points[p.idx().expect("valid point")].point();
    let mut b = Box3d::from_point(&pt(pnums[0]));
    for &p in &pnums[1..] {
        b.add_point(&pt(p));
    }
    b
}

/// `CutOffAndCombine`: removes the tets of `mesh` near the surface mesh
/// `othermesh` (within its local mesh size), and those not connected to
/// `mesh`'s surface any more, locks the points away from the hole, and
/// adds `othermesh`'s points and triangles (on a new face descriptor) as
/// the hole's boundary, locked, for volume meshing.
pub fn cut_off_and_combine(mesh: &mut Mesh, othermesh: &Mesh) {
    let nse = othermesh.surface_elements().len();
    let mut otherbounds = Vec::with_capacity(nse);
    let mut maxh = 0.0f64;
    for sel in othermesh.surface_elements() {
        let mut b = el_box(othermesh.points(), sel.pnums());
        let loch = othermesh.get_h(*othermesh.points()[sel[0].idx().expect("valid point")].point(), 1);
        b.increase(loch);
        if loch > maxh {
            maxh = loch;
        }
        otherbounds.push(b);
    }
    let mut otherbox = Box3d::from_point(othermesh.points()[0].point());
    for p in othermesh.points() {
        otherbox.add_point(p.point());
    }
    otherbox.increase(maxh);
    for i in 0..mesh.volume_elements().len() {
        let b = el_box(mesh.points(), mesh.volume_elements()[i].pnums());
        let remove = b.intersects(&otherbox) && otherbounds.iter().any(|ob| b.intersects(ob));
        if remove {
            mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element").delete();
        }
    }
    let np = mesh.points().len();
    let k = |p: PointIndex| p.idx().expect("valid point");
    let mut connected = vec![false; np];
    for el in mesh.surface_elements() {
        for j in 0..3 {
            connected[k(el[j])] = true;
        }
    }
    loop {
        let mut changed = false;
        for el in mesh.volume_elements() {
            if el[0].is_valid() {
                let has = (0..4).any(|j| connected[k(el[j])]);
                let hasnot = (0..4).any(|j| !connected[k(el[j])]);
                if has && hasnot {
                    changed = true;
                    for j in 0..4 {
                        connected[k(el[j])] = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    for i in 0..mesh.volume_elements().len() {
        let el = mesh.volume_elements()[i];
        if el[0].is_valid() && (0..4).any(|j| !connected[k(el[j])]) {
            mesh.volume_element_mut(ElementIndex::from_usize(i)).expect("element").delete();
        }
    }
    mesh.compress();
    mesh.find_open_elements(0);
    let mut locked = vec![true; mesh.points().len()];
    for el in mesh.open_elements() {
        for j in 0..3 {
            locked[k(el[j])] = false;
        }
    }
    for (i, &l) in locked.iter().enumerate() {
        if l {
            mesh.add_locked_point(PointIndex::from_usize(i));
        }
    }
    let pmat: Vec<PointIndex> = othermesh.points().iter().map(|p| mesh.add_point(*p.point())).collect();
    let fnum = mesh.add_face_descriptor(FaceRegion::new(0, 0, 1, 0));
    for sel in othermesh.surface_elements() {
        let mut tri = *sel;
        for j in 0..3 {
            tri[j] = pmat[k(tri[j])];
        }
        tri.set_index(fnum);
        mesh.add_surface_element(tri);
    }
    for &p in &pmat {
        mesh.add_locked_point(p);
    }
    mesh.calc_surfaces_of_node();
    mesh.calc_local_h(0.3, 1);
}

/// `HelmholtzMesh`: maps the points outside radius `ri` radially so that
/// `ra` goes to `rinf` (upstream reads the three radii from the console).
pub fn helmholtz_mesh(mesh: &mut Mesh, ri: f64, ra: f64, rinf: f64) {
    let det = ri * ra * rinf - ri * ri * rinf;
    let a = (ri - rinf) / det;
    let b = (ri * ri - ra * rinf) / det;
    for mp in mesh.points_mut() {
        let p = *mp.point();
        let rold = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if rold < ri {
            continue;
        }
        let rnew = 1. / (a * rold - b);
        let fac = rnew / rold;
        let mut q = p;
        q[0] *= fac;
        q[1] *= fac;
        q[2] *= fac;
        mp.set_point(q);
    }
}
