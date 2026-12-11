//! Debugging helpers (`debugging.cpp`): the open elements of a volume
//! mesh, a mesh filtered to the elements around some points, and
//! consistency checks of volume meshes.

use netgen_mesh::index::{ElementIndex, SurfaceElementIndex, VolumeRegionIndex};
use netgen_mesh::{ElementType, Mesh, PointIndex};

use crate::basegeom::MESHCONST_OPTVOLUME;
use crate::improve3::build_edge_list;

fn pidx(p: PointIndex) -> usize {
    p.idx().expect("invalid point")
}

/// A copy of `m` with the open elements of domain `dom` (0: all) as its
/// surface elements (only quads with `only_quads`) and the volume elements
/// touching them, indexed by their number of open points ("1_point" to
/// "4_points") (`GetOpenElements`).
pub fn get_open_elements(m: &Mesh, dom: i32, only_quads: bool) -> Mesh {
    let mut mesh = m.clone();
    let mut interesting = vec![false; mesh.points().len()];
    mesh.find_open_elements(dom);
    let openelements = mesh.open_elements().to_vec();
    for el in &openelements {
        for &p in el.pnums() {
            interesting[pidx(p)] = true;
        }
    }
    for el in mesh.volume_elements_raw_mut() {
        let n = el.pnums().iter().filter(|&&p| interesting[pidx(p)]).count();
        if n == 0 {
            el.delete();
        }
        el.set_index(VolumeRegionIndex::from_nr1(n as i32));
    }
    mesh.set_material(1, "1_point");
    mesh.set_material(2, "2_points");
    mesh.set_material(3, "3_points");
    mesh.set_material(4, "4_points");
    mesh.clear_surface_elements();
    for el in openelements {
        if !only_quads || el.pnums().len() == 4 {
            mesh.add_surface_element(el);
        }
    }
    mesh.compress();
    mesh
}

/// Upstream's removal loop: swap-deletes the deleted entries, visiting
/// each position of the original array once (`i--` on the loop copy has no
/// effect, entries beyond the shrinking size are still visited), so an
/// entry moved into a visited position is not checked again.
fn swap_delete<T: Copy>(els: &mut Vec<T>, deleted: impl Fn(&T) -> bool) {
    let n = els.len();
    let mut size = n;
    for i in 0..n {
        if deleted(&els[i]) && size > 0 {
            els[i] = els[size - 1];
            size -= 1;
        }
    }
    els.truncate(size);
}

/// A copy of `m` without segments, keeping the surface elements `sels`,
/// the volume elements `els` and every element with a point of `points`
/// (`FilterMesh`). Like upstream, the per-face lists are not updated and
/// the mesh is not compressed.
pub fn filter_mesh(m: &Mesh, points: &[PointIndex], sels: &[SurfaceElementIndex], els: &[ElementIndex]) -> Mesh {
    let mut mesh = m.clone();
    mesh.segments_mut().clear();
    let mut keep_point = vec![false; mesh.points().len()];
    for &p in points {
        keep_point[pidx(p)] = true;
    }
    let mut keep = vec![false; mesh.surface_elements().len()];
    for s in sels {
        keep[s.idx().expect("element")] = true;
    }
    for (i, el) in mesh.surface_elements_raw_mut().iter_mut().enumerate() {
        if keep[i] {
            continue;
        }
        if !el.pnums().iter().any(|&p| keep_point[pidx(p)]) {
            el.delete();
        }
    }
    swap_delete(mesh.surface_elements_raw_mut(), |e| e.is_deleted());

    let mut keep = vec![false; mesh.volume_elements().len()];
    for e in els {
        keep[e.idx().expect("element")] = true;
    }
    for (i, el) in mesh.volume_elements_raw_mut().iter_mut().enumerate() {
        if keep[i] {
            continue;
        }
        if !el.pnums().iter().any(|&p| keep_point[pidx(p)]) {
            el.delete();
        }
    }
    swap_delete(mesh.volume_elements_raw_mut(), |e| e.is_deleted());
    mesh
}

/// Checks the mesh after meshing step `step` (`CheckMesh`): after volume
/// optimization no element may have negative volume, and the tets around
/// each inner edge must close up.
///
/// # Errors
///
/// Upstream's exception message, with the details it prints.
pub fn check_mesh(mesh: &mut Mesh, step: i32) -> Result<(), String> {
    if step == MESHCONST_OPTVOLUME {
        let mut msg = String::new();
        for (i, el) in mesh.volume_elements().iter().enumerate() {
            let volume = el.volume(mesh.points());
            if volume < 0.0 {
                msg += &format!("volume of element {i} is negative: {volume}\n");
            }
        }
        if !msg.is_empty() {
            return Err(format!("{msg}Negative volume"));
        }
        check_elements_around_edges(mesh)?;
    }
    Ok(())
}

/// Checks that the tets around each inner edge form one closed ring
/// (`CheckElementsAroundEdges`); edges with other elements around them
/// are skipped.
///
/// # Errors
///
/// "Found error" with the edge's elements and ring.
pub fn check_elements_around_edges(mesh: &mut Mesh) -> Result<(), String> {
    let elementsonnode = mesh.point_to_element_table(None, 0);
    let edges = build_edge_list(mesh, &elementsonnode);
    if mesh.points().len() >= 2 {
        // trigger the build of the boundary edges
        mesh.boundary_edge(PointIndex::from_usize(0), PointIndex::from_usize(1));
    }
    for (pi0, pi1) in edges {
        if mesh.boundary_edge(pi0, pi1) {
            continue;
        }
        let hasbothpoints: Vec<ElementIndex> = elementsonnode[pidx(pi0)]
            .iter()
            .copied()
            .filter(|ei| mesh.volume_elements()[ei.idx().expect("el")].pnums().contains(&pi1))
            .collect();
        let el_of = |ei: ElementIndex| &mesh.volume_elements()[ei.idx().expect("el")];
        if hasbothpoints.iter().any(|&ei| el_of(ei).typ() != ElementType::Tet) {
            continue;
        }
        let nsuround = hasbothpoints.len();
        let mut suroundpts = vec![PointIndex::INVALID; nsuround + 1];
        let mut tetused = vec![false; nsuround];
        tetused[0] = true;
        let el = el_of(hasbothpoints[0]);
        let (mut pi2, mut pi3) = (PointIndex::INVALID, PointIndex::INVALID);
        for &pi in el.pnums() {
            if pi != pi0 && pi != pi1 {
                pi3 = pi2;
                pi2 = pi;
            }
        }
        suroundpts[0] = pi2;
        suroundpts[1] = pi3;
        let detail = |suroundpts: &[PointIndex]| {
            let mut s = format!("hasbothpoints: {:?}\nsuroundpts: {:?}\n", hasbothpoints, suroundpts);
            for &ei in &hasbothpoints {
                s += &format!("{:?}\n", el_of(ei).pnums());
            }
            s
        };
        for i in 2..=nsuround {
            let oldpi = suroundpts[i - 1];
            let mut newpi = PointIndex::INVALID;
            for k in 0..nsuround {
                if newpi.is_valid() {
                    break;
                }
                if tetused[k] {
                    continue;
                }
                let nel = el_of(hasbothpoints[k]);
                for k2 in 0..4 {
                    if newpi.is_valid() {
                        break;
                    }
                    if nel[k2] == oldpi {
                        let nr = nel[0].nr1() - pi0.nr1() + nel[1].nr1() - pi1.nr1() + nel[2].nr1() - oldpi.nr1()
                            + nel[3].nr1();
                        newpi = PointIndex::from_nr1(nr);
                        tetused[k] = true;
                        suroundpts[i] = newpi;
                        let mut nelpts = [nel[0], nel[1], nel[2], nel[3]];
                        let mut check = [pi0, pi1, oldpi, newpi];
                        nelpts.sort();
                        check.sort();
                        if check != nelpts {
                            return Err(format!(
                                "Found error\ni = {i}\noldpi = {oldpi:?}\nnewpi = {newpi:?}\n{}",
                                detail(&suroundpts)
                            ));
                        }
                    }
                }
            }
        }
        if suroundpts.last() != suroundpts.first() {
            return Err(format!("Found error\n{}", detail(&suroundpts)));
        }
    }
    Ok(())
}
