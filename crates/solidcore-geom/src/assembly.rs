//! The placed solids of a STEP assembly: OpenCascade's reader places each
//! part's bodies by the transformations down the product tree; solidcore's
//! topology reader gives every body in its own part's frame, and its
//! product structure reader the tree, which this composes (each
//! occurrence's `ITEM_DEFINED_TRANSFORMATION` or operator, mapped items,
//! representations related without a transformation).

use solidcore_record::brep::Brep;
use solidcore_record::step::geom::Placement;
use solidcore_record::step::p21::Exchange;
use solidcore_record::step::product::{self, Frame, ItemKind, ProductStructure, Transformation};
use solidcore_step::topology::Solids;

/// A column-vector 4x4 matrix, `m[row][col]`.
pub(crate) type M4 = [[f64; 4]; 4];

const IDENTITY: M4 = [[1., 0., 0., 0.], [0., 1., 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]];

fn mul(a: &M4, b: &M4) -> M4 {
    let mut c = [[0.0; 4]; 4];
    for (i, row) in c.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = (0..4).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    c
}

/// The inverse of an affine matrix.
fn inverse(m: &M4) -> M4 {
    let a = |i: usize, j: usize| m[i][j];
    let det = a(0, 0) * (a(1, 1) * a(2, 2) - a(1, 2) * a(2, 1)) - a(0, 1) * (a(1, 0) * a(2, 2) - a(1, 2) * a(2, 0))
        + a(0, 2) * (a(1, 0) * a(2, 1) - a(1, 1) * a(2, 0));
    let mut r = IDENTITY;
    let cof = |i: usize, j: usize| {
        let (i1, i2) = ([1, 0, 0][i], [2, 2, 1][i]);
        let (j1, j2) = ([1, 0, 0][j], [2, 2, 1][j]);
        let s = if (i + j).is_multiple_of(2) { 1.0 } else { -1.0 };
        s * (a(i1, j1) * a(i2, j2) - a(i1, j2) * a(i2, j1))
    };
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = cof(j, i) / det;
        }
    }
    for i in 0..3 {
        r[i][3] = -(0..3).map(|k| r[i][k] * m[k][3]).sum::<f64>();
    }
    r
}

fn norm(v: [f64; 3]) -> [f64; 3] {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if l > 0.0 {
        [v[0] / l, v[1] / l, v[2] / l]
    } else {
        v
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// ISO 10303-42's axes of a placement: Z from the axis, X the reference
/// direction made orthogonal to it.
fn axes(z: Option<[f64; 3]>, x: Option<[f64; 3]>) -> [[f64; 3]; 3] {
    let z = norm(z.unwrap_or([0., 0., 1.]));
    let mut x0 = x.unwrap_or([1., 0., 0.]);
    if cross(x0, z).iter().all(|c| c.abs() < 1e-12) {
        x0 = if z[0].abs() < 0.9 { [1., 0., 0.] } else { [0., 1., 0.] };
    }
    let d = dot(x0, z);
    let x = norm([x0[0] - d * z[0], x0[1] - d * z[1], x0[2] - d * z[2]]);
    [x, cross(z, x), z]
}

fn from_axes(ax: [[f64; 3]; 3], scale: [f64; 3], origin: [f64; 3]) -> M4 {
    let mut m = IDENTITY;
    for r in 0..3 {
        for (c, a) in ax.iter().enumerate() {
            m[r][c] = a[r] * scale[c];
        }
        m[r][3] = origin[r];
    }
    m
}

/// The map from a frame's local coordinates to its representation's.
fn frame_matrix(f: &Frame) -> M4 {
    match f {
        Frame::Placement(Placement { origin, axis, ref_direction }) => {
            from_axes(axes(*axis, *ref_direction), [1.; 3], *origin)
        }
        Frame::Operator(op) => {
            let s = op.scale.unwrap_or(1.0);
            let ax = axes(op.axis3, op.axis1);
            from_axes(ax, [s, op.scale2.unwrap_or(s), op.scale3.unwrap_or(s)], op.origin)
        }
    }
}

/// The bodies of representation `rep` and the maps from their coordinates
/// to `rep`'s.
fn bodies(ps: &ProductStructure, rep: usize, m: &M4, depth: usize, seen: &mut Vec<usize>, out: &mut Vec<(u64, M4)>) {
    if depth > 64 || seen.contains(&rep) {
        return;
    }
    seen.push(rep);
    let Some(r) = ps.representations.get(rep) else { return };
    for item in &r.items {
        match &item.kind {
            ItemKind::Body(_) => out.push((item.entity, *m)),
            ItemKind::Mapped { map, target } => {
                if let Some(mp) = ps.maps.get(*map) {
                    let t = mul(&frame_matrix(target), &inverse(&frame_matrix(&mp.origin)));
                    bodies(ps, mp.representation, &mul(m, &t), depth + 1, seen, out);
                }
            }
            ItemKind::Other(_) => {}
        }
    }
    // representations related without a transformation are the same shape
    for l in &ps.links {
        if l.transformation.is_none() {
            if l.rep_1 == rep {
                bodies(ps, l.rep_2, m, depth + 1, seen, out);
            } else if l.rep_2 == rep {
                bodies(ps, l.rep_1, m, depth + 1, seen, out);
            }
        }
    }
}

/// The map from an occurrence's child coordinates to its parent's.
fn occurrence_matrix(ps: &ProductStructure, occ: usize) -> M4 {
    let o = &ps.occurrences[occ];
    let child_reps = &ps.definitions[o.child].shapes;
    for &li in &o.placements {
        let Some(l) = ps.links.get(li) else { continue };
        let Some(t) = &l.transformation else { continue };
        // rep_1 -> rep_2
        let m = match t {
            Transformation::Items { item_1, item_2, .. } => mul(&frame_matrix(item_2), &inverse(&frame_matrix(item_1))),
            Transformation::Frame(f) => frame_matrix(f),
        };
        return if child_reps.contains(&l.rep_2) && !child_reps.contains(&l.rep_1) { inverse(&m) } else { m };
    }
    IDENTITY
}

fn is_identity(m: &M4) -> bool {
    m.iter().flatten().zip(IDENTITY.iter().flatten()).all(|(a, b)| (a - b).abs() < 1e-12)
}

/// A solid of the file, placed: its record, which body item it is, and
/// its faces' and edges' STEP origins.
pub(crate) struct Placed {
    pub item: u64,
    pub brep: Brep,
    pub face_origin: Vec<u64>,
    pub edge_origin: Vec<Option<u64>>,
}

/// The solids of the file at their places in the assembly, one per use of
/// a body in the product tree; bodies outside it once, where they are.
///
/// # Errors
///
/// If solidcore cannot transform a placed body.
pub(crate) fn placed_solids(ex: &Exchange, read: &Solids) -> Result<Vec<Placed>, String> {
    let as_is = |s: &solidcore_step::assembly::Solid| Placed {
        item: s.item,
        brep: s.brep.clone(),
        face_origin: s.face_origin.clone(),
        edge_origin: s.edge_origin.clone(),
    };
    let mut uses: Vec<(usize, M4)> = Vec::new();
    if let Ok(ps) = product::read(ex) {
        if let Ok(instances) = ps.instances() {
            let mut world: Vec<M4> = Vec::with_capacity(instances.len());
            for inst in &instances {
                let parent = inst.parent.and_then(|p| world.get(p).copied()).unwrap_or(IDENTITY);
                let w = match inst.occurrence {
                    Some(o) => mul(&parent, &occurrence_matrix(&ps, o)),
                    None => parent,
                };
                world.push(w);
                let mut found = Vec::new();
                for &rep in &ps.definitions[inst.definition].shapes {
                    bodies(&ps, rep, &IDENTITY, 0, &mut Vec::new(), &mut found);
                }
                for (body, m) in found {
                    if let Some(k) = read.solids.iter().position(|s| s.item == body) {
                        uses.push((k, mul(&w, &m)));
                    }
                }
            }
        }
    }
    let mut out = Vec::new();
    for k in 0..read.solids.len() {
        if !uses.iter().any(|(j, _)| *j == k) {
            uses.push((k, IDENTITY));
        }
    }
    for (k, m) in uses {
        let s = &read.solids[k];
        if is_identity(&m) {
            out.push(as_is(s));
            continue;
        }
        out.push(transformed(s, &m)?);
    }
    Ok(out)
}

/// The solid moved by `m`, its origins following its faces and edges
/// through the kernel.
fn transformed(s: &solidcore_step::assembly::Solid, m: &M4) -> Result<Placed, String> {
    let (body, order_in) = solidcore_ops::body::Body::from_record(&s.brep, false).map_err(|e| format!("{e:?}"))?;
    // solidcore's matrices are row-vector (translation in the last row)
    let mut t = [[0.0; 4]; 4];
    for r in 0..4 {
        for c in 0..4 {
            t[c][r] = m[r][c];
        }
    }
    body.transform(&t).map_err(|e| format!("placing solid #{}: {e:?}", s.item))?;
    let (brep, order_out) = body.to_record().map_err(|e| format!("{e:?}"))?;
    let face_origin = order_out
        .faces
        .iter()
        .map(|kf| order_in.faces.iter().position(|f| f == kf).and_then(|i| s.face_origin.get(i).copied()).unwrap_or(0))
        .collect();
    let edge_origin = order_out
        .edges
        .iter()
        .map(|ke| order_in.edges.iter().position(|e| e == ke).and_then(|i| s.edge_origin.get(i).copied().flatten()))
        .collect();
    Ok(Placed { item: s.item, brep, face_origin, edge_origin })
}
