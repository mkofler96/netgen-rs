//! The generic geometry pipeline (`NetgenGeometry::GenerateMesh`) against
//! the C++ build (`goldens/cpp/geom_golden.cpp`): a box geometry, mirrored
//! here, meshed up to the edges, the optimized surface and the optimized
//! volume; the `.vol` files must be identical.

use std::path::{Path, PathBuf};

use netgen_gprim::transform::Transformation;
use netgen_gprim::{dist, BBox, Point3, Vec3};
use netgen_mesh::identifications::IdType;
use netgen_mesh::{vol, EdgePointGeomInfo, Mesh, PointGeomInfo, Segment};
use netgen_meshing::basegeom::{
    GeometryEdge, GeometryFace, GeometryVertex, NetgenGeometry, ShapeProperties, MESHCONST_MESHEDGES,
    MESHCONST_OPTSURFACE, MESHCONST_OPTVOLUME,
};
use netgen_meshing::params::MeshingParameters;

struct TVertex {
    p: Point3,
    props: ShapeProperties,
}

impl GeometryVertex for TVertex {
    fn point(&self) -> Point3 {
        self.p
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
}

struct TLine {
    v: [usize; 2],
    p0: Point3,
    p1: Point3,
    props: ShapeProperties,
}

impl GeometryEdge for TLine {
    fn start_vertex(&self) -> usize {
        self.v[0]
    }
    fn end_vertex(&self) -> usize {
        self.v[1]
    }
    fn length(&self) -> f64 {
        dist(&self.p0, &self.p1)
    }
    fn center(&self) -> Point3 {
        netgen_gprim::point::center2(&self.p0, &self.p1)
    }
    fn point(&self, t: f64) -> Point3 {
        self.p0 + t * (self.p1 - self.p0)
    }
    fn calc_step(&self, _t: f64, _sag: f64) -> f64 {
        1.0
    }
    fn project_point(&self, p: &mut Point3, gi: Option<&mut EdgePointGeomInfo>) {
        let d: Vec3 = self.p1 - self.p0;
        let t = ((*p - self.p0) * d / d.length2()).clamp(0.0, 1.0);
        *p = self.p0 + t * d;
        if let Some(gi) = gi {
            gi.dist = t;
        }
    }
    fn tangent(&self, _t: f64) -> Vec3 {
        self.p1 - self.p0
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
}

struct TPlane {
    nr: i32,
    o: Point3,
    ex: Vec3,
    ey: Vec3,
    n: Vec3,
    /// a bump of this height along the normal, zero on the boundary
    bump: f64,
    lu: f64,
    lv: f64,
    lp: Vec<(usize, bool)>,
    edges: Vec<usize>,
    bbox: BBox<3>,
    props: ShapeProperties,
}

impl TPlane {
    fn bump_at(&self, u: f64, v: f64) -> f64 {
        self.bump * 16.0 * u * (self.lu - u) * v * (self.lv - v) / (self.lu * self.lu * self.lv * self.lv)
    }
}

impl GeometryFace for TPlane {
    fn edges(&self) -> &[usize] {
        &self.edges
    }
    fn center(&self) -> Point3 {
        self.bbox.center()
    }
    fn n_boundaries(&self) -> usize {
        1
    }
    fn boundary(&self, mesh: &Mesh) -> Vec<Segment> {
        let mut segs = Vec::new();
        for &(e, rev) in &self.lp {
            let mut es: Vec<Segment> = mesh
                .segments()
                .iter()
                .filter(|s| mesh.edge_descriptor(s.index()).expect("edge descriptor").edgenr() == e as i32 + 1)
                .copied()
                .collect();
            if rev {
                es.reverse();
                for s in &mut es {
                    let (a, b) = (s[0], s[1]);
                    s[0] = b;
                    s[1] = a;
                    let (g0, g1) = (*s.epgeominfo(0), *s.epgeominfo(1));
                    *s.epgeominfo_mut(0) = g1;
                    *s.epgeominfo_mut(1) = g0;
                }
            }
            for mut s in es {
                for j in 0..2 {
                    let d: Vec3 = *mesh.points()[s[j].idx().expect("point")].point() - self.o;
                    let gi = s.geominfo_mut(j);
                    gi.trignum = self.nr + 1;
                    gi.u = d * self.ex;
                    gi.v = d * self.ey;
                }
                segs.push(s);
            }
        }
        segs
    }
    fn project(&self, p: &mut Point3) -> PointGeomInfo {
        let mut gi = PointGeomInfo::default();
        self.project_point_gi(p, &mut gi);
        gi
    }
    fn project_point_gi(&self, p: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        let d: Vec3 = *p - self.o;
        gi.trignum = self.nr + 1;
        gi.u = d * self.ex;
        gi.v = d * self.ey;
        *p = self.o + gi.u * self.ex + gi.v * self.ey + self.bump_at(gi.u, gi.v) * self.n;
        true
    }
    fn point(&self, gi: &PointGeomInfo) -> Point3 {
        self.o + gi.u * self.ex + gi.v * self.ey + self.bump_at(gi.u, gi.v) * self.n
    }
    fn bounding_box(&self) -> BBox<3> {
        self.bbox
    }
    fn curvature(&self, _gi: &PointGeomInfo) -> f64 {
        0.0
    }
    fn restrict_h(&self, _mesh: &mut Mesh, _mp: &MeshingParameters) {}
    fn normal(&self, _p: &Point3, _gi: Option<&PointGeomInfo>) -> Vec3 {
        self.n
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
    fn domin(&self) -> i32 {
        0
    }
    fn domout(&self) -> i32 {
        -1
    }
}

/// The generator's `TBox`, periodic in x (face 0 onto face 1) and y (face
/// 2 onto face 3) as asked, and with close surfaces in z (face 4 and 5, an
/// OCC geometry type then).
fn test_box(x1: f64, y1: f64, z1: f64, px: bool, py: bool, cs: bool) -> NetgenGeometry {
    test_box_bump(x1, y1, z1, px, py, cs, 0.0)
}

/// [`test_box`] with a bump of height `bump_top` on the top face.
fn test_box_bump(x1: f64, y1: f64, z1: f64, px: bool, py: bool, cs: bool, bump_top: f64) -> NetgenGeometry {
    let (xs, ys, zs) = ([0.0, x1], [0.0, y1], [0.0, z1]);
    let mut pts = Vec::new();
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                pts.push(Point3::new(xs[i], ys[j], zs[k]));
            }
        }
    }
    let v = |i: usize, j: usize, k: usize| i + 2 * j + 4 * k;
    let mut ev: Vec<[usize; 2]> = Vec::new();
    for k in 0..2 {
        for j in 0..2 {
            ev.push([v(0, j, k), v(1, j, k)]);
        }
    }
    for k in 0..2 {
        for i in 0..2 {
            ev.push([v(i, 0, k), v(i, 1, k)]);
        }
    }
    for j in 0..2 {
        for i in 0..2 {
            ev.push([v(i, j, 0), v(i, j, 1)]);
        }
    }
    let fc: [[usize; 4]; 6] = [
        [v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)],
        [v(1, 0, 0), v(1, 1, 0), v(1, 1, 1), v(1, 0, 1)],
        [v(0, 0, 0), v(1, 0, 0), v(1, 0, 1), v(0, 0, 1)],
        [v(0, 1, 0), v(0, 1, 1), v(1, 1, 1), v(1, 1, 0)],
        [v(0, 0, 0), v(0, 1, 0), v(1, 1, 0), v(1, 0, 0)],
        [v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)],
    ];
    let mut faces: Vec<Box<dyn GeometryFace>> = Vec::new();
    for (nr, c) in fc.iter().enumerate() {
        let p = |i: usize| pts[c[i]];
        let ex = (p(1) - p(0)).normalized();
        let n = (p(1) - p(0)).cross(&(p(3) - p(0))).normalized();
        let ey = n.cross(&ex);
        let mut lp = Vec::new();
        for i in 0..4 {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            for (e, ed) in ev.iter().enumerate() {
                if ed[0] == a && ed[1] == b {
                    lp.push((e, false));
                }
                if ed[0] == b && ed[1] == a {
                    lp.push((e, true));
                }
            }
        }
        let edges = lp.iter().map(|&(e, _)| e).collect();
        faces.push(Box::new(TPlane {
            nr: nr as i32,
            o: p(0),
            ex,
            ey,
            n,
            bump: if nr == 5 { bump_top } else { 0.0 },
            lu: dist(&p(1), &p(0)),
            lv: dist(&p(3), &p(0)),
            lp,
            edges,
            bbox: BBox::new(p(0), p(2)),
            props: ShapeProperties::default(),
        }));
    }
    let mut geo = NetgenGeometry {
        vertices: pts
            .iter()
            .map(|&p| Box::new(TVertex { p, props: ShapeProperties::default() }) as Box<dyn GeometryVertex>)
            .collect(),
        edges: ev
            .iter()
            .map(|&e| {
                Box::new(TLine { v: e, p0: pts[e[0]], p1: pts[e[1]], props: ShapeProperties::default() })
                    as Box<dyn GeometryEdge>
            })
            .collect(),
        faces,
        solids: vec![ShapeProperties::default()],
        bounding_box: BBox::new(Point3::new(0.0, 0.0, 0.0), Point3::new(x1, y1, z1)),
        face_meshing: Default::default(),
        identifications: Default::default(),
        dimension: 3,
        geomtype: Default::default(),
    };
    if px {
        let t = Transformation::translation(Vec3::new(x1, 0.0, 0.0));
        geo.identify_faces(0, 1, Some(t), IdType::PERIODIC, "periodicx");
    }
    if py {
        let t = Transformation::translation(Vec3::new(0.0, y1, 0.0));
        geo.identify_faces(2, 3, Some(t), IdType::PERIODIC, "periodicy");
    }
    if cs {
        let t = Transformation::translation(Vec3::new(0.0, 0.0, z1));
        geo.identify_faces(4, 5, Some(t), IdType::CLOSESURFACES, "closesurface");
        geo.geomtype = netgen_mesh::GeomType::OCC;
    }
    geo.process_identifications();
    geo
}

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/geom").join(name)
}

/// `(case, x1, y1, z1, maxh, grading, quad, periodic x, periodic y, close
/// surfaces z)` as in the generator's `main`.
type Case = (&'static str, f64, f64, f64, f64, f64, bool, bool, bool, bool);
const CASES: [Case; 10] = [
    ("cube_h05", 1.0, 1.0, 1.0, 0.5, 0.3, false, false, false, false),
    ("cube_h025", 1.0, 1.0, 1.0, 0.25, 0.3, false, false, false, false),
    ("box_h03", 3.0, 1.0, 0.5, 0.3, 0.3, false, false, false, false),
    ("box_graded", 2.0, 1.0, 1.0, 0.2, 0.5, false, false, false, false),
    ("cube_quad", 1.0, 1.0, 1.0, 0.25, 0.3, true, false, false, false),
    ("box_quad", 2.0, 1.0, 0.5, 0.2, 0.3, true, false, false, false),
    ("cube_px", 1.0, 1.0, 1.0, 0.3, 0.3, false, true, false, false),
    ("box_pxy", 2.0, 1.0, 0.7, 0.25, 0.4, false, true, true, false),
    ("plate_cs", 1.0, 1.0, 0.1, 0.25, 0.3, false, false, false, true),
    ("plate_cs_px", 2.0, 1.0, 0.2, 0.3, 0.3, false, true, false, true),
];

#[test]
fn geometry_pipeline_matches_cpp() {
    let mut failures = Vec::new();
    for (name, x1, y1, z1, maxh, grading, quad, px, py, cs) in CASES {
        let geo = test_box(x1, y1, z1, px, py, cs);
        for (stage, suffix) in
            [(MESHCONST_MESHEDGES, ".edges.vol"), (MESHCONST_OPTSURFACE, ".surf.vol"), (MESHCONST_OPTVOLUME, ".vol")]
        {
            let mut mesh = Mesh::new();
            let mp = MeshingParameters { maxh, grading, perfstepsend: stage, quad, ..MeshingParameters::default() };
            let res = geo.generate_mesh(&mut mesh, &mp);
            let expected = std::fs::read_to_string(data(&format!("{name}{suffix}"))).expect("golden file");
            if stage == MESHCONST_OPTVOLUME {
                let code: i32 = std::fs::read_to_string(data(&format!("{name}.txt")))
                    .expect("golden file")
                    .trim()
                    .parse()
                    .expect("code");
                if code != res {
                    failures.push(format!("{name}: result {res} vs C++ {code}"));
                }
            }
            let version = expected
                .lines()
                .next()
                .and_then(|l| l.strip_prefix("# Generated by NETGEN "))
                .expect("header")
                .to_owned();
            let version = version.as_str();
            let mut actual = vol::write(&mesh, version);
            let mut expected = expected;
            let mut suffix = suffix;
            if stage == MESHCONST_OPTVOLUME && expected == actual {
                // then refined (tet meshes only, like the generator); upstream's
                // Save updates the topology numbering, which the refined mesh
                // extends
                let refined = data(&format!("{name}.ref.vol"));
                if refined.exists() {
                    mesh.update_topology();
                    geo.refine(&mut mesh);
                    expected = std::fs::read_to_string(refined).expect("golden file");
                    actual = vol::write(&mesh, version);
                    suffix = ".ref.vol";
                }
            }
            if stage == MESHCONST_OPTVOLUME && expected == actual {
                // then second order
                mesh.update_topology();
                geo.make_second_order(&mut mesh);
                expected = std::fs::read_to_string(data(&format!("{name}.so.vol"))).expect("golden file");
                actual = vol::write(&mesh, version);
                suffix = ".so.vol";
            }
            if expected != actual {
                let (mut e, mut a) = (expected.lines(), actual.lines());
                for line in 1.. {
                    match (e.next(), a.next()) {
                        (Some(x), Some(y)) if x == y => continue,
                        (x, y) => {
                            failures.push(format!(
                                "{name}{suffix}: line {line}\n  C++:  {}\n  Rust: {}",
                                x.unwrap_or("<end>"),
                                y.unwrap_or("<end>")
                            ));
                            break;
                        }
                    }
                }
                break;
            }
        }
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}

/// `GenerateBoundaryLayer` on pipeline meshes loaded from their goldens.
#[test]
fn boundary_layers_match_cpp() {
    use netgen_meshing::boundarylayer::{
        generate_boundary_layer, BoundaryLayerParameters, NewMaterial, ProjectBoundaries, Selection,
    };
    let layer = || Some(NewMaterial::Single("layer".into()));
    let cases: Vec<(&str, &str, BoundaryLayerParameters)> = vec![
        (
            "bl_face1",
            "cube_h025",
            BoundaryLayerParameters {
                boundary: Selection::List(vec![1]),
                ..BoundaryLayerParameters::new(vec![0.05], Selection::Nr(1))
            },
        ),
        (
            "bl_all_mat",
            "cube_h025",
            BoundaryLayerParameters {
                new_material: layer(),
                ..BoundaryLayerParameters::new(vec![0.04], Selection::Nr(1))
            },
        ),
        (
            "bl_two_layers",
            "box_h03",
            BoundaryLayerParameters {
                boundary: Selection::List(vec![1, 5]),
                new_material: layer(),
                ..BoundaryLayerParameters::new(vec![0.02, 0.03], Selection::Nr(1))
            },
        ),
        (
            "bl_limited",
            "cube_h025",
            BoundaryLayerParameters {
                boundary: Selection::List(vec![5]),
                new_material: layer(),
                limit_growth_vectors: true,
                ..BoundaryLayerParameters::new(vec![0.2], Selection::Nr(1))
            },
        ),
        (
            "bl_outside",
            "cube_h025",
            BoundaryLayerParameters {
                boundary: Selection::List(vec![2]),
                new_material: layer(),
                outside: true,
                ..BoundaryLayerParameters::new(vec![0.05], Selection::Nr(1))
            },
        ),
        (
            "bl_projected",
            "box_h03",
            BoundaryLayerParameters {
                boundary: Selection::List(vec![6]),
                project_boundaries: Some(ProjectBoundaries::List(vec![1, 2, 3, 4])),
                ..BoundaryLayerParameters::new(vec![0.05], Selection::Nr(1))
            },
        ),
    ];
    let mut failures = Vec::new();
    for (name, src, blp) in cases {
        let source = std::fs::read_to_string(data(&format!("{src}.vol"))).expect("golden file");
        let mut mesh = Mesh::from_vol_str(&source).expect("mesh");
        let res = generate_boundary_layer(&mut mesh, &blp);
        let expected = std::fs::read_to_string(data(&format!("{name}.vol"))).expect("golden file");
        if let Err(e) = res {
            failures.push(format!("{name}: {e}"));
            continue;
        }
        let version = expected.lines().next().and_then(|l| l.strip_prefix("# Generated by NETGEN ")).expect("header");
        let actual = vol::write(&mesh, version);
        if expected != actual {
            let (mut e, mut a) = (expected.lines(), actual.lines());
            for line in 1.. {
                match (e.next(), a.next()) {
                    (Some(x), Some(y)) if x == y => continue,
                    (x, y) => {
                        failures.push(format!(
                            "{name}: line {line}\n  C++:  {}\n  Rust: {}",
                            x.unwrap_or("<end>"),
                            y.unwrap_or("<end>")
                        ));
                        break;
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}

/// The generator's `T2dFace`: the planar domain bounded by the segments
/// with it on their left (or right, reversed).
struct T2dFace {
    edges: Vec<usize>,
    bbox: BBox<3>,
    props: ShapeProperties,
}

impl GeometryFace for T2dFace {
    fn edges(&self) -> &[usize] {
        &self.edges
    }
    fn center(&self) -> Point3 {
        self.bbox.center()
    }
    fn n_boundaries(&self) -> usize {
        1
    }
    fn boundary(&self, mesh: &Mesh) -> Vec<Segment> {
        let mut segs = Vec::new();
        for seg in mesh.segments() {
            let mut seg = *seg;
            let ed = mesh.edge_descriptor(seg.index()).expect("edge descriptor");
            if ed.surfnr(0) == 1 {
            } else if ed.surfnr(1) == 1 {
                let (a, b) = (seg[0], seg[1]);
                seg[0] = b;
                seg[1] = a;
                let (g0, g1) = (*seg.epgeominfo(0), *seg.epgeominfo(1));
                *seg.epgeominfo_mut(0) = g1;
                *seg.epgeominfo_mut(1) = g0;
            } else {
                continue;
            }
            for j in 0..2 {
                let p = *mesh.points()[seg[j].idx().expect("point")].point();
                let gi = seg.geominfo_mut(j);
                gi.trignum = 1;
                gi.u = p[0];
                gi.v = p[1];
            }
            segs.push(seg);
        }
        segs
    }
    fn project(&self, p: &mut Point3) -> PointGeomInfo {
        let mut gi = PointGeomInfo::default();
        self.project_point_gi(p, &mut gi);
        gi
    }
    fn project_point_gi(&self, p: &mut Point3, gi: &mut PointGeomInfo) -> bool {
        *p = Point3::new(p[0], p[1], 0.0);
        gi.trignum = 1;
        gi.u = p[0];
        gi.v = p[1];
        true
    }
    fn point(&self, gi: &PointGeomInfo) -> Point3 {
        Point3::new(gi.u, gi.v, 0.0)
    }
    fn bounding_box(&self) -> BBox<3> {
        self.bbox
    }
    fn curvature(&self, _gi: &PointGeomInfo) -> f64 {
        0.0
    }
    fn restrict_h(&self, _mesh: &mut Mesh, _mp: &MeshingParameters) {}
    fn normal(&self, _p: &Point3, _gi: Option<&PointGeomInfo>) -> Vec3 {
        Vec3::new(0.0, 0.0, 1.0)
    }
    fn properties(&self) -> &ShapeProperties {
        &self.props
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        &mut self.props
    }
    fn domin(&self) -> i32 {
        -1
    }
    fn domout(&self) -> i32 {
        -1
    }
}

/// An edge of the rectangle with the domain on its left.
struct TLine2d(TLine);

impl GeometryEdge for TLine2d {
    fn start_vertex(&self) -> usize {
        self.0.start_vertex()
    }
    fn end_vertex(&self) -> usize {
        self.0.end_vertex()
    }
    fn length(&self) -> f64 {
        self.0.length()
    }
    fn center(&self) -> Point3 {
        self.0.center()
    }
    fn point(&self, t: f64) -> Point3 {
        self.0.point(t)
    }
    fn calc_step(&self, t: f64, sag: f64) -> f64 {
        self.0.calc_step(t, sag)
    }
    fn project_point(&self, p: &mut Point3, gi: Option<&mut EdgePointGeomInfo>) {
        self.0.project_point(p, gi)
    }
    fn tangent(&self, t: f64) -> Vec3 {
        self.0.tangent(t)
    }
    fn properties(&self) -> &ShapeProperties {
        self.0.properties()
    }
    fn properties_mut(&mut self) -> &mut ShapeProperties {
        self.0.properties_mut()
    }
    fn domin(&self) -> i32 {
        0
    }
    fn domout(&self) -> i32 {
        -1
    }
}

/// The generator's `TRect2d`.
fn test_rect2d(w: f64, h: f64) -> NetgenGeometry {
    let c = [Point3::new(0.0, 0.0, 0.0), Point3::new(w, 0.0, 0.0), Point3::new(w, h, 0.0), Point3::new(0.0, h, 0.0)];
    let mut geo = NetgenGeometry {
        vertices: c
            .iter()
            .map(|&p| Box::new(TVertex { p, props: ShapeProperties::default() }) as Box<dyn GeometryVertex>)
            .collect(),
        edges: (0..4)
            .map(|i| {
                Box::new(TLine2d(TLine {
                    v: [i, (i + 1) % 4],
                    p0: c[i],
                    p1: c[(i + 1) % 4],
                    props: ShapeProperties::default(),
                })) as Box<dyn GeometryEdge>
            })
            .collect(),
        faces: vec![Box::new(T2dFace {
            edges: vec![0, 1, 2, 3],
            bbox: BBox::new(c[0], c[2]),
            props: ShapeProperties::default(),
        })],
        solids: Vec::new(),
        bounding_box: BBox::new(c[0], c[2]),
        face_meshing: Default::default(),
        identifications: Default::default(),
        dimension: 2,
        geomtype: Default::default(),
    };
    geo.process_identifications();
    geo
}

/// Planar geometries through `GenerateMesh`, with 2D boundary layers.
#[test]
fn planar_geometries_match_cpp() {
    use netgen_meshing::boundarylayer::{BoundaryLayerParameters, NewMaterial, Selection};
    let cases: Vec<(&str, f64, Vec<BoundaryLayerParameters>)> = vec![
        ("rect2d", 0.25, vec![]),
        (
            "rect2d_bl",
            0.25,
            vec![BoundaryLayerParameters {
                boundary: Selection::List(vec![1]),
                new_material: Some(NewMaterial::Single("layer".into())),
                ..BoundaryLayerParameters::new(vec![0.05, 0.05], Selection::Nr(1))
            }],
        ),
        ("rect2d_bl_all", 0.2, vec![BoundaryLayerParameters::new(vec![0.04], Selection::Nr(1))]),
    ];
    let mut failures = Vec::new();
    for (name, maxh, bls) in cases {
        let geo = test_rect2d(2.0, 1.0);
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh, boundary_layers: bls, ..MeshingParameters::default() };
        let res = geo.generate_mesh(&mut mesh, &mp);
        let code: i32 =
            std::fs::read_to_string(data(&format!("{name}.txt"))).expect("golden").trim().parse().expect("code");
        if code != res {
            failures.push(format!("{name}: result {res} vs C++ {code}"));
        }
        let expected = std::fs::read_to_string(data(&format!("{name}.vol"))).expect("golden file");
        let version = expected.lines().next().and_then(|l| l.strip_prefix("# Generated by NETGEN ")).expect("header");
        let actual = vol::write(&mesh, version);
        if expected != actual {
            let (mut e, mut a) = (expected.lines(), actual.lines());
            for line in 1.. {
                match (e.next(), a.next()) {
                    (Some(x), Some(y)) if x == y => continue,
                    (x, y) => {
                        failures.push(format!(
                            "{name}: line {line}\n  C++:  {}\n  Rust: {}",
                            x.unwrap_or("<end>"),
                            y.unwrap_or("<end>")
                        ));
                        break;
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}

/// A box with a bumped top face, curved to orders 2, 3 and 4
/// (`BuildCurvedElements`).
#[test]
fn curved_elements_match_cpp() {
    use netgen_meshing::boundarylayer::{generate_boundary_layer, BoundaryLayerParameters, Selection};
    let mut failures = Vec::new();
    let mut eval_failures: Vec<String> = Vec::new();
    for (name, quad, bl_face) in [("cube_bump", false, 0), ("quad_bump", true, 0), ("bl_bump", false, 6)] {
        let geo = test_box_bump(1.0, 1.0, 1.0, false, false, false, 0.3);
        let mut mesh = Mesh::new();
        let mp = MeshingParameters { maxh: 0.35, quad, ..MeshingParameters::default() };
        geo.generate_mesh(&mut mesh, &mp);
        if bl_face > 0 {
            let blp = BoundaryLayerParameters {
                boundary: Selection::List(vec![bl_face]),
                ..BoundaryLayerParameters::new(vec![0.05], Selection::Nr(1))
            };
            if let Err(e) = generate_boundary_layer(&mut mesh, &blp) {
                failures.push(format!("{name}: {e}"));
                continue;
            }
        }
        let mut check = |mesh: &mut Mesh, file: &str| {
            let expected = std::fs::read_to_string(data(file)).expect("golden file");
            let version =
                expected.lines().next().and_then(|l| l.strip_prefix("# Generated by NETGEN ")).expect("header");
            let actual = vol::write(mesh, version);
            // upstream's Save updates the topology
            mesh.update_topology();
            if expected != actual {
                let (mut e, mut a) = (expected.lines(), actual.lines());
                for line in 1.. {
                    match (e.next(), a.next()) {
                        (Some(x), Some(y)) if x == y => continue,
                        (x, y) => {
                            failures.push(format!(
                                "{file}: line {line}\n  C++:  {}\n  Rust: {}",
                                x.unwrap_or("<end>"),
                                y.unwrap_or("<end>")
                            ));
                            break;
                        }
                    }
                }
            }
        };
        check(&mut mesh, &format!("{name}.vol"));
        for order in [2, 3, 4] {
            geo.build_curved_elements(&mut mesh, order, false);
            check(&mut mesh, &format!("{name}.curved{order}.vol"));
            // evaluations of the curved segments, surface and volume elements
            let ev = netgen_meshing::curvedelems::CurvedEvaluator::new(&mesh);
            let mut out = String::new();
            let mut put = |v: f64| {
                out.push_str(&netgen_mesh::cpp_io::format_general(v, 17, false));
                out.push(' ');
            };
            for i in 0..mesh.segments().len() {
                for xi in [0.2, 0.7] {
                    let (x, d) = ev.segment_transformation(i, xi);
                    for k in 0..3 {
                        put(x[k]);
                    }
                    for k in 0..3 {
                        put(d[k]);
                    }
                    put(f64::NAN);
                }
            }
            for i in 0..mesh.surface_elements().len() {
                for xi in [[0.2, 0.3], [1.0 / 3.0, 1.0 / 3.0], [0.6, 0.1]] {
                    let (x, d) = ev.surface_transformation(i, xi);
                    for k in 0..3 {
                        put(x[k]);
                    }
                    for row in d {
                        for v in row {
                            put(v);
                        }
                    }
                    put(f64::NAN);
                }
            }
            for i in 0..mesh.volume_elements().len() {
                for xi in [[0.1, 0.2, 0.3], [0.25, 0.25, 0.25], [0.3, 0.1, 0.5]] {
                    let (x, d) = ev.element_transformation(i, xi);
                    for k in 0..3 {
                        put(x[k]);
                    }
                    for row in d {
                        for v in row {
                            put(v);
                        }
                    }
                    put(f64::NAN);
                }
            }
            let out = out.replace("nan ", "\n");
            let file = format!("{name}.eval{order}.txt");
            let expected = std::fs::read_to_string(data(&file)).expect("golden file");
            if expected != out {
                let line = expected.lines().zip(out.lines()).position(|(a, b)| a != b).map_or(0, |l| l + 1);
                eval_failures.push(format!(
                    "{file}: line {line}\n  C++:  {}\n  Rust: {}",
                    expected.lines().nth(line.saturating_sub(1)).unwrap_or(""),
                    out.lines().nth(line.saturating_sub(1)).unwrap_or("")
                ));
            }
        }
    }
    failures.extend(eval_failures);
    assert!(failures.is_empty(), "{} problems:\n{}", failures.len(), failures.join("\n"));
}
