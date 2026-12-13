//! Meshing parameters (`MeshingParameters` in `meshtype.hpp`), with
//! upstream's defaults. Fields of features that are not ported yet (geometry
//! specific flags, render callbacks) are left out.

/// Parameters of mesh generation and optimization (`MeshingParameters`).
#[derive(Clone, Debug, PartialEq)]
pub struct MeshingParameters {
    /// 3D optimization steps: c combine, d split, D split2, s swap, t swap2,
    /// m/M move, j Jacobian.
    pub optimize3d: String,
    /// Number of 3D optimization passes.
    pub optsteps3d: i32,
    /// 2D optimization steps.
    pub optimize2d: String,
    /// Number of 2D optimization passes.
    pub optsteps2d: i32,
    /// Power of the error (approximates max-error optimization).
    pub opterrpow: f64,
    /// Block filling?
    pub blockfill: bool,
    /// Block filling up to this distance.
    pub filldist: f64,
    /// Radius of the local environment (times h).
    pub safety: f64,
    /// Radius of the active environment (times h).
    pub relinnersafety: f64,
    /// Use the local mesh size?
    pub uselocalh: bool,
    /// Grading of the local mesh size.
    pub grading: f64,
    /// Use Delaunay for 3D meshing?
    pub delaunay: bool,
    /// Use Delaunay for 2D meshing?
    pub delaunay2d: bool,
    /// Maximal mesh size.
    pub maxh: f64,
    /// Minimal mesh size.
    pub minh: f64,
    /// Restrict h by close edges.
    pub closeedgefac: Option<f64>,
    /// Start surface meshing anywhere in a surface.
    pub startinsurface: bool,
    /// Check overlapping surfaces (debug).
    pub checkoverlap: bool,
    /// Check an overlapping surface mesh before volume meshing.
    pub checkoverlappingboundary: bool,
    /// Check the chart boundary.
    pub checkchartboundary: bool,
    /// Safety factor for curvatures (elements per radius).
    pub curvaturesafety: f64,
    /// Minimal number of segments per edge.
    pub segmentsperedge: f64,
    /// Weight of element size w.r.t. element shape.
    pub elsizeweight: f64,
    /// Start at step.
    pub perfstepsstart: i32,
    /// End at step.
    pub perfstepsend: i32,
    /// Give-up quality class, 2D meshing.
    pub giveuptol2d: i32,
    /// Give-up quality class, 3D meshing.
    pub giveuptol: i32,
    /// Give-up quality class for closing open quads.
    pub giveuptolopenquads: i32,
    /// Boundary layers inserted before meshing 2D geometries
    /// (`boundary_layers`).
    pub boundary_layers: Vec<crate::boundarylayer::BoundaryLayerParameters>,
    /// Maximal outer steps.
    pub maxoutersteps: i32,
    /// Quality class from which star-shaped filling is tried.
    pub starshapeclass: i32,
    /// If non-zero, base elements must have this many points.
    pub baseelnp: usize,
    /// Quality tolerances are handled less carefully.
    pub sloppy: i32,
    /// Limit for the maximal element angle (150-180).
    pub badellimit: f64,
    /// Skip faces where no rule can ever apply.
    pub check_impossible: bool,
    /// Mesh only this domain (0: all).
    pub only3d_domain_nr: i32,
    /// Second order elements.
    pub secondorder: bool,
    /// High order element curvature.
    pub elementorder: i32,
    /// Quad-dominated surface meshing.
    pub quad: bool,
    /// Try hexahedra.
    pub try_hexes: bool,
    /// Invert tets.
    pub inverttets: bool,
    /// Invert surface triangles.
    pub inverttrigs: bool,
    /// Automatic z-refinement.
    pub autozrefine: bool,
    /// Mesh domains in parallel.
    pub parallel_meshing: bool,
    /// Number of threads.
    pub nthreads: i32,
    /// Points with a restricted mesh size (`meshsize_points`).
    pub meshsize_points: Vec<MeshSizePoint>,
    /// Reproduce C++ netgen exactly, including its quirks: with `false` (the
    /// default) the port fixes them. So far one: upstream keeps the `fixed`
    /// flags the open-face repair of volume meshing sets on a single domain,
    /// and `OptimizeVolume` then skips every tet away from the last open
    /// faces; by default they are cleared first. (The platform libm, the
    /// other half of byte-identity, is the `cpp-math` cargo feature.)
    pub cpp_compat: bool,
    /// Newer algorithms in place of upstream's where they give better or
    /// faster meshes: frontal-Delaunay meshing of parametric faces (the
    /// advancing front where it can't); a Delaunay core with exact
    /// predicates, BRIO/Hilbert insertion order and walking point location,
    /// whose missing boundary faces are recovered by flips; volume
    /// optimization that targets the worst tets. Results differ from C++
    /// netgen. Defaults to whether the `modern` cargo feature is on.
    pub modern: bool,
}

/// A mesh size restriction at a point (`MeshingParameters::MeshSizePoint`).
#[derive(Clone, Debug, PartialEq)]
pub struct MeshSizePoint {
    /// The point.
    pub pnt: netgen_gprim::Point3,
    /// The mesh size.
    pub h: f64,
    /// The mesh layer (1-based).
    pub layer: usize,
}

impl Default for MeshingParameters {
    fn default() -> Self {
        Self {
            optimize3d: "cmdDmustm".into(),
            optsteps3d: 3,
            optimize2d: "smcmSmcmSmcm".into(),
            optsteps2d: 3,
            opterrpow: 2.0,
            blockfill: true,
            filldist: 0.1,
            safety: 5.0,
            relinnersafety: 3.0,
            uselocalh: true,
            grading: 0.3,
            delaunay: true,
            delaunay2d: false,
            maxh: 1e10,
            minh: 0.0,
            closeedgefac: None,
            startinsurface: false,
            checkoverlap: true,
            checkoverlappingboundary: true,
            checkchartboundary: true,
            curvaturesafety: 2.0,
            segmentsperedge: 1.0,
            elsizeweight: 0.2,
            perfstepsstart: 0,
            perfstepsend: 6,
            giveuptol2d: 200,
            giveuptol: 10,
            giveuptolopenquads: 15,
            boundary_layers: Vec::new(),
            maxoutersteps: 10,
            starshapeclass: 5,
            baseelnp: 0,
            sloppy: 1,
            badellimit: 175.0,
            check_impossible: false,
            only3d_domain_nr: 0,
            secondorder: false,
            elementorder: 1,
            quad: false,
            try_hexes: false,
            inverttets: false,
            inverttrigs: false,
            autozrefine: false,
            parallel_meshing: true,
            nthreads: 4,
            meshsize_points: Vec::new(),
            cpp_compat: false,
            modern: cfg!(feature = "modern"),
        }
    }
}
