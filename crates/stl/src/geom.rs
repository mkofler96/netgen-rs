//! The STL geometry (`STLGeometry` with its base `STLTopology`): the
//! triangulation with its topology, and what the analysis finds in it.

use std::cell::Cell;
use std::collections::{HashMap, HashSet};

use netgen_gprim::{BBox, Point3, PointTree3, Vec3};

use crate::line::{StlEdge, StlLine};
use crate::tool::StlChart;
use crate::topology::{StlTopEdge, StlTriangle};

/// Status of the loaded triangulation (`STL_GEOM_STATUS`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StlStatus {
    /// Consistent.
    Good,
    /// Warnings only.
    Warning,
    /// Not a consistent closed surface.
    Error,
}

/// An STL geometry (`STLGeometry`, including `STLTopology`).
#[derive(Debug)]
pub struct StlGeometry {
    // --- topology ---
    pub(crate) trias: Vec<StlTriangle>,
    pub(crate) topedges: Vec<StlTopEdge>,
    pub(crate) points: Vec<Point3>,
    pub(crate) surface: bool,
    pub(crate) ht_topedges: HashMap<(i32, i32), i32>,
    pub(crate) trigsperpoint: Vec<Vec<i32>>,
    pub(crate) topedgesperpoint: Vec<Vec<i32>>,
    pub(crate) neighbourtrigs: Vec<Vec<i32>>,
    pub(crate) boundingbox: BBox<3>,
    pub(crate) pointtol: f64,
    pub(crate) pointtree: Option<PointTree3<i32>>,
    pub(crate) status: StlStatus,
    pub(crate) topology_ok: bool,
    pub(crate) orientation_ok: bool,

    // --- geometry ---
    pub(crate) edges: Vec<StlEdge>,
    pub(crate) edgesperpoint: Vec<Vec<i32>>,
    pub(crate) lines: Vec<StlLine>,
    pub(crate) lineendpoints: Vec<i32>,
    pub(crate) normals: Vec<Vec3>,
    pub(crate) calcedgedataanglesnew: bool,
    /// Upstream's global `multithread.terminate`, set when wrongly oriented
    /// neighbours are found; mesh generation clears it upstream, and only
    /// the topology search reads it here.
    pub(crate) terminate: bool,
    pub(crate) facecnt: i32,
    pub(crate) atlas: Vec<StlChart>,
    pub(crate) chartmark: Vec<i32>,
    pub(crate) outerchartspertrig: Vec<Vec<i32>>,
    pub(crate) spiralpoints: Vec<i32>,
    pub(crate) smoothedges: Option<HashSet<(i32, i32)>>,
    pub(crate) meshchart: Cell<i32>,
    pub(crate) meshtrignv: Cell<Vec3>,
    pub(crate) markedtrigs: Vec<i32>,
    // --- STL doctor (interactive edge editing, `doctor_edit.rs`) ---
    pub(crate) markedsegs: Vec<Point3>,
    pub(crate) vicinity: Vec<i32>,
    pub(crate) externaledges: Vec<[i32; 2]>,
    pub(crate) storedexternaledges: Vec<[i32; 2]>,
    pub(crate) undoexternaledges: bool,
    pub(crate) selectedmultiedge: Vec<[i32; 2]>,
    /// `STLEdgeDataList::storedstatus`
    pub(crate) storedstatus: Vec<i32>,
    pub(crate) edgedatastored: bool,
    /// Upstream's global `stldoctor.selecttrig`, kept here because
    /// `Clear` resets it with the geometry.
    pub(crate) selecttrig: i32,
    /// Upstream's global `stldoctor.nodeofseltrig`.
    pub(crate) nodeofseltrig: i32,
    /// Edges analysed (`edgesfound`).
    pub edgesfound: bool,
    /// Surface meshed (`surfacemeshed`).
    pub surfacemeshed: bool,
    /// Surface optimized (`surfaceoptimized`).
    pub surfaceoptimized: bool,
    /// Volume meshed (`volumemeshed`).
    pub volumemeshed: bool,
}

impl Default for StlGeometry {
    fn default() -> Self {
        Self {
            trias: Vec::new(),
            topedges: Vec::new(),
            points: Vec::new(),
            surface: false,
            ht_topedges: HashMap::new(),
            trigsperpoint: Vec::new(),
            topedgesperpoint: Vec::new(),
            neighbourtrigs: Vec::new(),
            boundingbox: BBox::empty(),
            pointtol: 0.0,
            pointtree: None,
            status: StlStatus::Good,
            topology_ok: false,
            orientation_ok: false,
            edges: Vec::new(),
            edgesperpoint: Vec::new(),
            lines: Vec::new(),
            lineendpoints: Vec::new(),
            normals: Vec::new(),
            calcedgedataanglesnew: false,
            terminate: false,
            facecnt: 0,
            atlas: Vec::new(),
            chartmark: Vec::new(),
            outerchartspertrig: Vec::new(),
            spiralpoints: Vec::new(),
            smoothedges: None,
            meshchart: Cell::new(0),
            meshtrignv: Cell::new(Vec3::default()),
            markedtrigs: Vec::new(),
            markedsegs: Vec::new(),
            vicinity: Vec::new(),
            externaledges: Vec::new(),
            storedexternaledges: Vec::new(),
            undoexternaledges: false,
            selectedmultiedge: Vec::new(),
            storedstatus: Vec::new(),
            edgedatastored: false,
            selecttrig: 0,
            nodeofseltrig: 1,
            edgesfound: false,
            surfacemeshed: false,
            surfaceoptimized: false,
            volumemeshed: false,
        }
    }
}

impl StlGeometry {
    /// Number of points (`GetNP`).
    pub fn np(&self) -> i32 {
        self.points.len() as i32
    }

    /// Point `nr` (1-based) (`GetPoint`).
    pub fn point(&self, nr: i32) -> Point3 {
        self.points[nr as usize - 1]
    }

    /// All points, point `i` at index `i - 1`.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// Number of triangles (`GetNT`).
    pub fn nt(&self) -> i32 {
        self.trias.len() as i32
    }

    /// Triangle `nr` (1-based) (`GetTriangle`).
    pub fn triangle(&self, nr: i32) -> &StlTriangle {
        &self.trias[nr as usize - 1]
    }

    pub(crate) fn triangle_mut(&mut self, nr: i32) -> &mut StlTriangle {
        &mut self.trias[nr as usize - 1]
    }

    /// Number of topology edges (`GetNTE`).
    pub fn nte(&self) -> i32 {
        self.topedges.len() as i32
    }

    /// Topology edge `nr` (1-based) (`GetTopEdge`).
    pub fn top_edge(&self, nr: i32) -> &StlTopEdge {
        &self.topedges[nr as usize - 1]
    }

    pub(crate) fn top_edge_mut(&mut self, nr: i32) -> &mut StlTopEdge {
        &mut self.topedges[nr as usize - 1]
    }

    /// The bounding box of the triangles (`GetBoundingBox`).
    pub fn bounding_box(&self) -> &BBox<3> {
        &self.boundingbox
    }

    /// Whether the topology is consistent (`Topology_Ok`).
    pub fn topology_ok(&self) -> bool {
        self.topology_ok
    }

    /// Whether neighbouring triangles are oriented consistently
    /// (`Orientation_Ok`).
    pub fn orientation_ok(&self) -> bool {
        self.orientation_ok
    }

    /// The status of the loaded triangulation (`GetStatus`).
    pub fn status(&self) -> StlStatus {
        self.status
    }

    /// Whether the geometry is an open surface (`IsSurfaceSTL`).
    pub fn is_surface_stl(&self) -> bool {
        self.surface
    }

    /// Number of triangles at point `pn` (`NOTrigsPerPoint`).
    pub fn n_trigs_per_point(&self, pn: i32) -> i32 {
        self.trigsperpoint[pn as usize - 1].len() as i32
    }

    /// Triangle `i` (1-based) at point `pn` (`TrigPerPoint`).
    pub fn trig_per_point(&self, pn: i32, i: i32) -> i32 {
        self.trigsperpoint[pn as usize - 1][i as usize - 1]
    }

    /// Number of neighbours of triangle `trig` (`NONeighbourTrigs`).
    pub fn n_neighbour_trigs(&self, trig: i32) -> i32 {
        self.neighbourtrigs[trig as usize - 1].len() as i32
    }

    /// Neighbour `nr` (1-based) of triangle `trig` (`NeighbourTrig`).
    pub fn neighbour_trig(&self, trig: i32, nr: i32) -> i32 {
        self.neighbourtrigs[trig as usize - 1][nr as usize - 1]
    }

    /// Number of mesh edges (`GetNE`).
    pub fn ne(&self) -> i32 {
        self.edges.len() as i32
    }

    /// Mesh edge `nr` (1-based) (`GetEdge`).
    pub fn edge(&self, nr: i32) -> StlEdge {
        self.edges[nr as usize - 1]
    }

    /// Number of lines (`GetNLines`).
    pub fn n_lines(&self) -> i32 {
        self.lines.len() as i32
    }

    /// Line `nr` (1-based) (`GetLine`).
    pub fn line(&self, nr: i32) -> &StlLine {
        &self.lines[nr as usize - 1]
    }

    /// Number of faces (`GetNOFaces`).
    pub fn n_faces(&self) -> i32 {
        self.facecnt
    }

    /// Number of charts (`GetNOCharts`).
    pub fn n_charts(&self) -> i32 {
        self.atlas.len() as i32
    }

    /// Chart `nr` (1-based) (`GetChart`).
    pub fn chart(&self, nr: i32) -> &StlChart {
        &self.atlas[nr as usize - 1]
    }

    /// The chart of triangle `i` (`GetChartNr`).
    pub fn chart_nr(&self, i: i32) -> i32 {
        if i as usize > self.chartmark.len() {
            // upstream reports an error and uses triangle 1
            return self.chartmark[0];
        }
        self.chartmark[i as usize - 1]
    }

    /// The marker (chart) of triangle `i` (`GetMarker`).
    pub(crate) fn marker(&self, i: i32) -> i32 {
        self.chartmark[i as usize - 1]
    }

    pub(crate) fn set_marker(&mut self, i: i32, m: i32) {
        self.chartmark[i as usize - 1] = m;
    }

    /// Number of mesh edges at point `pn` (`GetNEPP`).
    pub fn n_edges_per_point(&self, pn: i32) -> i32 {
        self.edgesperpoint.get(pn as usize - 1).map_or(0, |v| v.len() as i32)
    }

    /// Mesh edge `vi` (1-based) at point `pn` (`GetEdgePP`).
    pub fn edge_per_point(&self, pn: i32, vi: i32) -> i32 {
        self.edgesperpoint[pn as usize - 1][vi as usize - 1]
    }

    pub(crate) fn add_edge_pp(&mut self, pn: i32, vn: i32) {
        self.edgesperpoint[pn as usize - 1].push(vn);
    }

    /// Is the point pair a mesh edge? (`IsEdge`)
    pub fn is_edge(&self, ap1: i32, ap2: i32) -> bool {
        self.is_edge_num(ap1, ap2) != 0
    }

    /// The mesh edge between the points, 0 if none (`IsEdgeNum`).
    pub fn is_edge_num(&self, ap1: i32, ap2: i32) -> i32 {
        for i in 1..=self.n_edges_per_point(ap1) {
            for j in 1..=self.n_edges_per_point(ap2) {
                if self.edge_per_point(ap1, i) == self.edge_per_point(ap2, j) {
                    return self.edge_per_point(ap1, i);
                }
            }
        }
        0
    }

    /// Marks point `pn` as an end point of lines (`SetLineEndPoint`).
    pub(crate) fn set_line_end_point(&mut self, pn: i32) {
        if pn >= 1 && pn as usize <= self.lineendpoints.len() {
            self.lineendpoints[pn as usize - 1] = 1;
        }
    }

    /// Is point `pn` an end point of lines? (`IsLineEndPoint`)
    pub fn is_line_end_point(&self, pn: i32) -> bool {
        pn >= 1 && pn as usize <= self.lineendpoints.len() && self.lineendpoints[pn as usize - 1] != 0
    }

    /// Is point `pn` a spiral point? (`GetSpiralPoint`)
    pub fn spiral_point(&self, pn: i32) -> bool {
        self.spiralpoints[pn as usize - 1] != 0
    }

    pub(crate) fn clear_line_end_points(&mut self) {
        self.lineendpoints = vec![0; self.points.len()];
    }

    pub(crate) fn clear_spiral_points(&mut self) {
        self.spiralpoints = vec![0; self.points.len()];
    }

    /// The total area (`Area`).
    pub fn area(&self) -> f64 {
        let mut a = 0.0;
        for t in &self.trias {
            a += t.area(&self.points);
        }
        a
    }
}
