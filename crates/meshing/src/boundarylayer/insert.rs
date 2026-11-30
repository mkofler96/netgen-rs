//! The new points and elements of a boundary layer (`InsertNewElements`,
//! `SetDomInOut`, `SetDomInOutSides`, `AddSegments`, `AddSurfaceElements`
//! and `Perform`).

use std::collections::{BTreeMap, BTreeSet};

use netgen_gprim::point::{center3, determinant};
use netgen_gprim::Vec3;
use netgen_mesh::hashtable::ClosedHashTable;
use netgen_mesh::identifications::IdType;
use netgen_mesh::{
    EdgeRegion, EdgeRegionIndex, Element, Element2d, ElementType, FaceRegionIndex, PointIndex, Segment,
    SurfaceElementIndex, VolumeRegionIndex,
};

use super::{err, pidx, test, BoundaryLayerError, BoundaryLayerTool, Gw};

impl BoundaryLayerTool<'_> {
    /// The new point of `pi` in layer `layer` (`-1`: the top) and growth
    /// group `group` (`newPoint`).
    pub(crate) fn new_point(&self, pi: PointIndex, layer: i32, group: usize) -> PointIndex {
        let layer = if layer == -1 { self.par_heights.len() - 1 } else { layer as usize };
        match self.special_boundary_points.get(&pi) {
            Some(sp) => sp.growth_groups[group].new_points[layer],
            None => self.mapto[pidx(pi)][layer],
        }
    }

    fn has_moved(&self, pi: PointIndex) -> bool {
        self.mapto.get(pidx(pi)).is_some_and(|m| !m.is_empty()) || self.special_boundary_points.contains_key(&pi)
    }

    fn num_groups(&self, pi: PointIndex) -> usize {
        self.special_boundary_points.get(&pi).map_or(1, |sp| sp.growth_groups.len())
    }

    fn get_groups(&self, pi: PointIndex, face_index: i32) -> Vec<usize> {
        let n = self.num_groups(pi);
        if n == 1 {
            return vec![0];
        }
        let all = &self.special_boundary_points[&pi].growth_groups;
        (0..n).filter(|&i| all[i].faces.contains(&face_index)).collect()
    }

    fn closest_group(&self, pi: PointIndex, sei: SurfaceElementIndex) -> usize {
        if self.num_groups(pi) == 1 {
            return 0;
        }
        let sel = self.mesh.surface_elements()[sei.idx().expect("element")];
        let groups = self.get_groups(pi, sel.index().nr1());
        if groups.len() == 1 {
            return groups[0];
        }
        let vdir = center3(&self.pt(sel[0]), &self.pt(sel[1]), &self.pt(sel[2])) - self.pt(pi);
        let dot = vdir * self.special_boundary_points[&pi].separating_direction;
        usize::from(dot > 0.0)
    }

    /// The new points along the growth vectors, quads on the boundaries the
    /// layer ends on, the prisms, and the moved boundaries
    /// (`InsertNewElements`).
    fn insert_new_elements(
        &mut self,
        segmap: &[Vec<(usize, i32)>],
        in_surface_direction: &[bool],
    ) -> Result<(), BoundaryLayerError> {
        self.mapto = vec![Vec::new(); self.np];
        self.mapfrom = vec![PointIndex::INVALID; self.mesh.points().len()];
        let identnr = self.mesh.identifications_mut().nr_of_name("boundarylayer");

        // the new points
        for k in 0..self.np {
            let pi = PointIndex::from_usize(k);
            if self.growthvectors[k].length2() == 0.0 {
                continue;
            }
            let ngroups = self.special_boundary_points.get(&pi).map(|sp| sp.growth_groups.len());
            let targets: Vec<Gw> = match ngroups {
                Some(n) => (0..n).map(|g| Gw::Group(pi, g)).collect(),
                None => vec![Gw::Point(pi)],
            };
            for target in targets {
                let p = self.pt(pi);
                let mut height = 0.0;
                let mut new_points = Vec::new();
                for i in 0..self.par_heights.len() {
                    height += self.par_heights[i];
                    let pi_new = self.mesh.add_point(p);
                    self.mapfrom.push(pi);
                    new_points.push(pi_new);
                    self.growth_vector_map.insert(pi_new, (target, height));
                }
                match target {
                    Gw::Group(_, g) => self.special_boundary_points.get_mut(&pi).expect("special point").growth_groups
                        [g]
                        .new_points
                        .extend(new_points),
                    _ => self.mapto[k].extend(new_points),
                }
            }
        }

        // edge descriptors of the new segments
        let mut edge_map: BTreeMap<i32, i32> = BTreeMap::new();
        let mut new_edge_nr = 0;
        for ed in self.mesh.edge_descriptors() {
            new_edge_nr = new_edge_nr.max(ed.edgenr());
        }
        let mut get_index = |tool: &mut Self, ei: i32| -> i32 {
            if let Some(&v) = edge_map.get(&ei) {
                return v;
            }
            let ned = tool.mesh.edge_descriptors().len() as i32;
            let mut new_ed = EdgeRegion::default();
            if ei >= 1 && ei <= ned {
                new_ed = tool.mesh.edge_descriptor(EdgeRegionIndex::from_nr1(ei)).expect("edge descriptor").clone();
                let old_fdi = new_ed.index().nr1();
                if old_fdi >= 0 && (old_fdi as usize) < tool.si_map.len() {
                    new_ed.set_index(FaceRegionIndex::from_nr1(tool.si_map[old_fdi as usize]));
                }
            }
            new_edge_nr += 1;
            new_ed.set_edgenr(new_edge_nr);
            let v = tool.mesh.add_edge_descriptor(new_ed).nr1();
            edge_map.insert(ei, v);
            v
        };

        if self.params.grow_edges {
            for &sei in &self.moved_segs.clone() {
                for &(sej, typ) in &segmap[sei] {
                    let segj = self.segments[sej];
                    let fj = self.seg_face[sej];
                    match typ {
                        0 => {
                            let (p0, p1) = (segj[0], segj[1]);
                            let g0 = self.get_groups(p0, fj);
                            let g1 = self.get_groups(p1, fj);
                            let mut add = |tool: &mut Self, a: PointIndex, b: PointIndex| {
                                let mut s = Segment::new(a, b);
                                s[2] = PointIndex::INVALID;
                                let idx = get_index(tool, segj.index().nr1());
                                s.set_index(EdgeRegionIndex::from_nr1(idx));
                                tool.new_segments.push(s);
                            };
                            if g0.len() == 1 && g1.len() == 1 {
                                let (a, b) = (self.new_point(p0, -1, g0[0]), self.new_point(p1, -1, g1[0]));
                                add(self, a, b);
                            } else {
                                if g0.len() == 2 {
                                    let (a, b) = (self.new_point(p0, -1, g0[0]), self.new_point(p0, -1, g0[1]));
                                    add(self, a, b);
                                }
                                if g1.len() == 2 {
                                    let (a, b) = (self.new_point(p1, -1, g1[0]), self.new_point(p1, -1, g1[1]));
                                    add(self, a, b);
                                }
                            }
                        }
                        1 | 3 => {
                            let (mut pp1, mut pp2) = (segj[1], segj[0]);
                            let in_dir = test(in_surface_direction, fj);
                            if (typ == 1 && in_dir) || (typ == 3 && !in_dir) {
                                std::mem::swap(&mut pp1, &mut pp2);
                                if typ == 1 {
                                    self.is_boundary_moved[fj as usize] = true;
                                }
                            }
                            let (mut p1, mut p2) = (pp1, pp2);
                            let (mut p3, mut p4) = (PointIndex::INVALID, PointIndex::INVALID);
                            if typ == 1 {
                                let mut s0 = Segment::new(p1, p2);
                                s0[2] = PointIndex::INVALID;
                                s0.set_index(segj.index());
                                self.new_segments.push(s0);
                            }
                            for i in 0..self.par_heights.len() {
                                let mut sel = Element2d::new(ElementType::Quad).expect("quad");
                                p3 = self.new_point(pp2, i as i32, 0);
                                p4 = self.new_point(pp1, i as i32, 0);
                                sel[0] = p1;
                                sel[1] = p2;
                                sel[2] = p3;
                                sel[3] = p4;
                                for gi in sel.geominfo_mut() {
                                    gi.u = 0.0;
                                    gi.v = 0.0;
                                }
                                self.mesh.identifications_mut().add(p1, p4, identnr);
                                self.mesh.identifications_mut().add(p2, p3, identnr);
                                sel.set_index(FaceRegionIndex::from_nr1(self.si_map[fj as usize]));
                                self.new_sels.push(sel);
                                self.new_sels_on_moved_bnd.push(sel);
                                if typ == 1 {
                                    // the (unused) side segments still get
                                    // their edge descriptors
                                    get_index(self, segj.index().nr1());
                                    get_index(self, segj.index().nr1());
                                }
                                p1 = p4;
                                p2 = p3;
                            }
                            if typ == 1 {
                                let mut s3 = Segment::new(p3, p4);
                                s3[2] = PointIndex::INVALID;
                                let idx = get_index(self, segj.index().nr1());
                                s3.set_index(EdgeRegionIndex::from_nr1(idx));
                                self.new_segments.push(s3);
                            }
                        }
                        _ => {}
                    }
                }
            }
        }

        // the prisms
        for si in 0..self.nse {
            let sei = SurfaceElementIndex::from_usize(si);
            let sel = self.mesh.surface_elements()[si];
            let iface = sel.index().nr1();
            if test(&self.moved_surfaces, iface) {
                let np = sel.np();
                let mut points: Vec<PointIndex> = sel.pnums().to_vec();
                if self.surfacefacs[iface as usize] > 0.0 {
                    points.swap(0, 2);
                }
                let groups: Vec<usize> = points.iter().map(|&p| self.closest_group(p, sei)).collect();
                let add_volume_element =
                    points.iter().all(|&p| self.num_groups(p) == 1 || self.special_boundary_points[&p].domain_split);
                let mut el = Element::from_np(2 * np).expect("prism or hex");
                for i in 0..np {
                    el[np + i] = points[i];
                }
                let new_index = self.new_mat_nrs[iface as usize];
                if new_index == -1 {
                    return Err(err(format!(
                        "Boundary {iface} with name {} extruded, but no new material specified for it!",
                        self.mesh.bc_name(iface - 1)
                    )));
                }
                el.set_index(VolumeRegionIndex::from_nr1(new_index));
                for j in 0..self.par_heights.len() {
                    for i in 0..np {
                        el[i] = el[np + i];
                    }
                    for i in 0..np {
                        el[np + i] = self.new_point(points[i], j as i32, groups[i]);
                    }
                    if add_volume_element {
                        self.mesh.add_volume_element(el);
                    } else {
                        for i in 0..np {
                            if self.num_groups(el[i]) == 1 {
                                let (pi0, pi1) = (el[i], el[np + i]);
                                if self.mesh.identifications().get(pi0, pi1) == 0 {
                                    self.mesh.identifications_mut().add(pi0, pi1, identnr);
                                }
                            }
                        }
                    }
                }
                let mut newel = sel;
                for i in 0..np {
                    newel[i] = self.new_point(points[i], -1, groups[i]);
                }
                if self.surfacefacs[iface as usize] > 0.0 {
                    let (a, b) = (newel[0], newel[2]);
                    newel[0] = b;
                    newel[2] = a;
                }
                newel.set_index(FaceRegionIndex::from_nr1(self.si_map[iface as usize]));
                self.new_sels.push(newel);
            }
            if test(&self.is_boundary_moved, iface) {
                // `auto sel = mesh[si]` is a reference upstream: the mesh's
                // element moves
                let mut moved = self.mesh.surface_elements()[si];
                for k in 0..moved.np() {
                    if self.has_moved(moved[k]) {
                        moved[k] = self.new_point(moved[k], -1, 0);
                    }
                }
                *self.mesh.surface_element_mut(sei).expect("element") = moved;
            }
        }

        self.insert_wedges(identnr);

        for sei in 0..self.nseg {
            if test(&self.is_boundary_moved, self.seg_face[sei]) {
                let mut seg = self.segments[sei];
                for k in 0..2 {
                    if self.has_moved(seg[k]) {
                        seg[k] = self.new_point(seg[k], -1, 0);
                        if self.params.disable_curving && self.mesh.has_edge_descriptor(&seg) {
                            self.mesh.edge_descriptor_mut(seg.index()).expect("edge descriptor").set_edgenr(-1);
                        }
                    }
                }
                self.segments[sei] = seg;
            }
        }

        self.fill_special_point_holes()
    }

    /// Wedges between the two layers at points split at an interface.
    fn insert_wedges(&mut self, identnr: i32) {
        let is_split = |s: &Self, pi: PointIndex| s.special_boundary_points.get(&pi).is_some_and(|sp| sp.domain_split);
        let layer_point = |s: &Self, pi: PointIndex, group: usize, k: usize| {
            if k == 0 {
                pi
            } else {
                s.new_point(pi, k as i32 - 1, group)
            }
        };
        let mut edges_done: BTreeSet<(PointIndex, PointIndex)> = BTreeSet::new();
        for seg in self.old_segments.clone() {
            let (p0, p1) = (seg[0], seg[1]);
            if !is_split(self, p0) || !is_split(self, p1) {
                continue;
            }
            let wd = self.special_boundary_points[&p0].wedge_domain;
            if wd != self.special_boundary_points[&p1].wedge_domain {
                continue;
            }
            if !edges_done.insert((p0.min(p1), p0.max(p1))) {
                continue;
            }
            let add_wedge = |s: &mut Self, tri: [(usize, usize); 3]| {
                let mut el = Element::new(ElementType::Prism).expect("prism");
                for i in 0..3 {
                    el[i] = layer_point(s, p0, tri[i].0, tri[i].1);
                    el[3 + i] = layer_point(s, p1, tri[i].0, tri[i].1);
                }
                el.set_index(VolumeRegionIndex::from_nr1(wd));
                let ei = s.mesh.add_volume_element(el);
                s.wedge_elements.push(ei);
            };
            for k in 1..=self.par_heights.len() {
                add_wedge(self, [(1, k - 1), (1, k), (0, k)]);
                if k > 1 {
                    add_wedge(self, [(1, k - 1), (0, k), (0, k - 1)]);
                }
            }
            for p in [p0, p1] {
                let (po, pa) = (self.new_point(p, -1, 1), self.new_point(p, -1, 0));
                if self.mesh.identifications().get(po, pa) == 0 {
                    self.mesh.identifications_mut().add(po, pa, identnr);
                }
            }
        }
    }

    /// Surface elements filling the holes at special boundary points.
    fn fill_special_point_holes(&mut self) -> Result<(), BoundaryLayerError> {
        let p2newsel = |s: &Self| {
            let mut t: Vec<Vec<usize>> = vec![Vec::new(); s.mesh.points().len()];
            for (i, el) in s.new_sels.iter().enumerate() {
                for &pi in el.pnums() {
                    t[pidx(pi)].push(i);
                }
            }
            t
        };
        let table = p2newsel(self);
        let specials: Vec<PointIndex> = self.special_boundary_points.keys().copied().collect();
        for &special_pi in &specials {
            let sp = self.special_boundary_points[&special_pi].clone();
            if sp.domain_split {
                continue;
            }
            if sp.growth_groups.len() != 2 {
                return Err(err("special_point.growth_groups.Size() != 2"));
            }
            let mut close_group: BTreeMap<i32, [BTreeSet<PointIndex>; 2]> = BTreeMap::new();
            for &sei in &self.p2sel[pidx(special_pi)] {
                let sel = self.mesh.surface_elements()[sei.idx().expect("element")];
                if !test(&self.moved_surfaces, sel.index().nr1()) {
                    continue;
                }
                let g = self.closest_group(special_pi, sei);
                for &p in sel.pnums() {
                    if p != special_pi {
                        close_group.entry(sel.index().nr1()).or_default()[g].insert(p);
                    }
                }
            }
            for (fi, groups) in close_group {
                let mapped_fi = self.si_map[fi as usize];
                let common: Vec<PointIndex> = groups[0].iter().copied().filter(|p| groups[1].contains(p)).collect();
                if let Some(&first) = common.first() {
                    if self.mapto[pidx(first)].is_empty() {
                        continue;
                    }
                    let pi_common = *self.mapto[pidx(first)].last().expect("new point");
                    let n0 = *sp.growth_groups[0].new_points.last().expect("new point");
                    let n1 = *sp.growth_groups[1].new_points.last().expect("new point");
                    for &sei in &table[pidx(pi_common)] {
                        let ns = self.new_sels[sei];
                        if ns.index().nr1() == mapped_fi && ns.pnums().contains(&n0) {
                            let mut sel = ns;
                            sel.invert();
                            for k in 0..sel.np() {
                                if sel[k] != pi_common && sel[k] != n0 {
                                    sel[k] = n1;
                                }
                            }
                            self.new_sels.push(sel);
                        }
                    }
                }
            }
        }
        // the table is upstream's, built before the first loop added elements
        for &pi in &specials {
            let sp = self.special_boundary_points[&pi].clone();
            if sp.domain_split {
                continue;
            }
            for igroup in 0..2 {
                let group = &sp.growth_groups[igroup];
                let mut faces: BTreeSet<i32> = group.faces.iter().map(|&f| self.si_map[f as usize]).collect();
                let pi_new = *group.new_points.last().expect("new point");
                let pi_new_other = *sp.growth_groups[1 - igroup].new_points.last().expect("new point");
                for &sei in &table[pidx(pi_new)] {
                    faces.remove(&self.new_sels[sei].index().nr1());
                }
                for &face in &faces {
                    for seg in self.new_segments.clone() {
                        if (seg[0] == pi_new || seg[1] == pi_new) && seg[0] != pi_new_other && seg[1] != pi_new_other {
                            let pi_other = if seg[0] == pi_new { seg[1] } else { seg[0] };
                            let is_correct_face =
                                table[pidx(pi_other)].iter().any(|&sei| self.new_sels[sei].index().nr1() == face);
                            if is_correct_face {
                                let mut sel = Element2d::default();
                                sel[0] = seg[1];
                                sel[1] = seg[0];
                                sel[2] = pi_new_other;
                                sel.set_index(FaceRegionIndex::from_nr1(face));
                                self.new_sels.push(sel);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// `SetDomInOut`.
    fn set_dom_in_out(&mut self) {
        if self.insert_only_volume_elements {
            return;
        }
        for i in 1..=self.nfd_old as i32 {
            if test(&self.moved_surfaces, i) {
                let mapped = self.si_map[i as usize];
                let dom = self.fd(mapped).domain_in();
                if dom > self.ndom_old {
                    self.fd_mut(i).set_domain_out(dom);
                } else {
                    let d = self.fd(mapped).domain_out();
                    self.fd_mut(i).set_domain_in(d);
                }
            }
        }
    }

    /// The domains of the side face descriptors (`SetDomInOutSides`).
    fn set_dom_in_out_sides(&mut self) {
        if self.insert_only_volume_elements {
            return;
        }
        let mut done = vec![false; self.mesh.nfd() + 1];
        let mut inv_si_map: BTreeMap<i32, i32> = BTreeMap::new();
        for (i, &s) in self.si_map.iter().enumerate() {
            inv_si_map.insert(s, i as i32);
        }
        let s2v = surface_to_volume_elements(self.mesh);
        for sei in 0..self.mesh.surface_elements().len() {
            let sel = self.mesh.surface_elements()[sei];
            let index = sel.index().nr1();
            if done[index as usize] {
                continue;
            }
            done[index as usize] = true;
            if (index as usize) < self.nfd_old && test(&self.moved_surfaces, index) {
                continue;
            }
            if self.fd(index).domain_in() != -1 {
                continue;
            }
            let mut dom = [-1i32; 2];
            for k in 0..2 {
                if let Some(e) = s2v[sei][k] {
                    dom[k] = self.mesh.volume_elements()[e].index().nr1();
                }
            }
            let fd_old = self.fd(inv_si_map[&index]);
            let dom_old = [fd_old.domain_in(), fd_old.domain_out()];
            for i in 0..2 {
                if dom[i] != -1 {
                    continue;
                }
                if dom_old[i] == 0 {
                    dom[i] = 0;
                    continue;
                }
                let mut dom_new = dom_old[i];
                if test(&self.domains, dom_old[i])
                    && self.new_mat_nrs.get(dom_old[i] as usize).copied().unwrap_or(-1) > 0
                {
                    dom_new = self.new_mat_nrs[dom_old[i] as usize];
                }
                dom[i] = if dom[1 - i] != dom_new { dom_new } else { dom_old[i] };
            }
            let fd = self.fd_mut(index);
            fd.set_domain_in(dom[0]);
            fd.set_domain_out(dom[1]);
        }
    }

    /// `AddSegments`.
    fn add_segments(&mut self) {
        let is_mapped = |s: &Self, pi: PointIndex| pidx(pi) >= s.mapto.len() || !s.mapto[pidx(pi)].is_empty();
        let unmark = |s: &mut Self, seg: Segment| {
            if s.mesh.has_edge_descriptor(&seg) {
                s.mesh.edge_descriptor_mut(seg.index()).expect("edge descriptor").set_edgenr(-1);
            }
        };
        if self.insert_only_volume_elements && self.params.disable_curving {
            for seg in self.old_segments.clone() {
                if is_mapped(self, seg[0]) || is_mapped(self, seg[1]) {
                    unmark(self, seg);
                }
            }
        }
        let new_segs = if self.insert_only_volume_elements {
            self.new_segments_on_moved_bnd.clone()
        } else {
            self.new_segments.clone()
        };
        if self.params.disable_curving {
            for seg in self.segments.clone() {
                if is_mapped(self, seg[0]) || is_mapped(self, seg[1]) {
                    unmark(self, seg);
                }
            }
            for seg in self.segments.clone() {
                let e = seg.index().nr1();
                if (e as usize) < self.is_edge_moved.len() && e >= 0 && self.is_edge_moved[e as usize] {
                    unmark(self, seg);
                }
            }
            for seg in &new_segs {
                unmark(self, *seg);
            }
        }
        if self.have_single_segments {
            // MergeAndAddSegments
            let mut already_added: ClosedHashTable<[PointIndex; 2], bool> =
                ClosedHashTable::new(2 * (self.segments.len() + 2 * new_segs.len()) + 8);
            self.mesh.segments_mut().clear();
            for seg in self.segments.iter().chain(new_segs.iter()) {
                let i2 = if seg[1] < seg[0] { [seg[1], seg[0]] } else { [seg[0], seg[1]] };
                if !already_added.contains(&i2) {
                    self.mesh.add_segment(*seg);
                    already_added.set(i2, true);
                }
            }
        } else {
            *self.mesh.segments_mut() = self.segments.clone();
            for seg in &new_segs {
                self.mesh.add_segment(*seg);
            }
        }
        for seg in self.free_segments.clone() {
            self.mesh.add_segment(seg);
        }
    }

    /// `AddSurfaceElements`.
    fn add_surface_elements(&mut self) {
        let sels =
            if self.insert_only_volume_elements { self.new_sels_on_moved_bnd.clone() } else { self.new_sels.clone() };
        for sel in sels {
            self.mesh.add_surface_element(sel);
        }
    }

    /// Generates the layer (`Perform`).
    ///
    /// # Errors
    ///
    /// See [`super::generate_boundary_layer`].
    pub fn perform(&mut self) -> Result<(), BoundaryLayerError> {
        if !self.domains.iter().any(|&b| b) {
            return Ok(());
        }
        if self.have_material_map {
            return Err(err("material maps (AddFacesBetweenDomains, SplitFacesByAdjacentDomains) are not ported"));
        }
        self.create_new_face_descriptors()?;
        self.calculate_growth_vectors();
        self.create_face_descriptors_sides();
        let segmap = self.build_seg_map();
        let in_surface_direction = self.project_growth_vectors_on_surface();
        self.insert_new_elements(&segmap, &in_surface_direction)?;
        self.set_dom_in_out();
        self.add_segments();
        self.mesh.calc_surfaces_of_node();
        self.mesh.update_topology();
        self.interpolate_growth_vectors();
        self.interpolate_surface_growth_vectors();
        self.add_surface_elements();
        if self.params.limit_growth_vectors {
            self.limit_growth_vector_lengths()?;
        }
        self.fix_surface_elements();

        if !self.params.disable_curving {
            let ident_nr = self.mesh.identifications_mut().nr_of_name("offset_points");
            self.mesh.identifications_mut().set_type(ident_nr, IdType::OFFSET_POINT);
            let keys: Vec<PointIndex> = self.growth_vector_map.keys().copied().collect();
            for pi in keys {
                let base_pi = self.mapfrom.get(pidx(pi)).copied().unwrap_or(PointIndex::INVALID);
                if base_pi.is_valid() && base_pi != pi {
                    self.mesh.identifications_mut().add(pi, base_pi, ident_nr);
                }
            }
        }

        let np = self.mesh.points().len();
        let mut displacement = vec![Vec3::splat(0.0); np];
        for (&pi, &(g, height)) in &self.growth_vector_map {
            displacement[pidx(pi)] = height * self.gw(g);
        }

        // identified base points get identified new points
        let maxnr = self.mesh.identifications().max_nr();
        for nr in 1..=maxnr {
            let periodic = self.mesh.identifications().typ(nr) == IdType::PERIODIC;
            for pair in self.mesh.identifications().pairs(nr) {
                let (p0, p1) = (pair[0], pair[1]);
                if p0.max(p1) >= self.first_new_pi {
                    continue;
                }
                let d = self.pt(p1) - self.pt(p0);
                let new0 = self.identified_new_points(p0, d, periodic);
                let new1 = self.identified_new_points(p1, -d, periodic);
                if new0.len() == new1.len() {
                    for i in 0..new0.len() {
                        self.mesh.identifications_mut().add(new0[i], new1[i], nr);
                    }
                }
            }
        }

        // periodic partners get the average displacement of their group
        {
            let mut root: Vec<usize> = (0..np).collect();
            fn find(root: &mut [usize], mut pi: usize) -> usize {
                while root[pi] != pi {
                    root[pi] = root[root[pi]];
                    pi = root[pi];
                }
                pi
            }
            for nr in 1..=self.mesh.identifications().max_nr() {
                if self.mesh.identifications().typ(nr) != IdType::PERIODIC {
                    continue;
                }
                let pairs = self.mesh.identifications().pairs(nr);
                if pairs.is_empty() {
                    continue;
                }
                let shift = self.pt(pairs[0][1]) - self.pt(pairs[0][0]);
                let translation = pairs
                    .iter()
                    .all(|p| (self.pt(p[1]) - self.pt(p[0]) - shift).length() <= 1e-8 * (1.0 + shift.length()));
                if !translation {
                    continue;
                }
                for p in &pairs {
                    let r0 = find(&mut root, pidx(p[0]));
                    let r1 = find(&mut root, pidx(p[1]));
                    if r0 != r1 {
                        root[r0.max(r1)] = r0.min(r1);
                    }
                }
            }
            let mut sum = vec![Vec3::splat(0.0); np];
            let mut cnt = vec![0usize; np];
            for pi in 0..np {
                let r = find(&mut root, pi);
                sum[r] += displacement[pi];
                cnt[r] += 1;
            }
            for pi in 0..np {
                let r = find(&mut root, pi);
                if cnt[r] > 1 {
                    displacement[pi] = (1.0 / cnt[r] as f64) * sum[r];
                }
            }
        }

        for pi in 0..np {
            let mp = &mut self.mesh.points_mut()[pi];
            let p = *mp.point() + displacement[pi];
            let (layer, typ, sing) = (mp.layer(), mp.typ(), mp.singularity());
            let mut moved = netgen_mesh::MeshPoint::new(p, layer, typ);
            moved.set_singularity(sing);
            *mp = moved;
        }

        // orient the wedges like the layer prisms
        if !self.wedge_elements.is_empty() {
            let orientation = |s: &Self, el: &Element| {
                let p = |i: usize| s.pt(el[i]);
                determinant(&(p(1) - p(0)), &(p(2) - p(0)), &(p(3) - p(0))) > 0.0
            };
            let wedges: BTreeSet<usize> = self.wedge_elements.iter().map(|e| e.idx().expect("element")).collect();
            let reference = self
                .mesh
                .volume_elements()
                .iter()
                .enumerate()
                .find(|(i, el)| el.typ() == ElementType::Prism && !wedges.contains(i))
                .map(|(_, el)| orientation(self, el));
            if let Some(reference) = reference {
                for ei in self.wedge_elements.clone() {
                    let el = self.mesh.volume_elements()[ei.idx().expect("element")];
                    if orientation(self, &el) != reference {
                        self.mesh.volume_element_mut(ei).expect("element").invert();
                    }
                }
            }
        }

        // upstream's workaround for edge numbers on moved boundaries
        if self.insert_only_volume_elements {
            *self.mesh.segments_mut() = self.old_segments.clone();
        }

        self.mesh.calc_surfaces_of_node();
        // ClearEdges: the edge numbering only
        self.mesh.clear_topology_edges();
        self.mesh.update_topology();
        self.set_dom_in_out_sides();
        Ok(())
    }

    /// The new points of `pi` an identified partner maps to
    /// (`identifiedNewPoints`).
    fn identified_new_points(&self, pi: PointIndex, to_partner: Vec3, periodic: bool) -> Vec<PointIndex> {
        match self.special_boundary_points.get(&pi) {
            Some(sp) if sp.domain_split => {
                let groups = &sp.growth_groups;
                let mut best = 0;
                if !periodic {
                    for i in 0..groups.len() {
                        if groups[i].growth_vector * to_partner / groups[i].growth_vector.length()
                            > groups[best].growth_vector * to_partner / groups[best].growth_vector.length()
                        {
                            best = i;
                        }
                    }
                }
                groups[best].new_points.clone()
            }
            _ => self.mapto.get(pidx(pi)).cloned().unwrap_or_default(),
        }
    }
}

/// For each surface element the (up to two) volume elements with its face,
/// the larger index first (`GetSurface2VolumeElement`).
fn surface_to_volume_elements(mesh: &netgen_mesh::Mesh) -> Vec<[Option<usize>; 2]> {
    let key = |pts: &[PointIndex]| {
        let mut v = pts.to_vec();
        v.sort();
        v
    };
    let mut face2surfel: BTreeMap<Vec<PointIndex>, usize> = BTreeMap::new();
    for (i, sel) in mesh.surface_elements().iter().enumerate() {
        face2surfel.insert(key(sel.vertices()), i);
    }
    let mut s2v = vec![[None, None]; mesh.surface_elements().len()];
    let mut nvol = vec![0usize; mesh.surface_elements().len()];
    for (ei, el) in mesh.volume_elements().iter().enumerate() {
        for k in 1..=el.nfaces() {
            let mut face = Element2d::default();
            el.get_face(k, &mut face);
            if let Some(&sei) = face2surfel.get(&key(face.vertices())) {
                if nvol[sei] < 2 {
                    s2v[sei][nvol[sei]] = Some(ei);
                }
                nvol[sei] += 1;
            }
        }
    }
    for s in &mut s2v {
        if let (Some(a), Some(b)) = (s[0], s[1]) {
            if b > a {
                s.swap(0, 1);
            }
        }
    }
    s2v
}
