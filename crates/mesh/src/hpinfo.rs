//! Per-element data of hp- and p-refinement (`Mesh::HPElementInfo`): the
//! hp element an element was made from and its polynomial orders, kept in
//! side arrays that stay empty until something is set.

use crate::index::{ElementIndex, SegmentIndex, SurfaceElementIndex};
use crate::mesh::Mesh;

/// The hp data of an element (`HPElementInfo`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct HpElementInfo {
    /// The hp element it was made from, -1 if none.
    pub hp_elnr: i32,
    /// Order in the first direction.
    pub orderx: u8,
    /// Order in the second direction.
    pub ordery: u8,
    /// Order in the third direction.
    pub orderz: u8,
}

impl Default for HpElementInfo {
    fn default() -> Self {
        Self { hp_elnr: -1, orderx: 1, ordery: 1, orderz: 1 }
    }
}

/// Grows a non-empty side array to `n` entries with defaults.
pub(crate) fn size_side_array(info: &mut Vec<HpElementInfo>, n: usize) {
    if !info.is_empty() && info.len() < n {
        info.resize(n, HpElementInfo::default());
    }
}

fn get(info: &[HpElementInfo], i: Option<usize>) -> HpElementInfo {
    i.and_then(|i| info.get(i)).copied().unwrap_or_default()
}

/// `SetHPInfo`: allocates the array (to `n` entries) unless the value is
/// the default.
fn set(info: &mut Vec<HpElementInfo>, n: usize, i: Option<usize>, val: HpElementInfo) {
    let Some(i) = i else { return };
    if i >= info.len() {
        if val == HpElementInfo::default() {
            return;
        }
        if info.len() < n {
            info.resize(n, HpElementInfo::default());
        }
    }
    if let Some(v) = info.get_mut(i) {
        *v = val;
    }
}

impl Mesh {
    /// The hp data of volume element `ei` (`GetHPInfo`).
    pub fn hp_info_volume(&self, ei: ElementIndex) -> HpElementInfo {
        get(&self.hp_volinfo, ei.idx())
    }

    /// The hp data of surface element `sei`.
    pub fn hp_info_surface(&self, sei: SurfaceElementIndex) -> HpElementInfo {
        get(&self.hp_surfinfo, sei.idx())
    }

    /// The hp data of segment `si`.
    pub fn hp_info_segment(&self, si: SegmentIndex) -> HpElementInfo {
        get(&self.hp_seginfo, si.idx())
    }

    /// Sets the hp data of volume element `ei` (`SetHPInfo`).
    pub fn set_hp_info_volume(&mut self, ei: ElementIndex, val: HpElementInfo) {
        let n = self.volelements.len();
        set(&mut self.hp_volinfo, n, ei.idx(), val);
    }

    /// Sets the hp data of surface element `sei`.
    pub fn set_hp_info_surface(&mut self, sei: SurfaceElementIndex, val: HpElementInfo) {
        let n = self.surfelements.len();
        set(&mut self.hp_surfinfo, n, sei.idx(), val);
    }

    /// Sets the hp data of segment `si`.
    pub fn set_hp_info_segment(&mut self, si: SegmentIndex, val: HpElementInfo) {
        let n = self.segments.len();
        set(&mut self.hp_seginfo, n, si.idx(), val);
    }

    /// `SetOrder(ElementIndex, ox, oy, oz)`; orders are stored as bytes,
    /// like upstream.
    pub fn set_order_volume(&mut self, ei: ElementIndex, ox: i32, oy: i32, oz: i32) {
        let mut h = self.hp_info_volume(ei);
        (h.orderx, h.ordery, h.orderz) = (ox as u8, oy as u8, oz as u8);
        self.set_hp_info_volume(ei, h);
    }

    /// `SetOrder(SurfaceElementIndex, ox, oy)`: the third order is 1.
    pub fn set_order_surface(&mut self, sei: SurfaceElementIndex, ox: i32, oy: i32) {
        let mut h = self.hp_info_surface(sei);
        (h.orderx, h.ordery, h.orderz) = (ox as u8, oy as u8, 1);
        self.set_hp_info_surface(sei, h);
    }

    /// Sizes the volume side array to the elements (`AllocateHPInfo`).
    pub fn allocate_hp_info_volume(&mut self) {
        let n = self.volelements.len();
        if self.hp_volinfo.len() < n {
            self.hp_volinfo.resize(n, HpElementInfo::default());
        }
    }

    /// Sizes the surface side array to the elements (`AllocateHPInfo`).
    pub fn allocate_hp_info_surface(&mut self) {
        let n = self.surfelements.len();
        if self.hp_surfinfo.len() < n {
            self.hp_surfinfo.resize(n, HpElementInfo::default());
        }
    }

    /// Removes all segments (`ClearSegments`).
    pub fn clear_segments(&mut self) {
        self.segments.clear();
        self.hp_seginfo.clear();
    }
}
