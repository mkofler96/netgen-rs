//! Small elements in non-mesh numberings (`MiniElement2dT`, `MiniElementT`
//! in `meshtype.hpp`): faces and volume elements of the front, of the local
//! environment and of the rules.

use netgen_mesh::ElementType;

/// A triangle or quadrilateral with point type `I` (`MiniElement2dT<I>`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct MiniElement2d<I> {
    np: usize,
    pnum: [I; 4],
    deleted: bool,
}

impl<I: Copy + Default> Default for MiniElement2d<I> {
    /// A triangle with invalid points.
    fn default() -> Self {
        Self::new(3)
    }
}

impl<I: Copy + Default> MiniElement2d<I> {
    /// An element with `np` (3 or 4) invalid points.
    pub fn new(np: usize) -> Self {
        Self { np, pnum: [I::default(); 4], deleted: false }
    }

    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.np
    }

    /// Sets the number of points (`SetNP`).
    pub fn set_np(&mut self, np: usize) {
        self.np = np;
    }

    /// Point `i`, 1-based (`PNum`).
    pub fn pnum(&self, i: usize) -> I {
        self.pnum[i - 1]
    }

    /// Point `i`, 1-based, cyclic (`PNumMod`).
    pub fn pnum_mod(&self, i: usize) -> I {
        self.pnum[(i - 1) % self.np]
    }

    /// The points (`PNums`).
    pub fn pnums(&self) -> &[I] {
        &self.pnum[..self.np]
    }

    /// Marks the element deleted and invalidates its points (`Delete`).
    pub fn delete(&mut self) {
        self.deleted = true;
        self.pnum = [I::default(); 4];
    }

    /// Is the element deleted? (`IsDeleted`)
    pub fn is_deleted(&self) -> bool {
        self.deleted
    }
}

impl<I> std::ops::Index<usize> for MiniElement2d<I> {
    type Output = I;
    fn index(&self, i: usize) -> &I {
        &self.pnum[i]
    }
}

impl<I> std::ops::IndexMut<usize> for MiniElement2d<I> {
    fn index_mut(&mut self, i: usize) -> &mut I {
        &mut self.pnum[i]
    }
}

/// A volume element with up to 8 points of type `I` (`MiniElementT<I>`).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct MiniElement<I> {
    typ: ElementType,
    pnum: [I; 8],
}

impl<I: Copy + Default> Default for MiniElement<I> {
    /// A tet with invalid points.
    fn default() -> Self {
        Self { typ: ElementType::Tet, pnum: [I::default(); 8] }
    }
}

impl<I: Copy + Default> MiniElement<I> {
    /// The element type.
    pub fn typ(&self) -> ElementType {
        self.typ
    }

    /// Number of points (`GetNP`).
    pub fn np(&self) -> usize {
        self.typ.np()
    }

    /// Sets the type: tet, pyramid, prism, `Hex7` or hex (`SetType`); other
    /// types are ignored (upstream prints an error and keeps the point
    /// count).
    pub fn set_typ(&mut self, typ: ElementType) {
        use ElementType::*;
        if matches!(typ, Tet | Pyramid | Prism | Hex7 | Hex) {
            self.typ = typ;
        }
    }

    /// Point `i`, 1-based (`PNum`).
    pub fn pnum(&self, i: usize) -> I {
        self.pnum[i - 1]
    }

    /// The points (`PNums`).
    pub fn pnums(&self) -> &[I] {
        &self.pnum[..self.np()]
    }
}

impl<I> std::ops::Index<usize> for MiniElement<I> {
    type Output = I;
    fn index(&self, i: usize) -> &I {
        &self.pnum[i]
    }
}

impl<I> std::ops::IndexMut<usize> for MiniElement<I> {
    fn index_mut(&mut self, i: usize) -> &mut I {
        &mut self.pnum[i]
    }
}
