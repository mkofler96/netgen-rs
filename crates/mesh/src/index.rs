//! Typed indices (`Index<T, TIndex, BASE>` and its subclasses in
//! `meshtype.hpp`).
//!
//! Every index stores its **0-based** number as an `i32`; `-1` is the invalid
//! index. That is exactly upstream's model: a raw value `i` with base `B` has
//! the 0-based number `i - B`, and `IsValid()` is `i != B - 1`. Which base an
//! index has upstream only matters at the boundaries (file formats, external
//! interfaces), so it is kept as a per-type convention of `nr1`/`nr0` use:
//!
//! | Rust type | Upstream | Base | Text I/O |
//! |---|---|---|---|
//! | [`PointIndex`] | `PointIndex` | 1 | 1-based |
//! | [`ElementIndex`], [`SurfaceElementIndex`], [`SegmentIndex`], [`PointElementIndex`] | `ElIndex<D>` | 0 | 0-based |
//! | [`VolumeRegionIndex`], [`FaceRegionIndex`], [`EdgeRegionIndex`], [`VertexRegionIndex`] | `RegionIndex<D>` | 1 | 1-based |
//!
//! Ordering compares the numbers, like upstream's `a - b < 0`. An invalid index
//! sorts before every valid one.

/// Defines a typed index: an `i32` 0-based number with `-1` as the invalid
/// value, the conversions `from_nr0` / `from_nr1` / `nr0` / `nr1`, ordering,
/// `Default` (invalid) and a readable `Debug`. Used for the mesh indices
/// here and for the local index spaces of the meshing algorithms.
#[macro_export]
macro_rules! typed_index {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
        pub struct $name(i32);

        impl $name {
            /// The invalid index (`INVALID`), 0-based number `-1`.
            pub const INVALID: Self = Self(-1);

            /// The index with 0-based number `nr0` (`FromNr0`).
            #[inline]
            pub const fn from_nr0(nr0: i32) -> Self {
                Self(nr0)
            }

            /// The index with 1-based number `nr1` (`FromNr1`).
            #[inline]
            pub const fn from_nr1(nr1: i32) -> Self {
                Self(nr1 - 1)
            }

            /// The index of the `i`-th entry of an array.
            ///
            /// # Panics
            ///
            /// If `i` does not fit into an `i32`.
            #[inline]
            pub fn from_usize(i: usize) -> Self {
                Self(i32::try_from(i).expect(concat!(stringify!($name), " overflow")))
            }

            /// 0-based number (`Nr0`), `-1` if invalid.
            #[inline]
            pub const fn nr0(self) -> i32 {
                self.0
            }

            /// 1-based number (`Nr1`), `0` if invalid.
            #[inline]
            pub const fn nr1(self) -> i32 {
                self.0 + 1
            }

            /// Position in an array, `None` for negative numbers.
            #[inline]
            pub fn idx(self) -> Option<usize> {
                usize::try_from(self.0).ok()
            }

            /// Is this not the invalid index? (`IsValid`)
            ///
            /// Like upstream, only `-1` is invalid; other negative numbers
            /// (which only garbage input produces) count as valid.
            #[inline]
            pub const fn is_valid(self) -> bool {
                self.0 != -1
            }

            /// Sets this to the invalid index (`Invalidate`).
            #[inline]
            pub fn invalidate(&mut self) {
                self.0 = -1;
            }

            /// The next index (`++`).
            #[inline]
            pub const fn next(self) -> Self {
                Self(self.0 + 1)
            }
        }

        impl From<usize> for $name {
            fn from(i: usize) -> Self {
                Self::from_usize(i)
            }
        }

        impl Default for $name {
            /// The invalid index.
            fn default() -> Self {
                Self::INVALID
            }
        }

        impl ::core::fmt::Debug for $name {
            fn fmt(&self, f: &mut ::core::fmt::Formatter<'_>) -> ::core::fmt::Result {
                if self.is_valid() {
                    write!(f, concat!(stringify!($name), "(nr0={})"), self.0)
                } else {
                    f.write_str(concat!(stringify!($name), "::INVALID"))
                }
            }
        }
    };
}

typed_index!(
    /// A mesh point (`PointIndex`, upstream base 1).
    PointIndex
);
typed_index!(
    /// A volume element (`ElementIndex = ElIndex<3>`, base 0).
    ElementIndex
);
typed_index!(
    /// A surface element (`SurfaceElementIndex = ElIndex<2>`, base 0).
    SurfaceElementIndex
);
typed_index!(
    /// A line segment (`SegmentIndex = ElIndex<1>`, base 0).
    SegmentIndex
);
typed_index!(
    /// A point element (`PointElementIndex = ElIndex<0>`, base 0).
    PointElementIndex
);
typed_index!(
    /// A volume region, i.e. a domain (`VolumeRegionIndex = RegionIndex<3>`,
    /// base 1).
    VolumeRegionIndex
);
typed_index!(
    /// A face region, i.e. a face descriptor (`FaceRegionIndex =
    /// RegionIndex<2>`, base 1).
    FaceRegionIndex
);
typed_index!(
    /// An edge region, i.e. an edge descriptor (`EdgeRegionIndex =
    /// RegionIndex<1>`, base 1).
    EdgeRegionIndex
);
typed_index!(
    /// A vertex region (`VertexRegionIndex = RegionIndex<0>`, base 1).
    VertexRegionIndex
);

/// `n` consecutive indices starting at number 0 (`Array::Range()`).
pub fn range<I: From<usize>>(n: usize) -> impl DoubleEndedIterator<Item = I> + ExactSizeIterator {
    (0..n).map(I::from)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbering() {
        let p = PointIndex::from_nr1(1);
        assert_eq!(p.nr0(), 0);
        assert_eq!(p.idx(), Some(0));
        assert!(p.is_valid());
        assert!(!PointIndex::INVALID.is_valid());
        assert_eq!(PointIndex::INVALID.nr1(), 0);
        assert!(PointIndex::INVALID < p);
        assert_eq!(SegmentIndex::from_nr0(-1), SegmentIndex::INVALID);
        let v: Vec<FaceRegionIndex> = range(3).collect();
        assert_eq!(v[2].nr1(), 3);
    }
}
