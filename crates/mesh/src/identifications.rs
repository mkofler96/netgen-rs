//! Identified points: periodic boundaries, close surfaces, ...
//! (`Identifications` in `meshtype.hpp` / `meshtype.cpp`).

use crate::hashtable::ClosedHashTable;
use crate::index::PointIndex;

/// Kind of an identification (`Identifications::ID_TYPE`).
///
/// A newtype rather than an enum because files may carry any byte value.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct IdType(pub u8);

impl IdType {
    /// Not specified (`UNDEFINED`), also the type of unknown numbers.
    pub const UNDEFINED: Self = Self(1);
    /// Periodic boundary (`PERIODIC`).
    pub const PERIODIC: Self = Self(2);
    /// Close surfaces (`CLOSESURFACES`).
    pub const CLOSESURFACES: Self = Self(3);
    /// Close edges (`CLOSEEDGES`).
    pub const CLOSEEDGES: Self = Self(4);
    /// Offset point (`OFFSET_POINT`).
    pub const OFFSET_POINT: Self = Self(5);
}

impl Default for IdType {
    fn default() -> Self {
        Self::UNDEFINED
    }
}

/// ngcore's `Array<string>` with its allocation behaviour.
///
/// `SetSize` only moves the logical end, so shrinking and growing again
/// within the allocation brings old names back; reallocation (doubling) keeps
/// only the logical part. `Identifications::MapPoints` relies on the former
/// to keep names across `Delete`.
#[derive(Clone, Debug, Default)]
struct NgStringArray {
    store: Vec<String>,
    len: usize,
}

impl NgStringArray {
    fn grow(&mut self, minsize: usize) {
        let nsize = (2 * self.store.len()).max(minsize);
        let mut store = vec![String::new(); nsize];
        for (dst, src) in store.iter_mut().zip(self.store.drain(..self.len)) {
            *dst = src;
        }
        self.store = store;
    }

    fn set_size(&mut self, n: usize) {
        if n > self.store.len() {
            self.grow(n);
        }
        self.len = n;
    }

    fn append(&mut self, s: String) {
        if self.len == self.store.len() {
            self.grow(self.len + 1);
        }
        self.store[self.len] = s;
        self.len += 1;
    }

    fn as_slice(&self) -> &[String] {
        &self.store[..self.len]
    }
}

/// Pairs of identified points with an identification number (1-based) per
/// pair, plus a type and name per number (`Identifications`).
#[derive(Clone, Debug)]
pub struct Identifications {
    /// pair -> identification number (the last one added)
    identifiedpoints: ClosedHashTable<[PointIndex; 2], i32>,
    /// (pair, number) -> 1
    identifiedpoints_nr: ClosedHashTable<([PointIndex; 2], i32), i32>,
    /// row `nr`: the pairs of identification `nr`, in insertion order
    idpoints_table: Vec<Vec<[PointIndex; 2]>>,
    types: Vec<IdType>,
    maxidentnr: i32,
    names: NgStringArray,
}

impl Default for Identifications {
    fn default() -> Self {
        Self {
            identifiedpoints: ClosedHashTable::new(100),
            identifiedpoints_nr: ClosedHashTable::new(100),
            idpoints_table: Vec::new(),
            types: Vec::new(),
            maxidentnr: 0,
            names: NgStringArray::default(),
        }
    }
}

impl Identifications {
    /// No identifications.
    pub fn new() -> Self {
        Self::default()
    }

    /// Removes all pairs (`Delete`). Types and names stay.
    pub fn delete(&mut self) {
        self.identifiedpoints.clear();
        self.identifiedpoints_nr.clear();
        self.idpoints_table.clear();
        self.maxidentnr = 0;
    }

    /// Removes all pairs, keeping the largest number, types and names
    /// (the `DeleteData` calls of `DeleteInnerPointIdentifications`).
    pub fn delete_data(&mut self) {
        self.identifiedpoints.clear();
        self.identifiedpoints_nr.clear();
        self.idpoints_table.clear();
    }

    /// Identifies `pi1` with `pi2` under number `identnr` (`Add`).
    ///
    /// # Panics
    ///
    /// If `identnr` is negative.
    pub fn add(&mut self, pi1: PointIndex, pi2: PointIndex, identnr: i32) {
        let pair = [pi1, pi2];
        self.identifiedpoints.set(pair, identnr);
        self.identifiedpoints_nr.set((pair, identnr), 1);
        if identnr > self.maxidentnr {
            self.maxidentnr = identnr;
        }
        self.names.set_size(self.maxidentnr as usize);
        let row = usize::try_from(identnr).expect("negative identification number");
        if row + 1 > self.idpoints_table.len() {
            self.idpoints_table.resize(row + 1, Vec::new());
        }
        self.idpoints_table[row].push(pair);
    }

    /// Identifies `pi1` with `pi2` under the number named `name`, and sets
    /// that number's type.
    pub fn add_named(&mut self, pi1: PointIndex, pi2: PointIndex, name: &str, typ: IdType) {
        let nr = self.nr_of_name(name);
        self.add(pi1, pi2, nr);
        self.set_type(nr, typ);
    }

    /// The identification number of the ordered pair, 0 if none (`Get`).
    pub fn get(&self, pi1: PointIndex, pi2: PointIndex) -> i32 {
        self.identifiedpoints.get(&[pi1, pi2]).unwrap_or(0)
    }

    /// The identification number of the pair in either order, 0 if none
    /// (`GetSymmetric`).
    pub fn get_symmetric(&self, pi1: PointIndex, pi2: PointIndex) -> i32 {
        self.identifiedpoints.get(&[pi1, pi2]).or_else(|| self.identifiedpoints.get(&[pi2, pi1])).unwrap_or(0)
    }

    /// Is the ordered pair identified under `nr`? (`Get(pi1, pi2, nr)`)
    pub fn has(&self, pi1: PointIndex, pi2: PointIndex, nr: i32) -> bool {
        self.identifiedpoints_nr.contains(&([pi1, pi2], nr))
    }

    /// Is the ordered pair identified at all? (`Used`)
    pub fn used(&self, pi1: PointIndex, pi2: PointIndex) -> bool {
        self.identifiedpoints.contains(&[pi1, pi2])
    }

    /// Is the pair identified in either order? (`UsedSymmetric`)
    pub fn used_symmetric(&self, pi1: PointIndex, pi2: PointIndex) -> bool {
        self.used(pi1, pi2) || self.used(pi2, pi1)
    }

    /// The map `p -> identified point` of identification `identnr` (all
    /// identifications for 0) over `np` points; unidentified points map to
    /// the invalid index (`GetMap`).
    pub fn map(&self, identnr: i32, np: usize, symmetric: bool) -> Vec<PointIndex> {
        let mut map = vec![PointIndex::INVALID; np];
        let mut set = |a: PointIndex, b: PointIndex| {
            map[a.idx().expect("invalid point in identification")] = b;
        };
        let row = usize::try_from(identnr).ok().filter(|&r| r != 0 && r < self.idpoints_table.len());
        if let Some(row) = row {
            for &[a, b] in &self.idpoints_table[row] {
                set(a, b);
                if symmetric {
                    set(b, a);
                }
            }
        } else {
            for (([a, b], nr), _) in self.identifiedpoints_nr.iter() {
                if nr == identnr || identnr == 0 {
                    set(a, b);
                    if symmetric {
                        set(b, a);
                    }
                }
            }
        }
        map
    }

    /// All `(pair, number)` entries in table order (`GetPairs()`).
    pub fn all_pairs(&self) -> Vec<([PointIndex; 2], i32)> {
        self.identifiedpoints_nr.iter().map(|(k, _)| k).collect()
    }

    /// The pairs of identification `identnr` in table order; for 0 every
    /// identified pair once (`GetPairs(identnr, ...)`).
    pub fn pairs(&self, identnr: i32) -> Vec<[PointIndex; 2]> {
        if identnr == 0 {
            self.identifiedpoints.iter().map(|(k, _)| k).collect()
        } else {
            self.identifiedpoints_nr.iter().filter(|((_, nr), _)| *nr == identnr).map(|((p, _), _)| p).collect()
        }
    }

    /// `(pair, number)` entries of the pair table, in table order: the raw
    /// state behind [`get`](Self::get).
    pub fn pair_numbers(&self) -> impl Iterator<Item = ([PointIndex; 2], i32)> + '_ {
        self.identifiedpoints.iter()
    }

    /// Largest identification number used (`GetMaxNr`).
    pub fn max_nr(&self) -> i32 {
        self.maxidentnr
    }

    /// Type of identification `identnr` (1-based), `UNDEFINED` if unset
    /// (`GetType`). Upstream reads out of bounds for numbers below 1 (which
    /// `IdentifyPeriodicBoundaries` can add); they are undefined here.
    pub fn typ(&self, identnr: i32) -> IdType {
        if identnr < 1 {
            IdType::UNDEFINED
        } else if identnr <= self.types.len() as i32 {
            self.types[(identnr - 1) as usize]
        } else {
            IdType::UNDEFINED
        }
    }

    /// Sets the type of identification `identnr` (1-based) (`SetType`).
    pub fn set_type(&mut self, identnr: i32, typ: IdType) {
        while (self.types.len() as i32) < identnr {
            self.types.push(IdType::UNDEFINED);
        }
        self.types[(identnr - 1) as usize] = typ;
    }

    /// The number named `name`, appending the name if it is new (`GetNr`).
    pub fn nr_of_name(&mut self, name: &str) -> i32 {
        let pos = match self.names.as_slice().iter().position(|n| n == name) {
            Some(pos) => pos,
            None => {
                self.names.append(name.to_owned());
                self.names.len - 1
            }
        };
        pos as i32 + 1
    }

    /// Name of identification `nr` (1-based), empty if unset (`GetName`).
    pub fn name(&self, nr: i32) -> &str {
        if nr <= self.names.len as i32 {
            &self.names.as_slice()[(nr - 1) as usize]
        } else {
            ""
        }
    }

    /// Sets the name of identification `nr` (1-based) (`SetName`).
    pub fn set_name(&mut self, nr: i32, name: &str) {
        while (self.names.len as i32) < nr {
            self.names.append(String::new());
        }
        self.names.store[(nr - 1) as usize] = name.to_owned();
    }

    /// The state `DoArchive` stores: the largest number, the two hash
    /// tables, the pairs per number, the types and the names.
    #[allow(clippy::type_complexity)]
    pub(crate) fn archive_parts(
        &self,
    ) -> (
        i32,
        &ClosedHashTable<[PointIndex; 2], i32>,
        &ClosedHashTable<([PointIndex; 2], i32), i32>,
        &[Vec<[PointIndex; 2]>],
        &[IdType],
        &[String],
    ) {
        (
            self.maxidentnr,
            &self.identifiedpoints,
            &self.identifiedpoints_nr,
            &self.idpoints_table,
            &self.types,
            self.names.as_slice(),
        )
    }

    /// Identifications from the state `DoArchive` restores (the inverse of
    /// [`archive_parts`](Self::archive_parts)).
    pub(crate) fn from_archive_parts(
        maxidentnr: i32,
        identifiedpoints: ClosedHashTable<[PointIndex; 2], i32>,
        identifiedpoints_nr: ClosedHashTable<([PointIndex; 2], i32), i32>,
        idpoints_table: Vec<Vec<[PointIndex; 2]>>,
        types: Vec<IdType>,
        names: Vec<String>,
    ) -> Self {
        let len = names.len();
        Self {
            identifiedpoints,
            identifiedpoints_nr,
            idpoints_table,
            types,
            maxidentnr,
            names: NgStringArray { store: names, len },
        }
    }

    /// Renumbers the points with `op2np` (old -> new); pairs with an invalid
    /// new point are dropped (`MapPoints`).
    pub fn map_points(&mut self, op2np: &[PointIndex]) {
        let pairs = self.all_pairs();
        self.delete();
        for ([a, b], nr) in pairs {
            let p1 = op2np[a.idx().expect("invalid point")];
            let p2 = op2np[b.idx().expect("invalid point")];
            if p1.is_valid() && p2.is_valid() {
                self.add(p1, p2, nr);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(i: i32) -> PointIndex {
        PointIndex::from_nr1(i)
    }

    #[test]
    fn add_and_query() {
        let mut id = Identifications::new();
        id.add(p(1), p(2), 1);
        id.add(p(3), p(4), 2);
        id.add(p(1), p(2), 2);
        assert_eq!(id.get(p(1), p(2)), 2);
        assert_eq!(id.get_symmetric(p(2), p(1)), 2);
        assert!(id.has(p(1), p(2), 1));
        assert_eq!(id.max_nr(), 2);
        assert_eq!(id.pairs(2).len(), 2);
        assert_eq!(id.typ(1), IdType::UNDEFINED);
        let m = id.map(2, 4, true);
        assert_eq!(m[3], p(3));
    }

    #[test]
    fn names_survive_delete_like_upstream() {
        let mut id = Identifications::new();
        id.add(p(1), p(2), 2);
        id.set_name(2, "periodic");
        id.map_points(&[p(5), p(6)]);
        assert_eq!(id.get(p(5), p(6)), 2);
        assert_eq!(id.name(2), "periodic");
    }
}
