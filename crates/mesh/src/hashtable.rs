//! ngcore's `ClosedHashTable` (`core/hashtable.hpp`): open addressing with
//! linear probing, sized in powers of two.
//!
//! It is ported exactly, hash functions included, because netgen *iterates*
//! these tables (e.g. `.vol` files list identified points in table order), so
//! the slot layout is observable. Use a `HashMap` wherever only lookups
//! matter.
//!
//! This belongs to ngcore and will move to a `netgen-core` crate once one
//! exists.

use crate::index::PointIndex;

/// A key of a [`ClosedHashTable`] (`CHT_trait<T>`): an invalid value that
/// marks empty slots, and the hash function.
pub trait ChtKey: Copy + Eq {
    /// The key that marks free slots (`CHT_trait::Invalid`).
    fn invalid() -> Self;
    /// Hash, already reduced with `mask` (`CHT_trait::HashValue`).
    fn hash_value(&self, mask: usize) -> usize;
}

/// `size_t(i)`: sign-extending conversion, as C++ does for negative ints.
#[inline]
fn szt(i: i32) -> usize {
    i as isize as usize
}

impl ChtKey for i32 {
    fn invalid() -> Self {
        -1
    }
    fn hash_value(&self, mask: usize) -> usize {
        szt(*self) & mask
    }
}

impl ChtKey for [i32; 2] {
    fn invalid() -> Self {
        [-1, -1]
    }
    /// `HashValue2(IVec<2>)`: `(113 a + b) & mask`.
    fn hash_value(&self, mask: usize) -> usize {
        113usize.wrapping_mul(szt(self[0])).wrapping_add(szt(self[1])) & mask
    }
}

impl ChtKey for PointIndex {
    fn invalid() -> Self {
        PointIndex::INVALID
    }
    /// `(pi - IndexBASE<PointIndex>()) & mask`
    fn hash_value(&self, mask: usize) -> usize {
        szt(self.nr0()) & mask
    }
}

impl ChtKey for [PointIndex; 2] {
    fn invalid() -> Self {
        [PointIndex::INVALID; 2]
    }
    /// `HashValue2(IVec<2>(nr0, nr0))`: `(113 a + b) & mask`.
    fn hash_value(&self, mask: usize) -> usize {
        113usize.wrapping_mul(szt(self[0].nr0())).wrapping_add(szt(self[1].nr0())) & mask
    }
}

impl ChtKey for [PointIndex; 3] {
    fn invalid() -> Self {
        [PointIndex::INVALID; 3]
    }
    /// `HashValue2(IVec<3>(nr0, nr0, nr0))`: `(113 a + 59 b + c) & mask`.
    fn hash_value(&self, mask: usize) -> usize {
        113usize
            .wrapping_mul(szt(self[0].nr0()))
            .wrapping_add(59usize.wrapping_mul(szt(self[1].nr0())))
            .wrapping_add(szt(self[2].nr0()))
            & mask
    }
}

impl<A: ChtKey, B: ChtKey> ChtKey for (A, B) {
    fn invalid() -> Self {
        (A::invalid(), B::invalid())
    }
    /// `(hash(a) + hash(b)) & mask`
    fn hash_value(&self, mask: usize) -> usize {
        self.0.hash_value(mask).wrapping_add(self.1.hash_value(mask)) & mask
    }
}

/// `RoundUp2`: the smallest power of two `>= i` (1 for 0).
fn round_up2(i: usize) -> usize {
    let mut res = 1;
    while res < i {
        res *= 2;
    }
    res
}

/// Hash table with open addressing (`ClosedHashTable<T_HASH, T>`).
///
/// It doubles its size *before* inserting into a table that is more than half
/// full, like upstream.
#[derive(Clone, Debug)]
pub struct ClosedHashTable<K, V> {
    size: usize,
    mask: usize,
    used: usize,
    hash: Vec<K>,
    cont: Vec<V>,
}

impl<K: ChtKey, V: Copy + Default> Default for ClosedHashTable<K, V> {
    /// 128 slots, like upstream's default.
    fn default() -> Self {
        Self::new(128)
    }
}

impl<K: ChtKey, V: Copy + Default> ClosedHashTable<K, V> {
    /// An empty table with at least `asize` slots.
    pub fn new(asize: usize) -> Self {
        let size = round_up2(asize);
        Self { size, mask: size - 1, used: 0, hash: vec![K::invalid(); size], cont: vec![V::default(); size] }
    }

    /// Number of slots (`Size`).
    pub fn size(&self) -> usize {
        self.size
    }

    /// Number of used slots (`UsedElements`).
    pub fn len(&self) -> usize {
        self.used
    }

    /// Is the table empty?
    pub fn is_empty(&self) -> bool {
        self.used == 0
    }

    /// Is slot `pos` used? (`UsedPos`)
    pub fn used_pos(&self, pos: usize) -> bool {
        self.hash[pos] != K::invalid()
    }

    /// The slot of `key`, if present (`Position`).
    pub fn position(&self, key: &K) -> Option<usize> {
        let mut i = key.hash_value(self.mask);
        loop {
            if self.hash[i] == *key {
                return Some(i);
            }
            if self.hash[i] == K::invalid() {
                return None;
            }
            i = (i + 1) & self.mask;
        }
    }

    fn double_size(&mut self) {
        let mut tmp = Self::new(2 * self.size);
        for (k, v) in self.iter() {
            *tmp.entry(k) = v;
        }
        *self = tmp;
    }

    /// The slot of `key`, creating it if absent; `true` if created
    /// (`PositionCreate`).
    pub fn position_create(&mut self, key: K) -> (usize, bool) {
        if self.used * 2 > self.size {
            self.double_size();
        }
        let mut i = key.hash_value(self.mask);
        loop {
            if self.hash[i] == K::invalid() {
                self.hash[i] = key;
                self.used += 1;
                return (i, true);
            }
            if self.hash[i] == key {
                return (i, false);
            }
            i = (i + 1) & self.mask;
        }
    }

    /// Inserts or overwrites (`Set`).
    pub fn set(&mut self, key: K, value: V) {
        let (pos, _) = self.position_create(key);
        self.cont[pos] = value;
    }

    /// The value of `key` (`GetIfUsed`).
    pub fn get(&self, key: &K) -> Option<V> {
        self.position(key).map(|pos| self.cont[pos])
    }

    /// Is `key` present? (`Used`)
    pub fn contains(&self, key: &K) -> bool {
        self.position(key).is_some()
    }

    /// The value of `key`, inserted as `V::default()` if absent
    /// (`operator[]`).
    pub fn entry(&mut self, key: K) -> &mut V {
        let (pos, _) = self.position_create(key);
        &mut self.cont[pos]
    }

    /// Clears and resizes to at least `asize` slots (`SetSize`).
    pub fn set_size(&mut self, asize: usize) {
        *self = Self::new(asize);
    }

    /// Removes `key`, re-inserting the rest of its probe chain (`Delete`).
    pub fn remove(&mut self, key: &K) {
        let Some(mut pos) = self.position(key) else { return };
        self.hash[pos] = K::invalid();
        self.used -= 1;
        loop {
            let mut nextpos = pos + 1;
            if nextpos == self.size {
                nextpos = 0;
            }
            if self.hash[nextpos] == K::invalid() {
                break;
            }
            let k = self.hash[nextpos];
            let v = self.cont[nextpos];
            self.hash[nextpos] = K::invalid();
            self.used -= 1;
            self.set(k, v);
            pos = nextpos;
        }
    }

    /// Empties a table whose used slots are all listed in `slots` and gives
    /// it at least `asize` slots, reusing its memory: the same as
    /// [`new(asize)`](Self::new) without touching every slot. `slots` is
    /// ignored when the table grew since (all slots are cleared then).
    pub fn reset(&mut self, slots: &[usize], grown: bool, asize: usize) {
        if grown {
            self.hash.fill(K::invalid());
        } else {
            for &pos in slots {
                self.hash[pos] = K::invalid();
            }
        }
        let size = round_up2(asize);
        if self.hash.len() < size {
            self.hash.resize(size, K::invalid());
            self.cont.resize(size, V::default());
        }
        self.size = size;
        self.mask = size - 1;
        self.used = 0;
    }

    /// Removes all keys, keeping the size (`DeleteData`).
    pub fn clear(&mut self) {
        self.hash.fill(K::invalid());
        self.used = 0;
    }

    /// The entries in slot order, the order upstream iterates in.
    pub fn iter(&self) -> impl Iterator<Item = (K, V)> + '_ {
        (0..self.size).filter(|&i| self.used_pos(i)).map(|i| (self.hash[i], self.cont[i]))
    }

    /// The key in slot `pos` (`GetData`'s key).
    pub fn key_at(&self, pos: usize) -> K {
        self.hash[pos]
    }

    /// The value in slot `pos` (`GetData`).
    pub fn value_at(&self, pos: usize) -> V {
        self.cont[pos]
    }

    /// Overwrites the value in slot `pos` (`SetData(pos, cont)`).
    pub fn set_value_at(&mut self, pos: usize, value: V) {
        self.cont[pos] = value;
    }

    /// The raw state as `DoArchive` stores it: keys and values per slot,
    /// `size`, `mask` and `used`.
    pub(crate) fn raw(&self) -> (&[K], &[V], usize, usize, usize) {
        (&self.hash, &self.cont, self.size, self.mask, self.used)
    }

    /// A table from its raw state (the inverse of [`raw`](Self::raw)); the
    /// values of unused slots are dropped. `None` unless the state is
    /// consistent: a power-of-two size with matching mask and arrays, `used`
    /// the number of used slots, and a free slot left (lookups stop there).
    pub(crate) fn from_raw(hash: Vec<K>, cont: Vec<V>, size: usize, mask: usize, used: usize) -> Option<Self> {
        let count = hash.iter().filter(|k| **k != K::invalid()).count();
        let consistent = size.is_power_of_two()
            && mask == size - 1
            && hash.len() == size
            && cont.len() == size
            && used == count
            && count < size;
        if !consistent {
            return None;
        }
        let cont = hash.iter().zip(cont).map(|(k, v)| if *k == K::invalid() { V::default() } else { v }).collect();
        Some(Self { size, mask, used, hash, cont })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grows_and_keeps_entries() {
        let mut t = ClosedHashTable::<i32, i32>::new(3);
        assert_eq!(t.size(), 4);
        for k in 0..100 {
            t.set(k * 7, k);
        }
        assert_eq!(t.len(), 100);
        assert!(t.size() >= 200);
        for k in 0..100 {
            assert_eq!(t.get(&(k * 7)), Some(k));
        }
        assert_eq!(t.get(&1), None);
        t.remove(&14);
        assert_eq!(t.get(&14), None);
        assert_eq!(t.len(), 99);
        for k in (0..100).filter(|&k| k != 2) {
            assert_eq!(t.get(&(k * 7)), Some(k));
        }
    }

    #[test]
    fn iterates_in_slot_order() {
        let mut t = ClosedHashTable::<i32, i32>::new(8);
        for k in [5, 3, 13] {
            t.set(k, k);
        }
        // 13 collides with 5 and goes to the next free slot, 6
        let keys: Vec<i32> = t.iter().map(|(k, _)| k).collect();
        assert_eq!(keys, vec![3, 5, 13]);
    }
}
