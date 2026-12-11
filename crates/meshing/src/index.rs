//! Index spaces of the meshers (`meshtype.hpp`): front points, points of the
//! local environment, rule points. All are stored 0-based; `RulePointIndex`
//! is 1-based in rule files (use `from_nr1`).

netgen_mesh::typed_index!(
    /// A point of the 3D advancing front (`Front3PointIndex`, base 0).
    Front3PointIndex
);
netgen_mesh::typed_index!(
    /// A point of the 2D advancing front (`Front2PointIndex`, base 0).
    Front2PointIndex
);
netgen_mesh::typed_index!(
    /// A point of the local environment handed to the rules
    /// (`LocalPointIndex`, base 0).
    LocalPointIndex
);
netgen_mesh::typed_index!(
    /// A point of a meshing rule (`RulePointIndex`, 1-based in rule files).
    RulePointIndex
);
