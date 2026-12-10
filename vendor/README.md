# Vendored crates

## libm

`libm` 0.2.16, copied from the Rust toolchain's
`library/compiler-builtins/libm` (rustc 1.98.1). This is the code std calls
for `sin`, `exp`, `pow` and the rest on `wasm32-unknown-unknown`. With the
`portable-math` feature, `netgen_gprim::math::libm` calls it on every target,
so native and browser builds give the same bits. MIT licensed (`LICENSE.txt`).

Change against upstream: `Cargo.toml` drops the dev-dependencies and benches,
so the crate builds offline.
