# cpp2rust experiment

See [../../docs/cpp2rust-evaluation.md](../../docs/cpp2rust-evaluation.md) for findings.

- `gprim_extract.cpp`: self-contained extract of netgen gprim code plus a benchmark
- `generated/`: unedited cpp2rust output (refcount = safe, unsafe = raw pointers)
- `cpp2rust-sqrt-rule.patch`: rule added to cpp2rust `09d7859` so `std::sqrt` translates

Reproduce (paths assume a cpp2rust checkout built in `$CPP2RUST/build`, with the patch applied):

```bash
$CPP2RUST/build/cpp2rust/cpp2rust --file=gprim_extract.cpp -o=out.rs --model=unsafe
```
