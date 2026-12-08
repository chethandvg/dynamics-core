# Dynamics core: Python bindings

Python bindings for [dynamics-core](https://github.com/chethandvg/dynamics-core), built from the Rust core with PyO3 and maturin. Function names and results are identical to the Rust crate; the shared golden vectors check it in CI.

```bash
pip install dynamics-core
```

Wheels are published for Linux (x86-64 and arm64, glibc 2.17 or later), macOS (Intel and Apple silicon) and Windows (x86-64), for CPython 3.10 or later. On any other platform or interpreter (PyPy, free-threaded CPython) pip builds the source package, which needs a Rust toolchain; those builds are not tested.
