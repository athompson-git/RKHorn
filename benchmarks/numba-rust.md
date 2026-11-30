# Comparison with the earlier Rust prototype

This comparison uses the original Rust subprocess and benchmark driver, not
an in-process Rust extension. The Python reference is the BNB model from
GitHub main `593a0c71d2c4438620b73a92767fb0a739405e2d`, with this branch's
default Python path. Only README changes separate that base from
`707f93dec4a72ef7ef038787e04a08d685fd3bda`, the original benchmark pin.

The workload is 500 and 5,000 tracks each for π⁺, π⁻ and K⁺, four workers,
ten interleaved warm repeats, identical seeds, and the same disc-averaged
weighted flux and binning. The full timing includes sampling, transport
and replay through the common Python projection and spectrum. This replay
comparison does not measure the native CLI or file output.

| Tracks/species | Species | Numba full, ms | Rust full, ms |
|---:|:---|---:|---:|
| 500 | π⁺ | 29.10 | 32.82 |
| 500 | π⁻ | 29.21 | 31.26 |
| 500 | K⁺ | 26.16 | 27.79 |
| 5,000 | π⁺ | 278.74 | 276.56 |
| 5,000 | π⁻ | 312.31 | 302.19 |
| 5,000 | K⁺ | 290.35 | 306.85 |

At 5,000 per species, the sum of the three workload medians was 0.881 s
for Numba and 0.886 s for Rust. The paired full-run medians put Numba between
2.8% faster and 1.5% slower across those three workloads. Both backends
matched Python's
termination statuses and step counts on all 16,500 tracks. Numba's
maximum normalized L1 spectrum difference was 1.60 × 10⁻¹⁵.
The Numba first call took 2.49 s with a clean disk cache and 0.24 s
with a populated cache, plus about 0.12–0.14 s for import.

Linux x86-64 on AMD EPYC 9V74, Python 3.12.14, NumPy 2.3.3,
SciPy 1.16.2, tqdm 4.70.1, Numba 0.68.1, llvmlite 0.50.0,
Numba TBB threading, Rust 1.100.0. The process was pinned to four
logical CPUs with OpenBLAS limited to one thread. These timings describe
this workload and host, not an across-platform performance guarantee.

To repeat from the original experiment at
`e202912122c3f4599050b50937e26d91b6c825b4`, build its Rust release binary
(`cargo build --release --locked`). Place that checkout's
`benchmark.py`, `benchmark_numba.py`, and `transport.py` together in a
clean directory so it cannot import the old Numba kernel. Point
`RKHORN_TRANSPORT` to the Rust binary and `PYTHONPATH` to this checkout:

```sh
PYTHONPATH=/path/to/github-rkhorn \
RKHORN_TRANSPORT=/path/to/rust/target/release/rkhorn-transport \
NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 \
python benchmark_numba.py --tracks 500 5000 --workers 4 --repeats 10
```

[Raw timings, paired ratios and numerical checks](numba-rust-results.json).
