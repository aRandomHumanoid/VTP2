# Contact and solver benchmark

Sizes the VTP2 compute budget on this workstation (see the VTP2 design document, Compute budget).

`bench_contact.py` builds deposited-thread geometries (a stationary coil column, two single lines, a 5 × 5 mm patch and a 10 mm cube), stacks them so crossing threads rest on each other at least 0.501 mm apart, and times one Newton iteration's contact work with IPC Toolkit, plus a sparse factorization of the step matrix. Thread radius is 0.25 mm, vertices are 0.05 mm apart, and the barrier range is 5 µm.

`results.jsonl` holds one JSON line per case, measured 2026-12-10/11 on an AMD Ryzen 7 9700X (8 cores, 16 threads) with 32 GB DDR5 at 4800 MT/s, under Windows 11, Python 3.13.5, IPC Toolkit (ipctk) 1.6.1, NumPy 2.5.5 and SciPy 1.18.1.

Run it:

```
python -m venv benchvenv
benchvenv/Scripts/python -m pip install numpy scipy ipctk
benchvenv/Scripts/python bench_contact.py small     # coil column and single lines
benchvenv/Scripts/python bench_contact.py block     # 5 mm patch and 10 mm cube
benchvenv/Scripts/python bench_contact.py scaling   # cube at 1, 2, 4, 8, 16 threads
```

Notes:

- `iter_total_ms` = one CCD pass, two line-search energy evaluations, barrier gradient and PSD-projected Hessian, SuperLU factorization (one thread) and solve. Rod and thermal assembly are not included.
- `iter_total_ms` rebuilds the candidate search three times. IPC codes build it once per iteration from the step's swept boxes and reuse it for the line search, so the design document uses `iter_total_ms - 2 * broad_dcd_ms`: 11–12 ms for the single lines, 16 ms for the coil column, 23 ms for the patch, and 68 or 82 ms for the cube.
- Peak memory for the cube with 10,000 moving vertices, measured separately with GetProcessMemoryInfo: 187 MB working set, 1,378 MB committed.
- The `block` and `scaling` runs skip Tight Inclusion CCD, which took seconds per pass with a 0.5 mm minimum separation; they time additive CCD only.
- IPC Toolkit's `compute_minimum_distance` returns a squared distance; the script takes its square root.
