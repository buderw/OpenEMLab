# Optional CUDA sparse solves

Install the optional stack in the project environment with
`python -m pip install -r requirements-cuda.txt`. CPU runs need no GPU packages.

## 3D cutouts and hybrid via windows

Set `backend` in a cutout specification, in a [bus](BUS.md) or channel cutout
section, or inside a hybrid section's `window` object. CPU remains the default.

| Value | Behavior |
| --- | --- |
| `cpu` | SciPy SuperLU |
| `cuda` | Require NVIDIA cuDSS through nvmath-python and CuPy |
| `auto` | Try CUDA, then retry on CPU and keep using CPU for the sweep if a solve fails |

Use one frequency worker and `factorization` set to `auto` or `recycled`.
The GPU shares a symbolic plan across frequencies with identical sparsity.
Each direct solve factors the complex matrix once for all port excitations.
Planning checks free device memory against the factorization estimate with
a 256 MiB reserve. This estimate cannot guarantee that allocations succeed.
The host checks residuals on every drive, reciprocity and sampled passivity
before accepting the GPU solution. Mesh generation, matrix assembly, adaptive
sampling and postprocessing stay on CPU.

Inspect `acceleration` in the cutout summary or section details. It records
zero-based frequency indices for CPU and GPU direct solves, symbolic plan
count, estimated peak solver bytes and fallback messages. Interpolated and
recycled samples do not count as direct solves. Auto chooses by availability
and numerical checks. Small matrices can finish faster on CPU.

Run `python -m benchmarks.cuda_cutout` for a synthetic 12-port via comparison.
It checks every complex entry, prints initial and repeated wall times, then
compares warm medians. Timing includes mesh construction through S extraction
and excludes file export. Run `python -m pytest tests/test_bus.py tests/test_linear.py -q`
with EMLAB_TEST_CUDA set to 1 to include device comparisons.

## Planar and periodic solvers

The [parallel-plate network](PLANARWAVE.md) and [periodic wave cell](WAVECELL.md) accept `"backend":"cuda"`. The default is `"cpu"`. Use a compatible NVIDIA driver and install the optional dependencies with `python -m pip install -r requirements-cuda.txt`.

Mesh generation, sparse assembly and postprocessing remain on the host. Each frequency sends a complex sparse matrix to the device. The [CuPy sparse solver](https://docs.cupy.dev/en/stable/reference/generated/cupyx.scipy.sparse.linalg.spsolve.html) handles each drive separately. The host checks the residual of each solution. A missing runtime, bad result or allocation error stops the study. Use CPU for small cases if setup and transfer overhead dominate.

To repeat the hardware regression, set EMLAB_TEST_CUDA to 1 and run `python -m pytest tests/test_linear.py -q`. The checks cover two sample frequencies for each solver. This is a numerical comparison. Speed and memory use depend on the device and matrix structure.
