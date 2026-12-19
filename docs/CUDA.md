# Optional CUDA sparse solves

The [parallel-plate network](PLANARWAVE.md) and [periodic wave cell](WAVECELL.md) accept `"backend":"cuda"`. The default is `"cpu"`. Use a compatible NVIDIA driver and install the optional dependencies with `python -m pip install -r requirements-cuda.txt`.

Mesh generation, sparse assembly and postprocessing remain on the host. Each frequency sends a complex sparse matrix to the device. The [CuPy sparse solver](https://docs.cupy.dev/en/stable/reference/generated/cupyx.scipy.sparse.linalg.spsolve.html) handles each drive separately. The host checks the residual of each solution. A missing runtime, bad result or allocation error stops the study. Use CPU for small cases if setup and transfer overhead dominate.

To repeat the hardware regression, set EMLAB_TEST_CUDA to 1 and run `python -m pytest tests/test_linear.py -q`. The checks cover two sample frequencies for each solver. This is a numerical comparison. Speed and memory use depend on the device and matrix structure.
