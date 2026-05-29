# Conservation Spectral — x86-64 Assembly Implementation

Bare-metal AVX2-optimized spectral graph analysis for conservation analysis.

## Routines

| File | Function | Description |
|------|----------|-------------|
| `laplacian_kernel.asm` | `build_laplacian` | Builds graph Laplacian L = D - W from adjacency matrix |
| `power_iteration.asm` | `power_iteration` | Vectorized power iteration for dominant eigenvalue |
| `conservation_ratio.asm` | `conservation_ratio` | Rayleigh quotient v^T L v / v^T v |
| `spectral_gap.asm` | `spectral_gap` | Largest gap between consecutive eigenvalues |

## Optimization

- **AVX2 ymm registers** for 4-double parallelism (vmovupd/vmulpd/vaddpd)
- **FMA3** (vfmadd231pd) for fused multiply-add where applicable
- **Horizontal reduction** via vextractf128 + addpd + vunpckhpd
- **32-byte alignment** for all allocated buffers
- **Scalar fallback** for remainder elements when n is not a multiple of 4

## Build

```bash
make
./test_conservation
```

## Clean

```bash
make clean
```

## The Deeper Insight

Assembly forces you to think about DATA FLOW — what data is where, when it moves, how it transforms. This IS the conservation question: what is preserved as data flows through transformations?

At the transistor level, every instruction counts. No compiler to optimize for you. You ARE the optimizer.

Part of the [SuperInstance OpenConstruct](https://github.com/SuperInstance/OpenConstruct) ecosystem.
