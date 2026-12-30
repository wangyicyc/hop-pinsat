# hop-pinsat

Standalone 3D quadrotor kinodynamic planner combining **INSAT / PINSAT** (`w-ePA*SE` edge-parallel search), closed-form degree-7 $C^3$-continuous **Minimum-Jerk** QP (`Eigen::LDLT`), and a pure-Eigen **HOP time allocator** — with no Drake, SBPL, or MuJoCo required.

Forked from [parallel_search / PINSAT](https://github.com/shohinm/parallel_search) (based on [INSAT, RA-L 2021](https://arxiv.org/abs/2101.12548), [ePA*SE, SoCS 2022](https://arxiv.org/abs/2203.01369), and [PINSAT, 2024](https://arxiv.org/abs/2401.08948)).

## Directory Layout

```text
hop-pinsat/
├── configs/
│   └── scenes/                 # 3D .yaml scenes (OBB boxes, cylinders, rotated windows)
├── include/
│   ├── common/                 # Core search/state/edge types
│   └── planners/insat/opt/     # HopTimeAllocator.hpp, MinSnapPath.hpp, QuadrotorFlatness.hpp
│                               # Optional: IpoptMinSnap.hpp, NloptMinSnap.hpp
├── src/
│   ├── common/                 # State/Edge/InsatEdge implementations
│   ├── planners/               # INSAT & PINSAT planners
│   └── quadrotor_3d/
│       └── main.cpp            # Standalone 3D quadrotor CLI & collision checking
├── scripts/
│   ├── validation/
│   │   └── benchmark.sh        # Run BASE vs HOP across all 8 complex scenes
│   └── visualization/
│       ├── serve_quadrotor_3d.py  # Zero-dependency WebGL2 3D viewer + Scene Designer
│       └── browse.sh           # One-line launcher for http://127.0.0.1:8100
├── docs/                       # Detailed bilingual notes (preserved)
├── outputs/                    # Runtime cache (gitignored, viewer_cache/)
└── examples/                   # Unmodified upstream examples
```

## Build

Only `Eigen3`, `yaml-cpp`, and `pthread` are required (`CMake` auto-enables `HAVE_IPOPT` / `HAVE_NLOPT` if installed):

```bash
cmake -S . -B build -DINSAT_2D_ONLY=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --target run_insat_nav_3d -j4
```

## Quick Start

**Interactive 3D viewer + Scene Designer + Benchmark histograms:**

```bash
./scripts/visualization/browse.sh
# opens http://127.0.0.1:8100 (caches runs under outputs/viewer_cache/)
```

**Run the 8-scene controlled benchmark (`BASE` vs `HOP`, 8-thread PINSAT, `gamma = 100`):**

```bash
./scripts/validation/benchmark.sh
```

**Single-scene CLI:**

```bash
# BASE (INSAT 2021 Eq. 3/10: outer gradient descent on T_i + inner closed-form LDLT QP)
./build/run_insat_nav_3d --config configs/scenes/custom_maze.yaml --pinsat --threads 8 --gamma 100

# HOP (pure-Eigen HOP time allocator + closed-form LDLT QP + prefix warm-start)
./build/run_insat_nav_3d --config configs/scenes/custom_maze.yaml --pinsat --threads 8 --gamma 100 --hop-time
```

## Controlled Comparison (`BASE` vs `HOP`)

Both methods share the exact same 8-thread PINSAT search, collision checker, degree-7 $C^3$ polynomial representation, prefix warm-start, inner closed-form `Eigen::LDLT` QP, and **INSAT 2021 Eq. (3)/(10) objective**:

$$J = \int_0^T \|\dddot{x}(t)\|^2\,dt + \gamma \sum_{k=0}^{m-1} T_k$$

The only difference is **how segment durations $T_k$ are chosen and repaired**:
- **`BASE` (INSAT 2021 Eq. 10)**: Heuristic `dist / (25 | 50)` initial guess + uniform `stretch` to feasibility, followed by outer forward-difference gradient descent on $T_k$ (`optimizeDurationsGradientDescent()` in `include/planners/insat/opt/MinSnapPath.hpp`).
- **`HOP`**: Pure-Eigen linear-quadratic horizon selector (`HopTimeAllocator.hpp`, `order = 3`, cached `SegmentCurve`) with per-segment `min_h` re-selection on limit violations and closed-form global horizon refinement $\alpha^* = (5 \cdot \text{jerk} / (\gamma T))^{1/6}$.

## Latest Benchmark (`PINSAT 8 threads`, `gamma = 100`)

| Scene | `BASE` (ms) | `HOP` (ms) | Speedup | `BASE J` → `HOP J` | `BASE T` → `HOP T` | Initial `scale` (BASE vs HOP) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `custom_maze` | 29.7 | **17.2** | **1.7×** | 1821.1 → **1595.5** (-12.4%) | 16.88s → **15.04s** | 5.61 vs **1.14** |
| `scene_slalom` | 495.7 | **285.8** | **1.7×** | 3842.4 → **3640.3** (-5.3%) | 37.54s → **34.99s** | 12.92 vs **1.22** |
| `scene_double_wall` | 366.7 | **79.2** | **4.6×** | 2717.7 → **2103.7** (-22.6%) | 26.75s → **19.86s** | 12.72 vs **1.06** |
| `scene_forest` | **12.9** | 14.2 | 0.9× | **1428.8** → 1503.9 (+5.3%) | **13.20s** → 14.26s | 4.61 vs **1.30** |
| `scene_windows_cylinders` | 388.4 | **221.3** | **1.8×** | 3215.4 → **2450.1** (-23.8%) | 31.62s → **23.27s** | 12.82 vs **1.03** |
| `scene_gauntlet` | 587.3 | **148.7** | **3.9×** | 2566.3 → **2286.8** (-10.9%) | 22.51s → **21.75s** | 16.93 vs **1.06** |
| `scene_canyon` | **137.6** | 182.4 | 0.8× | **2056.7** → 2089.3 (+1.6%) | **19.33s** → 19.76s | 5.05 vs **1.24** |
| `scene_urban` | 495.2 | **255.8** | **1.9×** | 3137.4 → **2747.0** (-12.4%) | 30.68s → **25.12s** | 10.23 vs **1.60** |

Total runtime across all 8 scenes: **2,513.5 ms (`BASE`) vs 1,204.6 ms (`HOP`, 2.1× faster)**. `HOP` wins 6/8 on Runtime, $J$, and $T$; `BASE` slightly outperforms on the simpler `scene_forest` and `scene_canyon` scenes.

## Notes for Review

- Upstream `examples/` files remain unmodified.
- Optional `IpoptMinSnap.hpp` and `NloptMinSnap.hpp` headers are kept in `include/planners/insat/opt/` for reference, though the main `run_insat_nav_3d` CLI only uses pure-Eigen `MinSnapPath` (`BASE` gradient descent vs `HOP`).
