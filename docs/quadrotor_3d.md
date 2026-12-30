# Quadrotor 3D INSAT / PINSAT + HOP Example

Standalone (no Drake/SBPL/MuJoCo/AL/DDP required) 3D quadrotor implementation built on **Minimum-Snap (degree 7, $C^3$-continuous)**, pure-Eigen **HOP time allocation**, and both single-threaded **INSAT** and multithreaded **PINSAT**.

## Key Files
- `examples/insat/quadrotor_3d/run_insat_nav_3d.cpp`: 3D/5D/6D quadrotor scenarios, CLI runner (`INSAT` / `PINSAT`), and flatness/clearance verification.
- `include/planners/insat/opt/MinSnapPath.hpp`: Closed-form degree-7 ($C^3$-continuous) Minimum-Snap QP solver (`Eigen::LDLT`), `MotionLimits`, `FlightTiming`, obstacle backoff, and paper-style prefix warm-start (`sampleWithPrefixWarmStart`).
- `include/planners/insat/opt/HopTimeAllocator.hpp`: Pure-Eigen HOP horizon selector (cached `Matrix4d` propagator table, tangent cruise prior, velocity-coupled error propagation $e_0(t) = x_0 - A^{-t} x_f$).
- `include/planners/insat/opt/QuadrotorFlatness.hpp`: ZYX differential flatness mapping with arbitrary `yaw` and `yaw_rate`.
- `include/planners/insat/InsatPlanner.hpp` / `src/planners/insat/InsatPlanner.cpp`: Lookahead $S \to C \to G$ search, OPEN-list competition, ancestor shortcutting (`shortcut_ancestors`), and thread-safe `evaluatePinsatBranch()`.
- `include/planners/insat/PinsatPlanner.hpp` / `src/planners/insat/PinsatPlanner.cpp`: Multithreaded parallel edge expansion using prefix warm-start `(prefix_times, prefix_velocities)`.
- `scripts/viz_quadrotor_3d.py`: 3D trajectory and control plotting script.

## Build (Standalone, Eigen3 + pthread only)
```bash
cmake -S . -B build-2d -DINSAT_2D_ONLY=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-2d --target run_insat_nav_3d run_insat_nav_2d -j4
```

## Scenarios & Flags

### Scenarios (pick one)
- (default) — 3D wall avoidance
- `--timed` / `--flatness` / `--attitude` / `--yaw` — Timed flatness, attitude, and yaw modes
- `--window` — Single narrow window (requires tilted traversal)
- `--windows` — Multiple aligned windows
- `--course` — Multi-window misaligned course (requires attitude changes)
- `--oblique` — Rotated wall / oblique window (`yaw_w = 30 deg`)
- `--cluttered` — Cluttered 3D corridor with boxes + narrow window

### Planner & Time Allocation Flags
- `--pinsat --threads N` — Use multithreaded **PINSAT** (`N` worker threads, default `4`); omit for single-threaded **INSAT**
- `--hop-time` — Use pure-Eigen **HOP** time allocation (replaces the `dist / (cruise ? 50 : 25)` baseline heuristic)
- `--gamma <w>` — Positive time penalty weight in `J = snap_integral + gamma * T`

> `--min-snap` is the only backend (kept as a harmless compatibility flag).

## Run Examples
```bash
# Single-threaded INSAT (Baseline vs HOP)
./build-2d/run_insat_nav_3d --course --gamma 100
./build-2d/run_insat_nav_3d --course --gamma 100 --hop-time

# Multithreaded PINSAT (8 threads) + Baseline vs HOP (recommended)
./build-2d/run_insat_nav_3d --course --gamma 100 --pinsat --threads 8
./build-2d/run_insat_nav_3d --window --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --oblique --gamma 1000 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --course --gamma 10 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --course --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --cluttered --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --cluttered --gamma 1000 --pinsat --threads 8 --hop-time
```

## Visualization
The script runs `run_insat_nav_3d` internally, parses the CSV trajectory from `stdout`, and saves an offline PNG plot (`--pinsat` currently prints only a summary line without CSV, so use visualization with single-threaded `INSAT` flags).

Arguments:
- `--binary <path>`: Path to `run_insat_nav_3d` executable (default `./build-2d/run_insat_nav_3d`)
- `-o / --output <path>`: Output PNG path (default `insat_quadrotor.png`)
- `-- <mode_args>`: Flags passed directly to `run_insat_nav_3d`

```bash
python3 -s scripts/viz_quadrotor_3d.py -o build-2d/plots/cluttered_min_snap.png -- --cluttered
python3 -s scripts/viz_quadrotor_3d.py -o build-2d/plots/course_hop.png -- --course --gamma 100 --hop-time
```
(Use `-s` if user-site matplotlib conflicts with system `Axes3D`.)
