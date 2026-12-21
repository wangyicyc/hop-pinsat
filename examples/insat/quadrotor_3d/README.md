# Quadrotor 3D INSAT Example

Standalone (no Drake/SBPL/MuJoCo required) single-threaded INSAT quadrotor implementation matching the structure of `examples/insat/robot_nav_2d/`.

## Key Files
- `examples/insat/quadrotor_3d/run_insat_nav_3d.cpp`: 3D/5D/6D quadrotor planning scenarios and flatness/clearance verification.
- `examples/insat/opt/Quintic3d.cpp`: Minimal 3D quintic trajectory check.
- `include/planners/insat/opt/QuinticPath.hpp`: Degree-5 minimum-jerk solver with Bezier time scaling, multi-waypoint attitude constraints, endpoint velocities, and log-duration refinement.
- `include/planners/insat/opt/MinSnapPath.hpp`: Closed-form degree-7 ($C^3$-continuous) Minimum-Snap QP solver using `Eigen::LDLT`.
- `include/planners/insat/opt/QuadrotorFlatness.hpp`: ZYX differential flatness mapping with arbitrary `yaw` and `yaw_rate`.
- `include/planners/insat/InsatPlanner.hpp` / `src/planners/insat/InsatPlanner.cpp`: Lookahead $S \to C \to G$ search, OPEN-list competition, ancestor shortcutting (`shortcut_ancestors`), and prefix repair (`repair_prefix`).
- `scripts/viz_quadrotor_3d.py`: 3D trajectory and control plotting script.

## Build
```bash
cmake -S . -B build-2d -DINSAT_2D_ONLY=ON
cmake --build build-2d -j4
```

## Run Examples
```bash
# Default wall traversal, flatness, attitude, and yaw modes
./build-2d/run_insat_nav_3d
./build-2d/run_insat_nav_3d --timed
./build-2d/run_insat_nav_3d --flatness
./build-2d/run_insat_nav_3d --attitude
./build-2d/run_insat_nav_3d --yaw

# Narrow window scenarios (Quintic or Minimum-Snap C^3)
./build-2d/run_insat_nav_3d --window
./build-2d/run_insat_nav_3d --window --min-snap
./build-2d/run_insat_nav_3d --windows
./build-2d/run_insat_nav_3d --windows --repair
./build-2d/run_insat_nav_3d --windows --gamma 10 --optimize-times
./build-2d/run_insat_nav_3d --course
./build-2d/run_insat_nav_3d --course --gamma 10 --optimize-times
./build-2d/run_insat_nav_3d --oblique
./build-2d/run_insat_nav_3d --oblique --min-snap

# Multi-obstacle 3D cluttered corridor + narrow window
./build-2d/run_insat_nav_3d --cluttered
./build-2d/run_insat_nav_3d --cluttered --min-snap
./build-2d/run_insat_nav_3d --cluttered --min-snap --gamma 100 --optimize-times
```

## Visualization
```bash
python3 -s scripts/viz_quadrotor_3d.py -o build-2d/plots/cluttered_min_snap.png -- --cluttered --min-snap
```
(Use `-s` if user-site matplotlib conflicts with system `Axes3D`.)
