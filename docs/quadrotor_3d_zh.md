# 四旋翼 3D INSAT / PINSAT + HOP 示例

独立可运行（无需 Drake / SBPL / MuJoCo / AL / DDP）的 3D 四旋翼规划实现，统一基于 **Minimum-Snap（7 次多项式，$C^3$ 连续）**、纯 Eigen **HOP 时间分配**，并同时支持单线程 **INSAT** 与多线程 **PINSAT**。

## 核心文件说明
- `examples/insat/quadrotor_3d/run_insat_nav_3d.cpp`：3D/5D/6D 四旋翼场景定义、命令行入口（`INSAT` / `PINSAT`），以及微分平坦与穿窗净空校验。
- `include/planners/insat/opt/MinSnapPath.hpp`：基于 `Eigen::LDLT` 的闭式 7 次多项式（$C^3$ 连续）Minimum-Snap QP 求解器，包含 `MotionLimits`、`FlightTiming`、障碍回退和论文风格前缀热启动（`sampleWithPrefixWarmStart`）。
- `include/planners/insat/opt/HopTimeAllocator.hpp`：纯 Eigen HOP 时长选择器（缓存 `Matrix4d` 传播表、切线巡航速度先验、速度耦合误差传播 $e_0(t) = x_0 - A^{-t} x_f$）。
- `include/planners/insat/opt/QuadrotorFlatness.hpp`：ZYX 微分平坦映射（支持任意 `yaw` 与 `yaw_rate`）。
- `include/planners/insat/InsatPlanner.hpp` / `src/planners/insat/InsatPlanner.cpp`：$S \to C \to G$ 前瞻搜索、OPEN 队列竞争、祖先快捷化（`shortcut_ancestors`），以及线程安全的 `evaluatePinsatBranch()`。
- `include/planners/insat/PinsatPlanner.hpp` / `src/planners/insat/PinsatPlanner.cpp`：多线程并行边扩展，复用父节点前缀 `(prefix_times, prefix_velocities)` 做增量尾段优化。
- `scripts/viz_quadrotor_3d.py`：3D 轨迹与控制量可视化脚本。

## 编译（纯 Eigen3 + pthread）
```bash
cmake -S . -B build-2d -DINSAT_2D_ONLY=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build-2d --target run_insat_nav_3d run_insat_nav_2d -j4
```

## 场景与参数

### 场景（任选其一）
- （不加参数）— 3D 避墙
- `--timed` / `--flatness` / `--attitude` / `--yaw` — 定时、微分平坦、姿态、偏航测试模式
- `--window` — 单个窄窗（必须倾斜穿越）
- `--windows` — 多个对齐窗口
- `--course` — 多个错位窗口（需要姿态变化）
- `--oblique` — 旋转墙面 / 斜窗（`yaw_w = 30 deg`）
- `--cluttered` — 多障碍物 3D 走廊 + 窄窗

### 规划器与时间分配参数
- `--pinsat --threads N` — 使用多线程 **PINSAT**（`N` 个工作线程，默认 `4`）；不加则使用单线程 **INSAT**
- `--hop-time` — 使用纯 Eigen **HOP** 时间分配（替代 `dist / (cruise ? 50 : 25)` 启发式初值）
- `--gamma <w>` — 目标函数 $J = \text{snap\_integral} + \gamma \cdot T$ 中的时间惩罚权重（正数）

> 当前仓库已统一使用 `MinSnapPath` 后端（`--min-snap` 仅作为兼容参数保留，加不加效果一致）。

## 运行示例
```bash
# 单线程 INSAT（Baseline vs HOP）
./build-2d/run_insat_nav_3d --course --gamma 100
./build-2d/run_insat_nav_3d --course --gamma 100 --hop-time

# 多线程 PINSAT（8 线程）Baseline vs HOP（推荐）
./build-2d/run_insat_nav_3d --course --gamma 100 --pinsat --threads 8
./build-2d/run_insat_nav_3d --window --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --oblique --gamma 1000 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --course --gamma 10 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --course --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --cluttered --gamma 100 --pinsat --threads 8 --hop-time
./build-2d/run_insat_nav_3d --cluttered --gamma 1000 --pinsat --threads 8 --hop-time
```

## 3D 交互式网页查看器（零依赖 WebGL2，推荐）
借鉴 `navflow` 的 `serve_flight_review.py`，仅用 Python 标准库 `ThreadingHTTPServer` + 内联 WebGL2，打开浏览器即可 **3D 旋转/缩放/平移、拖动时间轴看四旋翼实时姿态（roll/pitch/yaw）穿窗动画、同屏对比 `BASE` vs `HOP`**：

```bash
python3 scripts/serve_quadrotor_3d.py --port 8100 -- --course --gamma 100
# 然后在浏览器打开 http://127.0.0.1:8100
```

## 3D 静态图片可视化（PNG）
脚本会自动运行 `run_insat_nav_3d`，读取其标准输出中的 CSV 轨迹数据，并保存为离线 PNG 图片（`--pinsat` 模式目前仅输出统计摘要，不输出 CSV，请用于不加 `--pinsat` 的 `INSAT` 模式）。

参数说明：
- `--binary <path>`：可执行文件路径（默认 `./build-2d/run_insat_nav_3d`）
- `-o / --output <path>`：输出 PNG 图片路径（默认 `insat_quadrotor.png`）
- `-- <mode_args>`：透传给 `run_insat_nav_3d` 的运行参数

```bash
python3 -s scripts/viz_quadrotor_3d.py -o build-2d/plots/cluttered_min_snap.png -- --cluttered
python3 -s scripts/viz_quadrotor_3d.py -o build-2d/plots/course_hop.png -- --course --gamma 100 --hop-time
```
（若用户目录的 matplotlib 与系统 `Axes3D` 冲突，请保留 `-s` 参数。）
