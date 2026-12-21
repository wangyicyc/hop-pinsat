#!/usr/bin/env python3
"""Visualize 3D INSAT quadrotor trajectories, windows, and flatness controls."""

import argparse
import csv
import io
import math
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw_window(ax, center, yaw_rad=0.0, half_w=0.249, half_h=0.4, color="crimson"):
    cy, sy = math.cos(yaw_rad), math.sin(yaw_rad)
    tangent = np.array([-sy, cy, 0.0])
    up = np.array([0.0, 0.0, 1.0])
    c = np.asarray(center, dtype=float)
    corners = np.array([
        c - half_w * tangent - half_h * up,
        c + half_w * tangent - half_h * up,
        c + half_w * tangent + half_h * up,
        c - half_w * tangent + half_h * up,
        c - half_w * tangent - half_h * up,
    ])
    ax.plot(corners[:, 0], corners[:, 1], corners[:, 2], color=color, linewidth=2.0)


def draw_box(ax, lo, hi, color="slategray", alpha=0.22):
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    xs, ys, zs = np.array([x0, x1]), np.array([y0, y1]), np.array([z0, z1])
    Y, Z = np.meshgrid(ys, zs)
    ax.plot_surface(np.full_like(Y, x0), Y, Z, alpha=alpha, color=color)
    ax.plot_surface(np.full_like(Y, x1), Y, Z, alpha=alpha, color=color)
    X, Z2 = np.meshgrid(xs, zs)
    ax.plot_surface(X, np.full_like(X, y0), Z2, alpha=alpha, color=color)
    ax.plot_surface(X, np.full_like(X, y1), Z2, alpha=alpha, color=color)
    X2, Y2 = np.meshgrid(xs, ys)
    ax.plot_surface(X2, Y2, np.full_like(X2, z0), alpha=alpha, color=color)
    ax.plot_surface(X2, Y2, np.full_like(X2, z1), alpha=alpha + 0.08, color=color)


def draw_wall(ax, x_min=23.0, x_max=27.0, y_min=-10.0, y_max=30.0, z_max=12.0):
    ys = np.linspace(y_min, y_max, 2)
    zs = np.linspace(0.0, z_max, 2)
    Y, Z = np.meshgrid(ys, zs)
    for x in (x_min, x_max):
        ax.plot_surface(np.full_like(Y, x), Y, Z, alpha=0.25, color="slategray")
    xs = np.linspace(x_min, x_max, 2)
    X, Y2 = np.meshgrid(xs, ys)
    ax.plot_surface(X, Y2, np.full_like(X, z_max), alpha=0.35, color="slategray")


def load_rows(binary: str, mode_args: list[str]):
    proc = subprocess.run([binary, *mode_args], capture_output=True, text=True, check=True)
    if proc.stderr.strip():
        print(proc.stderr.strip())
    reader = csv.DictReader(io.StringIO(proc.stdout))
    rows = list(reader)
    if not rows:
        raise RuntimeError(f"No CSV rows produced by {binary} {' '.join(mode_args)}")
    data = {k: np.array([float(r[k]) for r in rows]) for k in reader.fieldnames}
    return data


def plot_trajectory(data: dict, mode_args: list[str], output_path: Path):
    has_time = "t" in data
    has_ctrl = "thrust" in data
    x, y, z = data["x"], data["y"], data["z"]
    mode_label = " ".join(mode_args) if mode_args else "default"

    if has_ctrl:
        fig = plt.figure(figsize=(14, 7))
        ax3d = fig.add_subplot(2, 3, (1, 4), projection="3d")
    else:
        fig = plt.figure(figsize=(8, 6))
        ax3d = fig.add_subplot(1, 1, 1, projection="3d")

    ax3d.plot(x, y, z, color="royalblue", linewidth=2.2, label="INSAT trajectory")
    ax3d.scatter([x[0]], [y[0]], [z[0]], color="green", s=50, label="Start")
    ax3d.scatter([x[-1]], [y[-1]], [z[-1]], color="orange", s=60, marker="*", label="Goal")

    if "--cluttered" in mode_args:
        draw_box(ax3d, (7.0, -5.0, 0.0), (12.5, 2.5, 15.0), color="steelblue", alpha=0.20)
        draw_box(ax3d, (18.0, 4.8, 0.0), (23.0, 15.0, 9.5), color="teal", alpha=0.20)
        draw_box(ax3d, (26.5, -5.0, 9.5), (29.5, 15.0, 17.5), color="darkslateblue", alpha=0.20)
        ys, zs = np.linspace(-5.0, 15.0, 2), np.linspace(0.0, 17.5, 2)
        Y, Z = np.meshgrid(ys, zs)
        ax3d.plot_surface(np.full_like(Y, 40.0), Y, Z, alpha=0.14, color="crimson")
        draw_window(ax3d, (40.0, 10.0, 7.0), color="crimson")
    elif "--window" in mode_args:
        draw_window(ax3d, (10.0, 0.0, 2.0))
    elif "--windows" in mode_args:
        draw_window(ax3d, (15.0, 0.0, 2.0))
        draw_window(ax3d, (30.0, 0.0, 2.0))
    elif "--course" in mode_args:
        draw_window(ax3d, (20.0, 0.0, 2.0))
        draw_window(ax3d, (40.0, 1.0, 4.0))
    elif "--oblique" in mode_args:
        draw_window(ax3d, (10.0, 0.0, 2.0), yaw_rad=math.radians(30.0))
    else:
        draw_wall(ax3d)

    ax3d.set_xlabel("x (m)")
    ax3d.set_ylabel("y (m)")
    ax3d.set_zlabel("z (m)")
    ax3d.set_title(f"3D Trajectory ({mode_label})")
    ax3d.legend(loc="best")

    if has_ctrl and has_time:
        t = data["t"]
        speed = np.sqrt(data["vx"] ** 2 + data["vy"] ** 2 + data["vz"] ** 2)
        accel = np.sqrt(data["ax"] ** 2 + data["ay"] ** 2 + data["az"] ** 2)
        omega = np.sqrt(data["wx"] ** 2 + data["wy"] ** 2 + data["wz"] ** 2)

        ax_v = fig.add_subplot(2, 3, 2)
        ax_v.plot(t, speed, label="|v| (m/s)")
        ax_v.plot(t, accel, label="|a| (m/s²)")
        ax_v.set_xlabel("t (s)")
        ax_v.set_title("Speed & Acceleration")
        ax_v.grid(True, alpha=0.3)
        ax_v.legend()

        ax_t = fig.add_subplot(2, 3, 3)
        ax_t.plot(t, data["thrust"], color="darkorange", label="Thrust (N)")
        ax_t.axhline(9.81, color="gray", linestyle="--", linewidth=0.9, label="Hover (mg)")
        ax_t.set_xlabel("t (s)")
        ax_t.set_title("Thrust")
        ax_t.grid(True, alpha=0.3)
        ax_t.legend()

        ax_a = fig.add_subplot(2, 3, 5)
        ax_a.plot(t, np.degrees(data["roll"]), label="roll (deg)")
        ax_a.plot(t, np.degrees(data["pitch"]), label="pitch (deg)")
        ax_a.plot(t, np.degrees(data["yaw"]), label="yaw (deg)")
        ax_a.set_xlabel("t (s)")
        ax_a.set_title("Euler Angles (ZYX)")
        ax_a.grid(True, alpha=0.3)
        ax_a.legend()

        ax_w = fig.add_subplot(2, 3, 6)
        ax_w.plot(t, omega, color="purple", label="|ω| (rad/s)")
        ax_w.plot(t, data["wx"], alpha=0.6, label="wx")
        ax_w.plot(t, data["wy"], alpha=0.6, label="wy")
        ax_w.plot(t, data["wz"], alpha=0.6, label="wz")
        ax_w.set_xlabel("t (s)")
        ax_w.set_title("Body Rates")
        ax_w.grid(True, alpha=0.3)
        ax_w.legend()

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150)
    plt.close(fig)
    print(f"Saved plot to {output_path}")


def main():
    parser = argparse.ArgumentParser(description="Plot 3D INSAT quadrotor outputs.")
    parser.add_argument("--binary", default="./build-2d/run_insat_nav_3d",
                        help="Path to run_insat_nav_3d executable")
    parser.add_argument("--output", "-o", default="insat_quadrotor.png",
                        help="Output PNG path")
    parser.add_argument("mode_args", nargs=argparse.REMAINDER,
                        help="Arguments passed to run_insat_nav_3d (after --)")
    args = parser.parse_args()
    mode_args = args.mode_args
    if mode_args and mode_args[0] == "--":
        mode_args = mode_args[1:]
    data = load_rows(args.binary, mode_args)
    plot_trajectory(data, mode_args, Path(args.output))


if __name__ == "__main__":
    main()
