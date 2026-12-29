#!/usr/bin/env python3
"""Zero-dependency WebGL2 3D interactive flight viewer for hop-pinsat.

Inspired by navflow's src/navflow/visualization/serve_flight_review.py:
uses only Python's standard library ThreadingHTTPServer + inline WebGL2
(no Qt, no ROS2, no RViz2, no external CDN / Three.js required).

Features:
  - Interactive 3D orbit/pan/zoom (left-drag rotate, right/shift-drag pan, scroll zoom)
  - Lit 3D obstacle boxes, walls, and window openings matching run_insat_nav_3d
  - Side-by-side BASE vs HOP 3D trajectory overlay with toggle checkboxes
  - Animated quadrotor body (4 arms + RGB body axes rotated by ZYX roll/pitch/yaw)
  - Timeline scrubber, play/pause, speed control, and live state/metrics HUD
  - On-demand scenario switching directly in the browser

Example:
  python3 scripts/serve_quadrotor_3d.py --port 8100 -- --course --gamma 100
  python3 scripts/serve_quadrotor_3d.py --port 8100 --compare -- --cluttered --gamma 1000
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import re
import subprocess
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse


CONFIGS_DIR = Path(__file__).resolve().parents[1] / "examples" / "insat" / "quadrotor_3d" / "configs"


def _parse_cfg(path: Path) -> dict:
    """Parse a .cfg file for custom scene boxes/cylinders/windows metadata."""
    info = {
        "name": path.stem,
        "path": str(path),
        "scenario": "",
        "gamma": 100.0,
        "boxes": [],
        "cylinders": [],
        "windows": [],
    }
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.split("#", 1)[0].strip()
        if "=" not in line:
            continue
        key, val = [x.strip() for x in line.split("=", 1)]
        if key == "scenario":
            info["scenario"] = val
        elif key == "gamma":
            try:
                info["gamma"] = float(val)
            except ValueError:
                pass
        elif key == "box":
            nums = [float(v) for v in val.split()]
            if len(nums) >= 6:
                r = nums[6] if len(nums) >= 7 else 0.0
                p = nums[7] if len(nums) >= 8 else 0.0
                y = nums[8] if len(nums) >= 9 else 0.0
                info["boxes"].append({"lo": nums[:3], "hi": nums[3:6], "rpy_deg": [r, p, y], "color": [0.32, 0.56, 0.78, 0.42]})
        elif key == "cylinder":
            nums = [float(v) for v in val.split()]
            if len(nums) == 5:
                info["cylinders"].append({
                    "x": nums[0], "y": nums[1], "z0": nums[2], "z1": nums[3], "r": nums[4],
                    "color": [0.92, 0.62, 0.20, 0.62],
                })
        elif key == "window":
            nums = [float(v) for v in val.split()]
            if len(nums) >= 3:
                hw = nums[3] if len(nums) >= 4 else 0.6
                hh = nums[4] if len(nums) >= 5 else 0.6
                yaw_deg = nums[5] if len(nums) >= 6 else 0.0
                pitch_deg = nums[6] if len(nums) >= 7 else 0.0
                roll_deg = nums[7] if len(nums) >= 8 else 0.0
                info["windows"].append({
                    "center": nums[:3], "half_w": hw, "half_h": hh,
                    "yaw_deg": yaw_deg, "pitch_deg": pitch_deg, "roll_deg": roll_deg,
                })
    return info


def discover_custom_scenes() -> list[dict]:
    if not CONFIGS_DIR.is_dir():
        return []
    out = []
    for p in sorted(CONFIGS_DIR.glob("*.cfg")):
        cfg = _parse_cfg(p)
        if cfg["scenario"] == "custom":
            out.append(cfg)
    return out


def build_scene(mode_args: list[str]) -> dict:
    """Return boxes, walls, and windows matching run_insat_nav_3d.cpp geometry."""
    boxes = []
    windows = []
    if "--config" in mode_args:
        cfg_path = Path(mode_args[mode_args.index("--config") + 1])
        if cfg_path.is_file():
            cfg = _parse_cfg(cfg_path)
            return {"boxes": cfg["boxes"], "cylinders": cfg["cylinders"], "windows": cfg["windows"]}
    if "--cluttered" in mode_args:
        boxes = [
            {"lo": [7.0, -5.0, 0.0], "hi": [12.5, 2.5, 15.0], "color": [0.35, 0.55, 0.78, 0.42]},
            {"lo": [18.0, 4.8, 0.0], "hi": [23.0, 15.0, 9.5], "color": [0.20, 0.62, 0.62, 0.42]},
            {"lo": [26.5, -5.0, 9.5], "hi": [29.5, 15.0, 17.5], "color": [0.38, 0.34, 0.68, 0.42]},
            {"lo": [39.96, -5.0, 0.0], "hi": [40.04, 15.0, 17.5], "color": [0.85, 0.22, 0.28, 0.16]},
        ]
        windows = [{"center": [40.0, 10.0, 7.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4}]
    elif "--window" in mode_args:
        windows = [{"center": [10.0, 0.0, 2.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4}]
    elif "--windows" in mode_args:
        windows = [
            {"center": [15.0, 0.0, 2.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4},
            {"center": [30.0, 0.0, 2.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4},
        ]
    elif "--course" in mode_args:
        windows = [
            {"center": [20.0, 0.0, 2.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4},
            {"center": [40.0, 1.0, 4.0], "yaw_deg": 0.0, "half_w": 0.249, "half_h": 0.4},
        ]
    elif "--oblique" in mode_args:
        windows = [{"center": [10.0, 0.0, 2.0], "yaw_deg": 30.0, "half_w": 0.249, "half_h": 0.4}]
    else:
        boxes = [{"lo": [23.0, -10.0, 0.0], "hi": [27.0, 30.0, 12.0], "color": [0.45, 0.52, 0.60, 0.35]}]
    return {"boxes": boxes, "windows": windows}


def _grab(pattern: str, text: str) -> str:
    m = re.search(pattern, text)
    return m.group(1) if m else "-"


def run_planner(binary: str, args: list[str], max_samples: int = 800) -> dict:
    """Run run_insat_nav_3d and return parsed summary + downsampled trajectory."""
    t0 = time.perf_counter()
    proc = subprocess.run([binary, *args], capture_output=True, text=True, timeout=70)
    wall_ms = (time.perf_counter() - t0) * 1000.0
    summary_text = proc.stderr + "\n" + proc.stdout
    if proc.returncode != 0:
        return {"ok": False, "error": proc.stderr.strip() or "No feasible trajectory", "ms": round(wall_ms, 1)}

    reader = csv.DictReader(io.StringIO(
        "\n".join(line for line in proc.stdout.splitlines() if not line.startswith("PINSAT ("))
    ))
    rows = list(reader)
    if not rows:
        return {"ok": False, "error": "No CSV rows returned", "ms": round(wall_ms, 1)}

    # Downsample smoothly for responsive browser playback while preserving endpoints.
    step = max(1, len(rows) // max_samples)
    picked = rows[::step]
    if picked[-1] is not rows[-1]:
        picked.append(rows[-1])

    def col(key: str, default: float = 0.0) -> list[float]:
        return [round(float(r[key]), 5) if key in r else default for r in picked]

    samples = {
        "t": col("t", 0.0),
        "x": col("x"), "y": col("y"), "z": col("z"),
        "vx": col("vx"), "vy": col("vy"), "vz": col("vz"),
        "ax": col("ax"), "ay": col("ay"), "az": col("az"),
        "roll": col("roll"), "pitch": col("pitch"), "yaw": col("yaw"),
        "thrust": col("thrust", 9.81),
    }
    stats = {
        "ms": round(float(_grab(r"time = ([0-9.eE+-]+) ms", summary_text)) if _grab(r"time = ([0-9.eE+-]+) ms", summary_text) != "-" else wall_ms, 1),
        "raw_samples": len(rows),
        "duration": _grab(r"(?:Duration \(s\)|T) = ([0-9.eE+-]+)", summary_text),
        "expansions": _grab(r"expansions = (\d+)", summary_text),
        "length": _grab(r"length = ([0-9.eE+-]+)", summary_text),
        "snap": _grab(r"snap = ([0-9.eE+-]+)", summary_text),
        "J": _grab(r"J = ([0-9.eE+-]+)", summary_text),
        "scale": _grab(r"(?:initial time scale|scale) = ([0-9.eE+-]+)", summary_text),
        "max_tilt": _grab(r"max tilt \(deg\) = ([0-9.eE+-]+)", summary_text),
    }
    return {"ok": True, "stats": stats, "samples": samples}


HTML_PAGE = r"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width,initial-scale=1" />
<title>hop-pinsat 3D Flight Viewer</title>
<style>
  :root {
    --bg: #0b1019;
    --panel: #131b29;
    --border: #243247;
    --text: #e6edf7;
    --muted: #8ea0b8;
    --base: #38bdf8;
    --hop: #ff44cc;
    --accent: #22d3ee;
  }
  * { box-sizing: border-box; }
  body {
    margin: 0; background: var(--bg); color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    display: grid; grid-template-columns: 310px 1fr; height: 100vh; overflow: hidden;
  }
  #sidebar {
    background: var(--panel); border-right: 1px solid var(--border);
    padding: 14px; overflow-y: auto; display: flex; flex-direction: column; gap: 12px;
  }
  h1 { font-size: 16px; margin: 0; letter-spacing: 0.3px; }
  .sub { font-size: 11px; color: var(--muted); margin-top: 2px; }
  .card {
    background: rgba(11,16,25,0.6); border: 1px solid var(--border);
    border-radius: 8px; padding: 10px;
  }
  .card h2 { font-size: 12px; color: var(--muted); margin: 0 0 8px; text-transform: uppercase; letter-spacing: 0.5px; }
  .row { display: flex; align-items: center; justify-content: space-between; gap: 8px; margin: 5px 0; font-size: 12px; }
  select, input[type=number], button {
    background: #1a2638; color: var(--text); border: 1px solid var(--border);
    border-radius: 6px; padding: 5px 8px; font-size: 12px;
  }
  button { cursor: pointer; }
  button:hover { border-color: var(--accent); }
  button.primary { background: #0e7490; border-color: #22d3ee; }
  .swatch { display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 6px; }
  table { width: 100%; border-collapse: collapse; font-size: 11px; }
  th, td { text-align: right; padding: 3px 4px; border-bottom: 1px solid rgba(255,255,255,0.06); }
  th:first-child, td:first-child { text-align: left; color: var(--muted); }
  #main { position: relative; display: flex; flex-direction: column; }
  #gl { width: 100%; height: 100%; display: block; cursor: grab; }
  #gl:active { cursor: grabbing; }
  #hud {
    position: absolute; top: 12px; left: 12px; pointer-events: none;
    background: rgba(11,16,25,0.78); border: 1px solid var(--border);
    border-radius: 8px; padding: 8px 12px; font-size: 12px; line-height: 1.5;
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
  }
  #controls {
    position: absolute; bottom: 14px; left: 14px; right: 14px;
    background: rgba(19,27,41,0.88); border: 1px solid var(--border);
    border-radius: 8px; padding: 8px 12px; display: flex; align-items: center; gap: 10px;
  }
  #timeline { flex: 1; }
  #status { font-size: 11px; color: var(--accent); min-height: 14px; }
</style>
</head>
<body>
  <div id="sidebar">
    <div>
      <h1>hop-pinsat 3D Viewer</h1>
      <div class="sub">Zero-dependency WebGL2 (inspired by NavFlow)</div>
    </div>

    <div class="card">
      <h2>Scenario</h2>
      <div class="row">
        <label>Mode</label>
        <select id="modeSel">
          __CUSTOM_OPTIONS__
        </select>
      </div>
      <div class="row">
        <label>gamma</label>
        <input id="gammaIn" type="number" min="0" step="10" value="100" style="width:90px" />
      </div>
      <div class="row">
        <button id="runBtn" class="primary" style="flex:1">Load (缓存优先)</button>
        <button id="rerunBtn" title="忽略缓存强制重新计算">Re-run</button>
      </div>
      <div id="status"></div>
    </div>

    <div class="card">
      <h2>Layers</h2>
      <div class="row"><label><input type="checkbox" id="showBase" checked /><span class="swatch" style="background:var(--base)"></span>BASE (--ipopt-joint)</label></div>
      <div class="row"><label><input type="checkbox" id="showHop" checked /><span class="swatch" style="background:var(--hop)"></span>HOP (--hop-time)</label></div>
      <div class="row">
        <label>Drone follows</label>
        <select id="followSel">
          <option value="hop">HOP</option>
          <option value="base">BASE</option>
        </select>
      </div>
      <div class="row"><button id="resetCamBtn" style="width:100%">Reset Camera</button></div>
    </div>

    <div class="card">
      <h2>Metrics</h2>
      <table>
        <thead><tr><th>Metric</th><th style="color:var(--base)">BASE</th><th style="color:var(--hop)">HOP</th></tr></thead>
        <tbody id="metricsBody"></tbody>
      </table>
    </div>

    <div class="card">
      <h2>Summary</h2>
      <div class="row">
        <label>Bench mode</label>
        <select id="benchPlanner">
          <option value="pinsat">PINSAT (8t)</option>
          <option value="insat">INSAT (1t)</option>
        </select>
      </div>
      <div class="row">
        <button id="benchBtn" style="width:100%">Benchmark All Scenes (直方图)</button>
      </div>
      <div class="row">
        <button id="editorBtn" style="width:100%">+ Design Scene (添加障碍物)</button>
      </div>
    </div>

    <div id="editorCard" class="card" style="display:none;border-color:var(--accent);">
      <h2 style="color:var(--accent);">Scene Designer</h2>
      <div class="row"><label>Name</label><input id="edName" value="my_scene" style="width:140px"/></div>
      <div class="row"><label>Start</label><input id="edStart" value="0 0 2" style="width:140px"/></div>
      <div class="row"><label>Goal</label><input id="edGoal" value="50 10 6" style="width:140px"/></div>
      <div class="row"><label>Bounds</label><input id="edBounds" value="-2 55 -10 18 0 16" style="width:140px"/></div>
      <div class="row"><label>Step</label><input id="edStep" type="number" step="0.5" value="4" style="width:70px"/><label>gamma</label><input id="edGamma" type="number" step="10" value="100" style="width:70px"/></div>
      <div class="sub" style="margin:6px 0 4px;">Boxes (x0 y0 z0 x1 y1 z1 [r p y°])</div>
      <div id="edBoxes" style="display:flex;flex-direction:column;gap:4px;max-height:110px;overflow-y:auto;"></div>
      <div class="sub" style="margin:6px 0 4px;">Cylinders (x y z0 z1 r)</div>
      <div id="edCyls" style="display:flex;flex-direction:column;gap:4px;max-height:100px;overflow-y:auto;"></div>
      <div class="sub" style="margin:6px 0 4px;">Windows (x y z hw hh [y p r°])</div>
      <div id="edWins" style="display:flex;flex-direction:column;gap:4px;max-height:100px;overflow-y:auto;"></div>
      <div class="row" style="margin-top:8px;flex-wrap:wrap;">
        <button id="edAddBoxBtn" style="flex:1">+ Box</button>
        <button id="edAddCylBtn" style="flex:1">+ Cyl</button>
        <button id="edAddWinBtn" style="flex:1">+ Win</button>
      </div>
      <div class="row">
        <button id="edSaveBtn" class="primary" style="width:100%">Save &amp; Run</button>
      </div>
      <div id="edStatus" class="sub" style="color:var(--accent);"></div>
    </div>

    <div class="sub">
      Mouse: Left-drag rotate · Right/Shift-drag pan · Scroll zoom · Space play/pause
    </div>
  </div>

  <div id="benchModal" style="display:none;position:fixed;inset:0;background:rgba(6,10,16,0.88);z-index:20;padding:28px;overflow-y:auto;">
    <div style="max-width:1120px;margin:0 auto;background:var(--panel);border:1px solid var(--border);border-radius:12px;padding:18px 22px;">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:14px;">
        <div>
          <h2 style="margin:0;font-size:17px;">All-Scene Metrics Summary (BASE vs HOP)</h2>
          <div id="benchSub" class="sub">Click a scenario row to inspect in 3D</div>
        </div>
        <button id="benchRefreshBtn" style="margin-right:8px;">Re-run All</button>
        <button id="closeBenchBtn">Close</button>
      </div>
      <div id="benchCharts" style="display:grid;grid-template-columns:1fr 1fr;gap:14px;margin-bottom:16px;"></div>
      <div class="card">
        <table>
          <thead><tr><th>Scenario</th><th style="color:var(--base)">BASE ms</th><th style="color:var(--hop)">HOP ms</th><th>Speedup</th><th style="color:var(--base)">BASE J</th><th style="color:var(--hop)">HOP J</th><th style="color:var(--base)">BASE T(s)</th><th style="color:var(--hop)">HOP T(s)</th><th style="color:var(--base)">BASE scale</th><th style="color:var(--hop)">HOP scale</th></tr></thead>
          <tbody id="benchBody"></tbody>
        </table>
      </div>
    </div>
  </div>

  <div id="main">
    <canvas id="gl"></canvas>
    <div id="hud">Loading...</div>
    <div id="controls">
      <button id="playBtn">Pause</button>
      <input id="timeline" type="range" min="0" max="1000" value="0" />
      <span id="timeLabel" style="font-family:monospace;font-size:12px;width:96px;text-align:right">0.00 / 0.00 s</span>
      <select id="speedSel">
        <option value="0.25">0.25×</option>
        <option value="0.5">0.5×</option>
        <option value="1" selected>1×</option>
        <option value="2">2×</option>
        <option value="4">4×</option>
      </select>
    </div>
  </div>

<script>
const INITIAL_DATA = __INITIAL_DATA__;
const canvas = document.getElementById('gl');
const gl = canvas.getContext('webgl2', { antialias: true, alpha: false });
if (!gl) { alert('WebGL2 is required.'); }

// Basic shaders for colored geometry with optional lighting.
const VS = `#version 300 es
in vec3 aPos;
in vec3 aNormal;
uniform mat4 uMVP;
out vec3 vNormal;
void main() {
  gl_Position = uMVP * vec4(aPos, 1.0);
  vNormal = aNormal;
}`;
const FS = `#version 300 es
precision mediump float;
in vec3 vNormal;
uniform vec4 uColor;
uniform float uLit;
out vec4 frag;
void main() {
  vec3 ldir = normalize(vec3(0.45, 0.55, 0.85));
  float ndl = abs(dot(normalize(vNormal), ldir));
  float shade = mix(1.0, 0.42 + 0.58 * ndl, uLit);
  frag = vec4(uColor.rgb * shade, uColor.a);
}`;

function compile(type, src) {
  const s = gl.createShader(type);
  gl.shaderSource(s, src);
  gl.compileShader(s);
  return s;
}
const prog = gl.createProgram();
gl.attachShader(prog, compile(gl.VERTEX_SHADER, VS));
gl.attachShader(prog, compile(gl.FRAGMENT_SHADER, FS));
gl.linkProgram(prog);
gl.useProgram(prog);
const aPos = gl.getAttribLocation(prog, 'aPos');
const aNormal = gl.getAttribLocation(prog, 'aNormal');
const uMVP = gl.getUniformLocation(prog, 'uMVP');
const uColor = gl.getUniformLocation(prog, 'uColor');
const uLit = gl.getUniformLocation(prog, 'uLit');

function makeBuffer(data) {
  const buf = gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER, buf);
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(data), gl.STATIC_DRAW);
  return { buf, count: data.length / 6 };
}

function drawBuf(b, mode, color, lit, mvp) {
  if (!b || b.count === 0) return;
  gl.bindBuffer(gl.ARRAY_BUFFER, b.buf);
  gl.enableVertexAttribArray(aPos);
  gl.vertexAttribPointer(aPos, 3, gl.FLOAT, false, 24, 0);
  gl.enableVertexAttribArray(aNormal);
  gl.vertexAttribPointer(aNormal, 3, gl.FLOAT, false, 24, 12);
  gl.uniformMatrix4fv(uMVP, false, mvp);
  gl.uniform4fv(uColor, color);
  gl.uniform1f(uLit, lit);
  gl.drawArrays(mode, 0, b.count);
}

// Column-major 4x4 matrix helpers (Z-up world).
const M4 = {
  mul(a, b) {
    const o = new Float32Array(16);
    for (let c = 0; c < 4; c++)
      for (let r = 0; r < 4; r++)
        o[c*4+r] = a[r]*b[c*4] + a[4+r]*b[c*4+1] + a[8+r]*b[c*4+2] + a[12+r]*b[c*4+3];
    return o;
  },
  persp(fov, aspect, near, far) {
    const f = 1 / Math.tan(fov / 2), nf = 1 / (near - far);
    return new Float32Array([f/aspect,0,0,0, 0,f,0,0, 0,0,(far+near)*nf,-1, 0,0,2*far*near*nf,0]);
  },
  lookAt(eye, tgt, up) {
    const norm = v => { const l = Math.hypot(...v) || 1; return v.map(x => x/l); };
    const sub = (a,b) => [a[0]-b[0], a[1]-b[1], a[2]-b[2]];
    const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
    const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
    const z = norm(sub(eye, tgt)), x = norm(cross(up, z)), y = cross(z, x);
    return new Float32Array([
      x[0],y[0],z[0],0, x[1],y[1],z[1],0, x[2],y[2],z[2],0,
      -dot(x,eye),-dot(y,eye),-dot(z,eye),1
    ]);
  },
  fromPose(p, roll, pitch, yaw, s = 1) {
    const cr = Math.cos(roll), sr = Math.sin(roll);
    const cp = Math.cos(pitch), sp = Math.sin(pitch);
    const cy = Math.cos(yaw), sy = Math.sin(yaw);
    return new Float32Array([
      s*cy*cp, s*sy*cp, -s*sp, 0,
      s*(cy*sp*sr - sy*cr), s*(sy*sp*sr + cy*cr), s*cp*sr, 0,
      s*(cy*sp*cr + sy*sr), s*(sy*sp*cr - cy*sr), s*cp*cr, 0,
      p[0], p[1], p[2], 1
    ]);
  }
};

function cylTris(c, segs = 20) {
  const out = [];
  const pushTri = (a,b,c2,n) => { for (const v of [a,b,c2]) out.push(...v, ...n); };
  for (let i = 0; i < segs; i++) {
    const a0 = (i / segs) * Math.PI * 2, a1 = ((i + 1) / segs) * Math.PI * 2;
    const x0 = c.x + c.r * Math.cos(a0), y0 = c.y + c.r * Math.sin(a0);
    const x1 = c.x + c.r * Math.cos(a1), y1 = c.y + c.r * Math.sin(a1);
    const nx = Math.cos((a0 + a1) * 0.5), ny = Math.sin((a0 + a1) * 0.5);
    pushTri([x0,y0,c.z0],[x1,y1,c.z0],[x1,y1,c.z1],[nx,ny,0]);
    pushTri([x0,y0,c.z0],[x1,y1,c.z1],[x0,y0,c.z1],[nx,ny,0]);
    pushTri([c.x,c.y,c.z1],[x0,y0,c.z1],[x1,y1,c.z1],[0,0,1]);
    pushTri([c.x,c.y,c.z0],[x1,y1,c.z0],[x0,y0,c.z0],[0,0,-1]);
  }
  return out;
}

function rpyAxes(rollDeg, pitchDeg, yawDeg) {
  const r = (rollDeg || 0) * Math.PI / 180;
  const p = (pitchDeg || 0) * Math.PI / 180;
  const y = (yawDeg || 0) * Math.PI / 180;
  const cr = Math.cos(r), sr = Math.sin(r), cp = Math.cos(p), sp = Math.sin(p), cy = Math.cos(y), sy = Math.sin(y);
  return {
    n:  [cy*cp, sy*cp, -sp],
    ty: [cy*sp*sr - sy*cr, sy*sp*sr + cy*cr, cp*sr],
    tz: [cy*sp*cr + sy*sr, sy*sp*cr - cy*sr, cp*cr],
  };
}

function boxTris(lo, hi, rpyDeg = [0, 0, 0]) {
  const [x0,y0,z0] = lo, [x1,y1,z1] = hi;
  const cx = (x0+x1)/2, cy = (y0+y1)/2, cz = (z0+z1)/2;
  const ax = rpyAxes(rpyDeg[0], rpyDeg[1], rpyDeg[2]);
  const xf = v => {
    const lx = v[0]-cx, ly = v[1]-cy, lz = v[2]-cz;
    return [cx + lx*ax.n[0] + ly*ax.ty[0] + lz*ax.tz[0],
            cy + lx*ax.n[1] + ly*ax.ty[1] + lz*ax.tz[1],
            cz + lx*ax.n[2] + ly*ax.ty[2] + lz*ax.tz[2]];
  };
  const rn = n => [n[0]*ax.n[0]+n[1]*ax.ty[0]+n[2]*ax.tz[0],
                   n[0]*ax.n[1]+n[1]*ax.ty[1]+n[2]*ax.tz[1],
                   n[0]*ax.n[2]+n[1]*ax.ty[2]+n[2]*ax.tz[2]];
  const out = [];
  const quad = (a,b,c,d,n) => {
    const nn = rn(n);
    for (const v of [a,b,c, a,c,d]) out.push(...xf(v), ...nn);
  };
  quad([x0,y0,z0],[x1,y0,z0],[x1,y1,z0],[x0,y1,z0],[0,0,-1]);
  quad([x0,y0,z1],[x1,y0,z1],[x1,y1,z1],[x0,y1,z1],[0,0,1]);
  quad([x0,y0,z0],[x1,y0,z0],[x1,y0,z1],[x0,y0,z1],[0,-1,0]);
  quad([x0,y1,z0],[x1,y1,z0],[x1,y1,z1],[x0,y1,z1],[0,1,0]);
  quad([x0,y0,z0],[x0,y1,z0],[x0,y1,z1],[x0,y0,z1],[-1,0,0]);
  quad([x1,y0,z0],[x1,y1,z0],[x1,y1,z1],[x1,y0,z1],[1,0,0]);
  return out;
}

function windowWallTris(w, wallHalfW = 10.0, wallHalfH = 7.0, halfThick = 0.04) {
  const ax = rpyAxes(w.roll_deg || 0, w.pitch_deg || 0, w.yaw_deg || 0);
  const [cx, cy, cz] = w.center;
  const hw = w.half_w, hh = w.half_h;
  const out = [];
  const addPanel = (u0, u1, v0, v1) => {
    if (u1 <= u0 || v1 <= v0) return;
    const pt = (u, v, d) => [
      cx + d*ax.n[0] + u*ax.ty[0] + v*ax.tz[0],
      cy + d*ax.n[1] + u*ax.ty[1] + v*ax.tz[1],
      cz + d*ax.n[2] + u*ax.ty[2] + v*ax.tz[2],
    ];
    const q = (a,b,c,d,n) => { for (const p of [a,b,c, a,c,d]) out.push(...p, ...n); };
    q(pt(u0,v0,halfThick), pt(u1,v0,halfThick), pt(u1,v1,halfThick), pt(u0,v1,halfThick), ax.n);
    q(pt(u0,v0,-halfThick), pt(u0,v1,-halfThick), pt(u1,v1,-halfThick), pt(u1,v0,-halfThick), ax.n.map(x => -x));
  };
  addPanel(-wallHalfW, -hw, -wallHalfH, wallHalfH);
  addPanel( hw,  wallHalfW, -wallHalfH, wallHalfH);
  addPanel(-hw,  hw, -wallHalfH, -hh);
  addPanel(-hw,  hw,  hh, wallHalfH);
  return out;
}

function windowLines(w) {
  const ax = rpyAxes(w.roll_deg || 0, w.pitch_deg || 0, w.yaw_deg || 0);
  const hw = w.half_w, hh = w.half_h, [cx,cy,cz] = w.center;
  const pt = (u, v) => [
    cx + u*ax.ty[0] + v*ax.tz[0],
    cy + u*ax.ty[1] + v*ax.tz[1],
    cz + u*ax.ty[2] + v*ax.tz[2],
  ];
  const pts = [pt(-hw,-hh), pt(hw,-hh), pt(hw,hh), pt(-hw,hh)];
  const out = [];
  for (let i = 0; i < 4; i++) out.push(...pts[i], 0,0,1, ...pts[(i+1)%4], 0,0,1);
  return out;
}

function buildGrid() {
  const out = [];
  for (let x = -10; x <= 60; x += 5) out.push(x,-15,0,0,0,1, x,25,0,0,0,1);
  for (let y = -15; y <= 25; y += 5) out.push(-10,y,0,0,0,1, 60,y,0,0,0,1);
  return makeBuffer(out);
}
const gridBuf = buildGrid();

function buildDroneBuffers() {
  const tris = [];
  const pushTri = (a,b,c,n) => { for (const v of [a,b,c]) tris.push(...v, ...n); };
  const pushBox = (lo, hi) => tris.push(...boxTris(lo, hi));
  const pushCyl = (cx, cy, z0, z1, r, segs = 12) => {
    for (let i = 0; i < segs; i++) {
      const a0 = (i / segs) * Math.PI * 2, a1 = ((i + 1) / segs) * Math.PI * 2;
      const x0 = cx + r * Math.cos(a0), y0 = cy + r * Math.sin(a0);
      const x1 = cx + r * Math.cos(a1), y1 = cy + r * Math.sin(a1);
      const nx = Math.cos((a0 + a1) * 0.5), ny = Math.sin((a0 + a1) * 0.5);
      pushTri([x0,y0,z0],[x1,y1,z0],[x1,y1,z1],[nx,ny,0]);
      pushTri([x0,y0,z0],[x1,y1,z1],[x0,y0,z1],[nx,ny,0]);
      pushTri([cx,cy,z1],[x0,y0,z1],[x1,y1,z1],[0,0,1]);
      pushTri([cx,cy,z0],[x1,y1,z0],[x0,y0,z0],[0,0,-1]);
    }
  };

  // Exact 1:1 physical scale matching Window struct in run_insat_nav_3d.cpp:
  //   drone radius = 0.25 m (width = 0.50 m > opening 0.498 m when level!)
  //   drone thickness = 0.06 m (z in [-0.03, +0.03])
  // Central chassis (x-forward).
  pushBox([-0.08, -0.055, -0.025], [0.08, 0.055, 0.025]);
  // 4 diagonal arms rendered as thin solid beams.
  const arms = [];
  const motors = [];
  const rotors = [];
  const addDisc = (arr, cx, cy, z, r, segs = 20) => {
    for (let i = 0; i < segs; i++) {
      const a0 = (i / segs) * Math.PI * 2, a1 = ((i + 1) / segs) * Math.PI * 2;
      arr.push(cx,cy,z,0,0,1, cx+r*Math.cos(a0),cy+r*Math.sin(a0),z,0,0,1, cx+r*Math.cos(a1),cy+r*Math.sin(a1),z,0,0,1);
    }
  };
  const addArm = (sx, sy) => {
    // Diagonal tip + rotor radius stays strictly within 0.25 m radius (0.50 m total span).
    const len = 0.16, ux = sx * 0.7071, uy = sy * 0.7071;
    const px = -uy * 0.012, py = ux * 0.012;
    const p0 = [ux*0.04, uy*0.04], p1 = [ux*len, uy*len];
    const z0 = -0.012, z1 = 0.012;
    const quad = (a,b,c,d,n) => { for (const v of [a,b,c, a,c,d]) arms.push(...v, ...n); };
    quad([p0[0]-px,p0[1]-py,z1],[p1[0]-px,p1[1]-py,z1],[p1[0]+px,p1[1]+py,z1],[p0[0]+px,p0[1]+py,z1],[0,0,1]);
    quad([p0[0]-px,p0[1]-py,z0],[p0[0]+px,p0[1]+py,z0],[p1[0]+px,p1[1]+py,z0],[p1[0]-px,p1[1]-py,z0],[0,0,-1]);
    quad([p0[0]-px,p0[1]-py,z0],[p1[0]-px,p1[1]-py,z0],[p1[0]-px,p1[1]-py,z1],[p0[0]-px,p0[1]-py,z1],[-uy,ux,0]);
    quad([p0[0]+px,p0[1]+py,z0],[p0[0]+px,p0[1]+py,z1],[p1[0]+px,p1[1]+py,z1],[p1[0]+px,p1[1]+py,z0],[uy,-ux,0]);
    // Motor hub + rotor disc (max extent <= 0.25 m radius).
    const mx = p1[0], my = p1[1];
    for (let i = 0; i < 12; i++) {
      const a0 = (i / 12) * Math.PI * 2, a1 = ((i + 1) / 12) * Math.PI * 2, r = 0.02;
      const x0 = mx + r*Math.cos(a0), y0 = my + r*Math.sin(a0);
      const x1 = mx + r*Math.cos(a1), y1 = my + r*Math.sin(a1);
      const nx = Math.cos((a0+a1)*0.5), ny = Math.sin((a0+a1)*0.5);
      motors.push(x0,y0,0.004,nx,ny,0, x1,y1,0.004,nx,ny,0, x1,y1,0.024,nx,ny,0);
      motors.push(x0,y0,0.004,nx,ny,0, x1,y1,0.024,nx,ny,0, x0,y0,0.024,nx,ny,0);
      motors.push(mx,my,0.024,0,0,1, x0,y0,0.024,0,0,1, x1,y1,0.024,0,0,1);
    }
    addDisc(rotors, mx, my, 0.028, 0.088, 20);
  };
  addArm( 1,  1); addArm( 1, -1); addArm(-1,  1); addArm(-1, -1);

  // Front nose indicator wedge pointing along +X body axis.
  const nose = [];
  const nq = (a,b,c) => { for (const v of [a,b,c]) nose.push(...v, 0,0,1); };
  nq([0.08,-0.032,0.012], [0.16,0.0,0.012], [0.08,0.032,0.012]);
  nq([0.08,-0.032,0.025], [0.08,0.032,0.025], [0.16,0.0,0.012]);

  // Compact RGB body axes matching drone scale.
  const axX = makeBuffer([0,0,0,0,0,1, 0.45,0,0,0,0,1]);
  const axY = makeBuffer([0,0,0,0,0,1, 0,0.45,0,0,0,1]);
  const axZ = makeBuffer([0,0,0,0,0,1, 0,0,0.45,0,0,1]);
  return {
    body: makeBuffer(tris),
    arms: makeBuffer(arms),
    motors: makeBuffer(motors),
    rotors: makeBuffer(rotors),
    nose: makeBuffer(nose),
    axX, axY, axZ
  };
}
const drone = buildDroneBuffers();

let state = {
  data: INITIAL_DATA,
  boxBufs: [],
  cylBufs: [],
  winWallBufs: [],
  winBufs: [],
  baseBuf: null,
  hopBuf: null,
  playing: true,
  simTime: 0,
  maxTime: 1,
  cam: { yaw: -0.95, pitch: 0.42, dist: 38, target: [20, 2, 3] }
};

function trajBuf(res) {
  if (!res || !res.ok) return null;
  const s = res.samples, out = [];
  for (let i = 0; i < s.x.length; i++) out.push(s.x[i], s.y[i], s.z[i], 0, 0, 1);
  return makeBuffer(out);
}

function resetCamera() {
  const pts = (state.data.hop && state.data.hop.ok ? state.data.hop : state.data.base);
  if (!pts || !pts.ok) return;
  const s = pts.samples;
  const minX = Math.min(...s.x), maxX = Math.max(...s.x);
  const minY = Math.min(...s.y), maxY = Math.max(...s.y);
  const minZ = Math.min(...s.z), maxZ = Math.max(...s.z);
  const span = Math.max(8, maxX - minX, maxY - minY, maxZ - minZ);
  state.cam.target = [(minX+maxX)/2, (minY+maxY)/2, (minZ+maxZ)/2];
  state.cam.dist = span * 1.15;
  state.cam.yaw = -0.95;
  state.cam.pitch = 0.42;
}

function loadPayload(d) {
  state.data = d;
  state.boxBufs = (d.scene.boxes || []).map(b => ({ buf: makeBuffer(boxTris(b.lo, b.hi, b.rpy_deg || [0,0,0])), color: b.color }));
  state.cylBufs = (d.scene.cylinders || []).map(c => ({ buf: makeBuffer(cylTris(c)), color: c.color || [0.92,0.62,0.20,0.62] }));
  state.winWallBufs = (d.scene.windows || []).map(w => makeBuffer(windowWallTris(w)));
  state.winBufs = (d.scene.windows || []).map(w => makeBuffer(windowLines(w)));
  state.baseBuf = trajBuf(d.base);
  state.hopBuf = trajBuf(d.hop);
  const tBase = d.base && d.base.ok ? d.base.samples.t.at(-1) : 0;
  const tHop = d.hop && d.hop.ok ? d.hop.samples.t.at(-1) : 0;
  state.maxTime = Math.max(0.1, tBase, tHop);
  state.simTime = 0;
  document.getElementById('modeSel').value = d.mode || '';
  if (d.gamma != null) document.getElementById('gammaIn').value = d.gamma;

  const fmt = (res, k) => res && res.ok ? res.stats[k] : '-';
  const rows = [
    ['runtime (ms)', fmt(d.base,'ms'), fmt(d.hop,'ms')],
    ['T (s)', fmt(d.base,'duration'), fmt(d.hop,'duration')],
    ['J', fmt(d.base,'J'), fmt(d.hop,'J')],
    ['scale', fmt(d.base,'scale'), fmt(d.hop,'scale')],
    ['snap', fmt(d.base,'snap'), fmt(d.hop,'snap')],
    ['exp', fmt(d.base,'expansions'), fmt(d.hop,'expansions')],
    ['tilt°', fmt(d.base,'max_tilt'), fmt(d.hop,'max_tilt')],
  ];
  document.getElementById('metricsBody').innerHTML = rows.map(
    r => `<tr><td>${r[0]}</td><td>${r[1]}</td><td>${r[2]}</td></tr>`
  ).join('');
  resetCamera();
}

function sampleAt(res, t) {
  if (!res || !res.ok) return null;
  const s = res.samples, n = s.t.length;
  if (t <= s.t[0]) return { p:[s.x[0],s.y[0],s.z[0]], v:[s.vx[0],s.vy[0],s.vz[0]], a:[s.ax[0],s.ay[0],s.az[0]], r:s.roll[0], pi:s.pitch[0], y:s.yaw[0], th:s.thrust[0] };
  if (t >= s.t[n-1]) return { p:[s.x[n-1],s.y[n-1],s.z[n-1]], v:[s.vx[n-1],s.vy[n-1],s.vz[n-1]], a:[s.ax[n-1],s.ay[n-1],s.az[n-1]], r:s.roll[n-1], pi:s.pitch[n-1], y:s.yaw[n-1], th:s.thrust[n-1] };
  let lo = 0, hi = n - 1;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (s.t[m] <= t) lo = m; else hi = m; }
  const u = (t - s.t[lo]) / Math.max(1e-9, s.t[hi] - s.t[lo]);
  const L = k => s[k][lo] + u * (s[k][hi] - s[k][lo]);
  return { p:[L('x'),L('y'),L('z')], v:[L('vx'),L('vy'),L('vz')], a:[L('ax'),L('ay'),L('az')], r:L('roll'), pi:L('pitch'), y:L('yaw'), th:L('thrust') };
}

// Mouse orbit/pan/zoom controls.
let drag = null;
canvas.addEventListener('contextmenu', e => e.preventDefault());
canvas.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY, pan: e.button === 2 || e.shiftKey }; canvas.setPointerCapture(e.pointerId); });
canvas.addEventListener('pointermove', e => {
  if (!drag) return;
  const dx = e.clientX - drag.x, dy = e.clientY - drag.y;
  drag.x = e.clientX; drag.y = e.clientY;
  if (drag.pan) {
    const s = state.cam.dist * 0.0018;
    const cy = Math.cos(state.cam.yaw), sy = Math.sin(state.cam.yaw);
    state.cam.target[0] -= (-sy * dx) * s;
    state.cam.target[1] -= ( cy * dx) * s;
    state.cam.target[2] += dy * s;
  } else {
    state.cam.yaw -= dx * 0.007;
    state.cam.pitch = Math.max(-1.45, Math.min(1.45, state.cam.pitch + dy * 0.007));
  }
});
canvas.addEventListener('pointerup', () => drag = null);
canvas.addEventListener('wheel', e => { e.preventDefault(); state.cam.dist = Math.max(2, Math.min(180, state.cam.dist * Math.exp(e.deltaY * 0.001))); }, { passive: false });

document.getElementById('resetCamBtn').onclick = resetCamera;
document.getElementById('playBtn').onclick = () => { state.playing = !state.playing; document.getElementById('playBtn').textContent = state.playing ? 'Pause' : 'Play'; };
document.getElementById('timeline').oninput = e => { state.simTime = (e.target.value / 1000) * state.maxTime; };
window.addEventListener('keydown', e => { if (e.code === 'Space') { e.preventDefault(); document.getElementById('playBtn').click(); } });

async function loadScenario(refresh) {
  const mode = document.getElementById('modeSel').value;
  const gamma = document.getElementById('gammaIn').value;
  const status = document.getElementById('status');
  status.textContent = refresh ? 'Re-running planner...' : 'Loading...';
  try {
    const q = new URLSearchParams({ mode, gamma, refresh: refresh ? '1' : '0' }).toString();
    const res = await fetch('/api/run?' + q);
    const d = await res.json();
    loadPayload(d);
    status.textContent = (d.cached ? '[cached] ' : '[live] ') + (mode || 'default') + ' (gamma=' + gamma + ')';
  } catch (err) {
    status.textContent = 'Error: ' + err;
  }
}
document.getElementById('runBtn').onclick = () => loadScenario(false);
document.getElementById('rerunBtn').onclick = () => loadScenario(true);

function makeBarChart(title, items, key, unit) {
  const W = 500, H = 200, padL = 52, padR = 12, padT = 26, padB = 42;
  const pw = W - padL - padR, ph = H - padT - padB;
  const vals = [];
  for (const it of items) {
    if (it.base && it.base[key] != null) vals.push(it.base[key]);
    if (it.hop && it.hop[key] != null) vals.push(it.hop[key]);
  }
  const vmax = Math.max(1e-6, ...vals) * 1.15;
  const gw = pw / Math.max(1, items.length);
  const bw = Math.min(26, gw * 0.34);
  let bars = '';
  for (let i = 0; i < items.length; i++) {
    const it = items[i];
    const cx = padL + gw * (i + 0.5);
    const fmt = v => v >= 100 ? v.toFixed(0) : (v >= 10 ? v.toFixed(1) : v.toFixed(2));
    if (it.base && it.base[key] != null) {
      const vb = it.base[key], hb = (vb / vmax) * ph;
      bars += `<rect x="${cx - bw - 2}" y="${padT + ph - hb}" width="${bw}" height="${hb}" rx="2" fill="#38bdf8" />`;
      bars += `<text x="${cx - bw/2 - 2}" y="${padT + ph - hb - 3}" fill="#93d8fb" font-size="9" text-anchor="middle">${fmt(vb)}</text>`;
    } else {
      bars += `<text x="${cx - bw/2 - 2}" y="${padT + ph - 4}" fill="#ff5c5c" font-size="8.5" font-weight="600" text-anchor="middle">FAIL</text>`;
    }
    if (it.hop && it.hop[key] != null) {
      const vh = it.hop[key], hh = (vh / vmax) * ph;
      bars += `<rect x="${cx + 2}" y="${padT + ph - hh}" width="${bw}" height="${hh}" rx="2" fill="#ff44cc" />`;
      bars += `<text x="${cx + bw/2 + 2}" y="${padT + ph - hh - 3}" fill="#ff9ee5" font-size="9" text-anchor="middle">${fmt(vh)}</text>`;
    } else {
      bars += `<text x="${cx + bw/2 + 2}" y="${padT + ph - 4}" fill="#ff5c5c" font-size="8.5" font-weight="600" text-anchor="middle">FAIL</text>`;
    }
    bars += `<text x="${cx}" y="${H - 14}" fill="#b7c6d9" font-size="9.5" text-anchor="middle">${it.label}</text>`;
  }
  let grid = '';
  for (let k = 0; k <= 4; k++) {
    const y = padT + ph * (1 - k / 4);
    const v = vmax * (k / 4);
    const lbl = v >= 1000 ? (v/1000).toFixed(1)+'k' : v.toFixed(0);
    grid += `<line x1="${padL}" y1="${y}" x2="${W - padR}" y2="${y}" stroke="rgba(255,255,255,0.08)" />`;
    grid += `<text x="${padL - 6}" y="${y + 3}" fill="#8ea0b8" font-size="9" text-anchor="end">${lbl}</text>`;
  }
  return `<div class="card" style="padding:8px;">
    <svg viewBox="0 0 ${W} ${H}" style="width:100%;height:auto;display:block;">
      <text x="${padL}" y="15" fill="#e6edf7" font-size="11.5" font-weight="600">${title} (${unit})</text>
      <rect x="${W - 118}" y="6" width="9" height="9" fill="#38bdf8" rx="1"/><text x="${W - 105}" y="14" fill="#8ea0b8" font-size="9.5">BASE</text>
      <rect x="${W - 64}" y="6" width="9" height="9" fill="#ff44cc" rx="1"/><text x="${W - 51}" y="14" fill="#8ea0b8" font-size="9.5">HOP</text>
      ${grid}${bars}
    </svg></div>`;
}

document.getElementById('closeBenchBtn').onclick = () => {
  document.getElementById('benchModal').style.display = 'none';
};

async function openBenchmark(refresh) {
  const modal = document.getElementById('benchModal');
  const sub = document.getElementById('benchSub');
  const charts = document.getElementById('benchCharts');
  const body = document.getElementById('benchBody');
  const planner = document.getElementById('benchPlanner').value;
  modal.style.display = 'block';
  sub.textContent = (refresh ? 'Re-running' : 'Loading') + ' all scenarios (' + planner.toUpperCase() + ')...';
  charts.innerHTML = '';
  body.innerHTML = '';
  try {
    const res = await fetch('/api/benchmark?planner=' + encodeURIComponent(planner) + '&refresh=' + (refresh ? '1' : '0'));
    const data = await res.json();
    const items = data.items || [];
    charts.innerHTML =
      makeBarChart('Runtime', items, 'ms', 'ms') +
      makeBarChart('Objective J (with T)', items, 'J', 'cost') +
      makeBarChart('Snap Integral (no T)', items, 'snap', 'snap') +
      makeBarChart('Flight Horizon T', items, 'T', 's');
    const f = (o, k, d = 1) => (o && o[k] != null) ? Number(o[k]).toFixed(d) : '-';
    body.innerHTML = items.map(it => {
      const spd = (it.base && it.hop && it.hop.ms > 0) ? (it.base.ms / it.hop.ms).toFixed(2) + '×' : '-';
      return `<tr style="cursor:pointer" data-mode="${it.mode}" data-gamma="${it.gamma}">
        <td>${it.label}</td>
        <td>${f(it.base,'ms')}</td><td>${f(it.hop,'ms')}</td><td style="color:var(--accent);font-weight:600">${spd}</td>
        <td>${f(it.base,'J')}</td><td>${f(it.hop,'J')}</td>
        <td>${f(it.base,'T',2)}</td><td>${f(it.hop,'T',2)}</td>
        <td>${f(it.base,'scale',2)}</td><td>${f(it.hop,'scale',2)}</td>
      </tr>`;
    }).join('');
    body.querySelectorAll('tr').forEach(tr => {
      tr.onclick = async () => {
        document.getElementById('modeSel').value = tr.dataset.mode;
        document.getElementById('gammaIn').value = tr.dataset.gamma;
        modal.style.display = 'none';
        loadScenario(false);
      };
    });
    sub.textContent = `${data.cached ? '[cached]' : '[live]'} ${planner.toUpperCase()}: ${items.length} scenarios · Click any row to load in 3D`;
  } catch (err) {
    sub.textContent = 'Error: ' + err;
  }
}
// In-browser Scene Designer (live 3D box/cylinder/window preview + save to .cfg + run).
const edCard = document.getElementById('editorCard');
const edBoxesEl = document.getElementById('edBoxes');
const edCylsEl = document.getElementById('edCyls');
const edWinsEl = document.getElementById('edWins');

function getEditorBoxes() {
  const out = [];
  edBoxesEl.querySelectorAll('input[data-geom]').forEach(inp => {
    const nums = inp.value.trim().split(/\s+/).map(Number);
    if (nums.length >= 6 && nums.every(Number.isFinite))
      out.push({ lo: nums.slice(0,3), hi: nums.slice(3,6), rpy_deg: [nums[6]||0, nums[7]||0, nums[8]||0], color: [0.22, 0.80, 0.55, 0.42] });
  });
  return out;
}
function getEditorCyls() {
  const out = [];
  edCylsEl.querySelectorAll('input[data-geom]').forEach(inp => {
    const nums = inp.value.trim().split(/\s+/).map(Number);
    if (nums.length === 5 && nums.every(Number.isFinite))
      out.push({ x: nums[0], y: nums[1], z0: nums[2], z1: nums[3], r: nums[4], color: [0.95, 0.65, 0.22, 0.62] });
  });
  return out;
}
function getEditorWins() {
  const out = [];
  edWinsEl.querySelectorAll('input[data-geom]').forEach(inp => {
    const nums = inp.value.trim().split(/\s+/).map(Number);
    if (nums.length >= 3 && nums.every(Number.isFinite))
      out.push({ center: nums.slice(0,3), half_w: nums[3] ?? 0.6, half_h: nums[4] ?? 0.6, yaw_deg: nums[5] ?? 0, pitch_deg: nums[6] ?? 0, roll_deg: nums[7] ?? 0 });
  });
  return out;
}
function previewEditorAll() {
  state.boxBufs = getEditorBoxes().map(b => ({ buf: makeBuffer(boxTris(b.lo, b.hi, b.rpy_deg)), color: b.color }));
  state.cylBufs = getEditorCyls().map(c => ({ buf: makeBuffer(cylTris(c)), color: c.color }));
  const wins = getEditorWins();
  state.winWallBufs = wins.map(w => makeBuffer(windowWallTris(w)));
  state.winBufs = wins.map(w => makeBuffer(windowLines(w)));
}
function addEditorRow(container, val, rpyLabels = null) {
  const wrap = document.createElement('div');
  wrap.style.cssText = 'border:1px solid rgba(255,255,255,0.07);border-radius:6px;padding:5px;background:rgba(11,16,25,0.35);';
  const row = document.createElement('div');
  row.style.cssText = 'display:flex;gap:4px;align-items:center;';
  const inp = document.createElement('input');
  inp.dataset.geom = '1';
  inp.value = val;
  inp.style.cssText = 'flex:1;font-family:monospace;font-size:11px;padding:3px 5px;';
  const del = document.createElement('button');
  del.textContent = '×';
  del.style.cssText = 'padding:2px 6px;';
  del.onclick = () => { wrap.remove(); previewEditorAll(); };
  row.appendChild(inp); row.appendChild(del);
  wrap.appendChild(row);

  const sGrid = document.createElement('div');
  sGrid.style.cssText = 'display:flex;flex-direction:column;gap:2px;margin-top:4px;';
  const makeSliderRow = (label, min, max, step, onChange) => {
    const sr = document.createElement('div');
    sr.style.cssText = 'display:flex;align-items:center;gap:4px;font-size:10px;color:var(--muted);';
    const lbl = document.createElement('span');
    lbl.textContent = label;
    lbl.style.cssText = 'width:14px;';
    const sl = document.createElement('input');
    sl.type = 'range'; sl.min = String(min); sl.max = String(max); sl.step = String(step); sl.value = '0';
    sl.style.cssText = 'flex:1;height:12px;';
    const nb = document.createElement('input');
    nb.type = 'number'; nb.step = String(step); nb.value = '0';
    nb.style.cssText = 'width:46px;font-size:10px;padding:1px 3px;';
    sl.oninput = () => { nb.value = sl.value; onChange(); };
    nb.oninput = () => { sl.value = Math.max(min, Math.min(max, Number(nb.value) || 0)); onChange(); };
    sr.appendChild(lbl); sr.appendChild(sl); sr.appendChild(nb);
    sGrid.appendChild(sr);
    return { sl, nb, set(v) { nb.value = Number(v.toFixed(2)); sl.value = Math.max(min, Math.min(max, v)); } };
  };

  if (container === edBoxesEl) {
    // Box: X/Y/Z sliders move center while preserving size; R/P/Y sliders rotate around center.
    let cxS, cyS, czS, angS = [];
    const syncText = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      if (p.length < 6 || p.slice(0, 6).some(v => !Number.isFinite(v))) return;
      const hx = (p[3] - p[0]) / 2, hy = (p[4] - p[1]) / 2, hz = (p[5] - p[2]) / 2;
      const cx = Number(cxS.nb.value) || 0, cy = Number(cyS.nb.value) || 0, cz = Number(czS.nb.value) || 0;
      const out = [cx-hx, cy-hy, cz-hz, cx+hx, cy+hy, cz+hz].map(v => v.toFixed(2).replace(/\.00$/, ''));
      for (const a of angS) out.push(String(Number(a.nb.value) || 0));
      inp.value = out.join(' ');
      previewEditorAll();
    };
    const syncUI = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      if (p.length >= 6 && p.slice(0, 6).every(Number.isFinite)) {
        cxS.set((p[0]+p[3])/2); cyS.set((p[1]+p[4])/2); czS.set((p[2]+p[5])/2);
      }
      for (let i = 0; i < 3; i++) angS[i].set(Number.isFinite(p[6+i]) ? p[6+i] : 0);
      previewEditorAll();
    };
    cxS = makeSliderRow('X', -5, 60, 0.5, syncText);
    cyS = makeSliderRow('Y', -15, 25, 0.5, syncText);
    czS = makeSliderRow('Z', 0, 18, 0.5, syncText);
    for (const lbl of ['R', 'P', 'Y']) angS.push(makeSliderRow(lbl, -180, 180, 1, syncText));
    inp.oninput = syncUI;
    wrap.appendChild(sGrid);
    container.appendChild(wrap);
    syncUI();
  } else if (container === edCylsEl) {
    // Cylinder: X/Y center + radius r sliders.
    let xS, yS, rS;
    const syncText = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      const z0 = Number.isFinite(p[2]) ? p[2] : 0, z1 = Number.isFinite(p[3]) ? p[3] : 12;
      inp.value = [xS.nb.value, yS.nb.value, z0, z1, rS.nb.value].join(' ');
      previewEditorAll();
    };
    const syncUI = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      xS.set(Number.isFinite(p[0]) ? p[0] : 0);
      yS.set(Number.isFinite(p[1]) ? p[1] : 0);
      rS.set(Number.isFinite(p[4]) ? p[4] : 1.5);
      previewEditorAll();
    };
    xS = makeSliderRow('X', -5, 60, 0.5, syncText);
    yS = makeSliderRow('Y', -15, 25, 0.5, syncText);
    rS = makeSliderRow('r', 0.2, 6, 0.1, syncText);
    inp.oninput = syncUI;
    wrap.appendChild(sGrid);
    container.appendChild(wrap);
    syncUI();
  } else if (container === edWinsEl) {
    // Window: X/Y/Z center + Y/P/R rotation sliders.
    let xS, yS, zS, angS = [];
    const syncText = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      const hw = Number.isFinite(p[3]) ? p[3] : 0.8, hh = Number.isFinite(p[4]) ? p[4] : 0.8;
      const out = [xS.nb.value, yS.nb.value, zS.nb.value, hw, hh];
      for (const a of angS) out.push(String(Number(a.nb.value) || 0));
      inp.value = out.join(' ');
      previewEditorAll();
    };
    const syncUI = () => {
      const p = inp.value.trim().split(/\s+/).map(Number);
      xS.set(Number.isFinite(p[0]) ? p[0] : 0);
      yS.set(Number.isFinite(p[1]) ? p[1] : 0);
      zS.set(Number.isFinite(p[2]) ? p[2] : 3);
      for (let i = 0; i < 3; i++) angS[i].set(Number.isFinite(p[5+i]) ? p[5+i] : 0);
      previewEditorAll();
    };
    xS = makeSliderRow('X', -5, 60, 0.5, syncText);
    yS = makeSliderRow('Y', -15, 25, 0.5, syncText);
    zS = makeSliderRow('Z', 0, 18, 0.5, syncText);
    for (const lbl of ['Y', 'P', 'R']) angS.push(makeSliderRow(lbl, -180, 180, 1, syncText));
    inp.oninput = syncUI;
    wrap.appendChild(sGrid);
    container.appendChild(wrap);
    syncUI();
  } else {
    inp.oninput = previewEditorAll;
    container.appendChild(wrap);
    previewEditorAll();
  }
}
document.getElementById('editorBtn').onclick = () => {
  const show = edCard.style.display === 'none';
  edCard.style.display = show ? 'block' : 'none';
  if (show && edBoxesEl.children.length === 0 && edCylsEl.children.length === 0 && edWinsEl.children.length === 0) {
    addEditorRow(edBoxesEl, '10 -4 0 14 4 12 0 15 20', ['R', 'P', 'Y']);
    addEditorRow(edCylsEl, '28 6 0 12 2.2');
    addEditorRow(edWinsEl, '20 3 4 0.8 0.8 0 0 0', ['Y', 'P', 'R']);
    addEditorRow(edWinsEl, '38 7 5 0.8 0.8 15 10 0', ['Y', 'P', 'R']);
  } else if (show) {
    previewEditorAll();
  }
};
document.getElementById('edAddBoxBtn').onclick = () => addEditorRow(edBoxesEl, '15 -2 0 19 6 12 0 0 0', ['R', 'P', 'Y']);
document.getElementById('edAddCylBtn').onclick = () => addEditorRow(edCylsEl, '22 2 0 12 1.8');
document.getElementById('edAddWinBtn').onclick = () => addEditorRow(edWinsEl, '30 4 4 0.8 0.8 0 0 0', ['Y', 'P', 'R']);
document.getElementById('edSaveBtn').onclick = async () => {
  const st = document.getElementById('edStatus');
  const boxes = Array.from(edBoxesEl.querySelectorAll('input[data-geom]')).map(i => i.value.trim()).filter(Boolean);
  const cylinders = Array.from(edCylsEl.querySelectorAll('input[data-geom]')).map(i => i.value.trim()).filter(Boolean);
  const windows = Array.from(edWinsEl.querySelectorAll('input[data-geom]')).map(i => i.value.trim()).filter(Boolean);
  st.textContent = 'Saving & running...';
  try {
    const res = await fetch('/api/save_scene', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        name: document.getElementById('edName').value.trim(),
        start: document.getElementById('edStart').value.trim(),
        goal: document.getElementById('edGoal').value.trim(),
        bounds: document.getElementById('edBounds').value.trim(),
        step: document.getElementById('edStep').value,
        gamma: document.getElementById('edGamma').value,
        boxes, cylinders, windows,
      }),
    });
    const d = await res.json();
    if (!res.ok) { st.textContent = 'Error: ' + (d.error || 'failed'); return; }
    const sel = document.getElementById('modeSel');
    if (!Array.from(sel.options).some(o => o.value === d.mode)) {
      const opt = document.createElement('option');
      opt.value = d.mode;
      opt.textContent = '[custom] ' + d.name;
      sel.appendChild(opt);
    }
    loadPayload(d);
    st.textContent = 'Saved ' + d.name + '.cfg & loaded!';
  } catch (err) {
    st.textContent = 'Error: ' + err;
  }
};

document.getElementById('benchBtn').onclick = () => openBenchmark(false);
document.getElementById('benchRefreshBtn').onclick = () => openBenchmark(true);

let lastTs = performance.now();
function render(ts) {
  const dt = Math.min(0.1, (ts - lastTs) / 1000);
  lastTs = ts;
  if (state.playing) {
    const spd = parseFloat(document.getElementById('speedSel').value);
    state.simTime = (state.simTime + dt * spd) % state.maxTime;
    document.getElementById('timeline').value = Math.round((state.simTime / state.maxTime) * 1000);
  }
  document.getElementById('timeLabel').textContent = `${state.simTime.toFixed(2)} / ${state.maxTime.toFixed(2)} s`;

  const w = canvas.clientWidth, h = canvas.clientHeight;
  const dpr = window.devicePixelRatio || 1;
  if (canvas.width !== Math.round(w*dpr) || canvas.height !== Math.round(h*dpr)) {
    canvas.width = Math.round(w*dpr); canvas.height = Math.round(h*dpr);
  }
  gl.viewport(0, 0, canvas.width, canvas.height);
  gl.clearColor(0.043, 0.063, 0.098, 1);
  gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.enable(gl.DEPTH_TEST);
  gl.enable(gl.BLEND);
  gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);

  const c = state.cam;
  const eye = [
    c.target[0] + c.dist * Math.cos(c.pitch) * Math.cos(c.yaw),
    c.target[1] + c.dist * Math.cos(c.pitch) * Math.sin(c.yaw),
    c.target[2] + c.dist * Math.sin(c.pitch),
  ];
  const vp = M4.mul(M4.persp(45*Math.PI/180, w/Math.max(1,h), 0.1, 400), M4.lookAt(eye, c.target, [0,0,1]));

  // Floor grid.
  drawBuf(gridBuf, gl.LINES, [0.22, 0.30, 0.42, 0.45], 0, vp);
  // Trajectories.
  if (document.getElementById('showBase').checked) drawBuf(state.baseBuf, gl.LINE_STRIP, [0.22, 0.74, 0.97, 0.95], 0, vp);
  if (document.getElementById('showHop').checked) drawBuf(state.hopBuf, gl.LINE_STRIP, [1.0, 0.27, 0.80, 1.0], 0, vp);
  // Windows.
  for (const wb of state.winBufs) drawBuf(wb, gl.LINES, [1.0, 0.25, 0.30, 1.0], 0, vp);
  // Solid/translucent boxes, cylinders, and walls with window cutouts.
  gl.depthMask(false);
  for (const b of state.boxBufs) drawBuf(b.buf, gl.TRIANGLES, b.color, 1, vp);
  for (const cb of state.cylBufs) drawBuf(cb.buf, gl.TRIANGLES, cb.color, 1, vp);
  for (const wwb of state.winWallBufs) drawBuf(wwb, gl.TRIANGLES, [0.85, 0.24, 0.30, 0.18], 1, vp);
  gl.depthMask(true);

  // Quadrotor body & live HUD.
  const follow = document.getElementById('followSel').value;
  const res = follow === 'hop' && state.data.hop && state.data.hop.ok ? state.data.hop : state.data.base;
  const st = sampleAt(res, state.simTime);
  if (st) {
    // True 1:1 physical scale matching Window::radius = 0.25 m, Window::thickness = 0.06 m.
    const model = M4.fromPose(st.p, st.r, st.pi, st.y, 1.0);
    const mvp = M4.mul(vp, model);
    // Solid lit quadrotor body, arms, motors, nose heading indicator, and translucent rotor discs.
    drawBuf(drone.arms, gl.TRIANGLES, [0.22, 0.27, 0.34, 1.0], 1, mvp);
    drawBuf(drone.body, gl.TRIANGLES, [0.85, 0.90, 0.96, 1.0], 1, mvp);
    drawBuf(drone.motors, gl.TRIANGLES, [0.16, 0.20, 0.26, 1.0], 1, mvp);
    drawBuf(drone.nose, gl.TRIANGLES, [1.0, 0.55, 0.12, 1.0], 0, mvp);
    gl.depthMask(false);
    drawBuf(drone.rotors, gl.TRIANGLES, [0.35, 0.85, 1.0, 0.32], 0, mvp);
    gl.depthMask(true);
    // Compact RGB body axes on top for exact roll/pitch/yaw reference.
    drawBuf(drone.axX, gl.LINES, [1, 0.25, 0.25, 0.95], 0, mvp);
    drawBuf(drone.axY, gl.LINES, [0.2, 0.9, 0.35, 0.95], 0, mvp);
    drawBuf(drone.axZ, gl.LINES, [0.25, 0.65, 1, 0.95], 0, mvp);
    const spd = Math.hypot(...st.v), acc = Math.hypot(...st.a);
    const r2d = 180 / Math.PI;
    document.getElementById('hud').innerHTML =
      `<b>${follow.toUpperCase()}</b>  t=${state.simTime.toFixed(2)}s<br>` +
      `pos: (${st.p[0].toFixed(2)}, ${st.p[1].toFixed(2)}, ${st.p[2].toFixed(2)}) m<br>` +
      `|v|=${spd.toFixed(2)} m/s  |a|=${acc.toFixed(2)} m/s²  T=${st.th.toFixed(2)} N<br>` +
      `rpy: (${(st.r*r2d).toFixed(1)}, ${(st.pi*r2d).toFixed(1)}, ${(st.y*r2d).toFixed(1)}) deg`;
  } else {
    document.getElementById('hud').innerHTML = 'No valid trajectory loaded.';
  }
  requestAnimationFrame(render);
}

loadPayload(INITIAL_DATA);
requestAnimationFrame(render);
</script>
</body>
</html>
"""


def _run_summary(binary: str, args: list[str]) -> dict | None:
    """Run planner and return numeric summary metrics only (fast for benchmark charts)."""
    t0 = time.perf_counter()
    proc = subprocess.run([binary, *args], capture_output=True, text=True, timeout=70)
    wall_ms = (time.perf_counter() - t0) * 1000.0
    if proc.returncode != 0:
        return None
    txt = proc.stderr + "\n" + proc.stdout

    def num(pat: str) -> float | None:
        v = _grab(pat, txt)
        return float(v) if v != "-" else None

    if "--pinsat" in args:
        reported_ms = num(r"time = ([0-9.eE+-]+) ms")
        t_val = num(r"T = ([0-9.eE+-]+)")
        j_val = num(r"J = ([0-9.eE+-]+)")
        gamma_val = float(args[args.index("--gamma") + 1]) if "--gamma" in args else 0.0
        snap_val = (j_val - gamma_val * t_val) if (j_val is not None and t_val is not None) else None
        return {
            "ms": reported_ms if reported_ms is not None else wall_ms,
            "T": t_val,
            "J": j_val,
            "snap": snap_val,
            "scale": num(r"scale = ([0-9.eE+-]+)"),
        }
    return {
        "ms": wall_ms,
        "T": num(r"Duration \(s\) = ([0-9.eE+-]+)"),
        "J": num(r"J = ([0-9.eE+-]+)"),
        "snap": num(r"snap = ([0-9.eE+-]+)"),
        "scale": num(r"initial time scale = ([0-9.eE+-]+)"),
    }


BENCHMARK_SCENARIOS = [
    ("window g100",     "--window",    100),
    ("oblique g1000",   "--oblique",   1000),
    ("course g10",      "--course",    10),
    ("course g100",     "--course",    100),
    ("cluttered g100",  "--cluttered", 100),
    ("cluttered g1000", "--cluttered", 1000),
]


CACHE_DIR = Path(__file__).resolve().parents[1] / "build-2d" / "viewer_cache"


def _read_cache(name: str) -> dict | None:
    p = CACHE_DIR / name
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def _write_cache(name: str, data: dict) -> None:
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        (CACHE_DIR / name).write_text(json.dumps(data), encoding="utf-8")
    except Exception:
        pass


def build_benchmark(binary: str, planner: str = "pinsat", threads: int = 8, refresh: bool = False) -> dict:
    cache_name = f"benchmark_{planner}_{threads}t.json"
    if not refresh:
        cached = _read_cache(cache_name)
        if cached is not None:
            cached["cached"] = True
            return cached
    extra_p = ["--pinsat", "--threads", str(threads)] if planner == "pinsat" else []
    items = []
    for cfg in discover_custom_scenes():
        common_args = ["--config", cfg["path"], "--gamma", str(cfg["gamma"])] + extra_p
        base_args = common_args + ["--ipopt-joint", "--timeout", "60"]
        hop_args = common_args + ["--hop-time"]
        items.append({
            "label": cfg["name"].replace("scene_", ""),
            "mode": "cfg:" + cfg["path"],
            "gamma": cfg["gamma"],
            "base": _run_summary(binary, base_args),
            "hop": _run_summary(binary, hop_args),
        })
    result = {"planner": planner, "items": items, "cached": False}
    _write_cache(cache_name, result)
    return result


def build_payload(binary: str, mode: str, gamma: float, refresh: bool = False) -> dict:
    if mode.startswith("cfg:"):
        cfg_path = mode[4:]
        safe_mode = "cfg_" + Path(cfg_path).stem
        common_args = ["--config", cfg_path, "--pinsat", "--threads", "8", "--dump-csv", "--gamma", str(gamma)]
    else:
        safe_mode = (mode or "default").lstrip("-")
        common_args = ([mode] if mode else []) + (["--gamma", str(gamma)] if gamma > 0 else [])
    cache_name = f"run_{safe_mode}_g{gamma:g}_ipopt.json"
    if not refresh:
        cached = _read_cache(cache_name)
        if cached is not None:
            cached["cached"] = True
            return cached
    base_args = common_args + ["--ipopt-joint", "--timeout", "60"]
    hop_args = common_args + ["--hop-time"]
    payload = {
        "mode": mode,
        "gamma": gamma,
        "scene": build_scene(common_args),
        "base": run_planner(binary, base_args),
        "hop": run_planner(binary, hop_args),
        "cached": False,
    }
    _write_cache(cache_name, payload)
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description="Serve zero-dependency WebGL2 3D viewer for hop-pinsat.")
    parser.add_argument("--binary", default="./build-2d/run_insat_nav_3d")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8100)
    parser.add_argument("mode_args", nargs=argparse.REMAINDER,
                        help="Initial flags for run_insat_nav_3d (after --)")
    args = parser.parse_args()

    margs = args.mode_args[1:] if args.mode_args and args.mode_args[0] == "--" else args.mode_args
    custom_scenes = discover_custom_scenes()
    default_cfg = next((c for c in custom_scenes if c["name"] == "scene_gauntlet"), custom_scenes[0] if custom_scenes else None)
    if "--config" in margs:
        cfg_p = margs[margs.index("--config") + 1]
        mode = "cfg:" + cfg_p
    elif default_cfg is not None:
        mode = "cfg:" + default_cfg["path"]
    else:
        mode = "--course"
    gamma = default_cfg["gamma"] if default_cfg is not None else 100.0
    if "--gamma" in margs:
        idx = margs.index("--gamma")
        if idx + 1 < len(margs):
            gamma = float(margs[idx + 1])

    print(f"Running initial scenario: {mode} (gamma={gamma}) ...")
    initial_payload = build_payload(args.binary, mode, gamma)
    custom_opts = "".join(
        f'<option value="cfg:{c["path"]}">{c["name"].replace("scene_", "")}</option>'
        for c in custom_scenes
    )
    html_bytes = (
        HTML_PAGE
        .replace("__CUSTOM_OPTIONS__", custom_opts)
        .replace("__INITIAL_DATA__", json.dumps(initial_payload))
        .encode("utf-8")
    )

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *a):
            pass

        def do_POST(self):
            parsed = urlparse(self.path)
            if parsed.path != "/api/save_scene":
                self.send_response(404)
                self.end_headers()
                return
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length).decode("utf-8")
            req = json.loads(raw)
            name = re.sub(r"[^a-zA-Z0-9_-]+", "_", req.get("name", "my_scene")).strip("_") or "my_scene"
            gamma = float(req.get("gamma", 100) or 100)
            step = float(req.get("step", 4) or 4)
            lines = [
                f"# Custom scene created in browser: {name}",
                "scenario = custom",
                "planner = pinsat",
                "threads = 8",
                "hop_time = false",
                f"gamma = {gamma:g}",
                f"start = {req.get('start', '0 0 2')}",
                f"goal = {req.get('goal', '50 10 6')}",
                f"bounds = {req.get('bounds', '-2 55 -10 18 0 16')}",
                f"step = {step:g}",
            ]
            for b in req.get("boxes", []):
                nums = [float(v) for v in str(b).split()]
                if len(nums) >= 6:
                    lines.append("box = " + " ".join(f"{v:g}" for v in nums[:9]))
            for c in req.get("cylinders", []):
                nums = [float(v) for v in str(c).split()]
                if len(nums) == 5:
                    lines.append("cylinder = " + " ".join(f"{v:g}" for v in nums))
            for w in req.get("windows", []):
                nums = [float(v) for v in str(w).split()]
                if len(nums) >= 3:
                    lines.append("window = " + " ".join(f"{v:g}" for v in nums[:8]))
            CONFIGS_DIR.mkdir(parents=True, exist_ok=True)
            cfg_path = CONFIGS_DIR / f"{name}.cfg"
            cfg_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            mode = "cfg:" + str(cfg_path)
            payload = build_payload(args.binary, mode, gamma, refresh=True)
            payload["name"] = name
            body = json.dumps(payload).encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            parsed = urlparse(self.path)
            if parsed.path == "/":
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(html_bytes)))
                self.end_headers()
                self.wfile.write(html_bytes)
                return
            if parsed.path == "/api/benchmark":
                qs = parse_qs(parsed.query)
                req_planner = qs.get("planner", ["pinsat"])[0]
                req_refresh = qs.get("refresh", ["0"])[0] == "1"
                payload = build_benchmark(args.binary, req_planner, refresh=req_refresh)
                body = json.dumps(payload).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            if parsed.path == "/api/run":
                qs = parse_qs(parsed.query)
                req_mode = qs.get("mode", [""])[0]
                req_gamma = float(qs.get("gamma", ["100"])[0] or "100")
                req_refresh = qs.get("refresh", ["0"])[0] == "1"
                payload = build_payload(args.binary, req_mode, req_gamma, refresh=req_refresh)
                body = json.dumps(payload).encode("utf-8")
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            self.send_response(404)
            self.end_headers()

    server = ThreadingHTTPServer((args.host, args.port), Handler)
    print(f"3D Flight Viewer listening on http://{args.host}:{args.port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")


if __name__ == "__main__":
    main()
