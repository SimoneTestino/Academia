"""Render a depth-aware two-range optical transfer without extending the CFD data."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.interpolate import RegularGridInterpolator

from crosswind_volume import integrate, frame
from physical_field import cartesian_field

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("--scene", type=Path, default=ROOT / "build/balanced")
    parser.add_argument("--out", type=Path, default=ROOT / "build/balanced.jpg")
    parser.add_argument("--step", type=float, default=0.55)
    parser.add_argument("--shell", type=float, default=0.001)
    parser.add_argument("--core", type=float, default=0.055)
    parser.add_argument("--shell-gain", type=float, default=0.35)
    parser.add_argument("--shell-power", type=float, default=0.65)
    parser.add_argument("--core-gain", type=float, default=1.65)
    parser.add_argument(
        "--exit-edge",
        choices=("right", "top"),
        default="right",
        help="Image edge the computed plume crosses in this projection",
    )
    args = parser.parse_args()
    axes, c = cartesian_field(args.field)
    cam = json.loads((args.scene / "camera.json").read_text())
    depth = np.load(args.scene / "occlusion.npz")
    project, _, _ = frame(cam, 35)
    shell, st = integrate(
        axes, c, cam, depth, args.shell, 35, args.step, args.shell_gain, args.shell_power
    )
    core, _ = integrate(axes, c, cam, depth, args.core, 35, args.step, args.core_gain, 0.85)
    h, w = shell.shape
    borders = {"top": shell[0], "bottom": shell[-1], "left": shell[:, 0], "right": shell[:, -1]}
    if any(values.max() > 0.02 for name, values in borders.items() if name != args.exit_edge):
        raise ValueError(f"Displayed plume reaches an edge other than {args.exit_edge}")
    iz, iy = np.where(c[:, :, -1] > args.shell)
    visible_end = project(
        np.column_stack((np.full(len(iy), axes[0][-1]), axes[1][iy], axes[2][iz]))
    )
    # Outflow cells must lie behind the crop for every admitted camera.
    if len(visible_end):
        clearance = (
            visible_end[:, 0].min() - w if args.exit_edge == "right" else -visible_end[:, 1].max()
        )
        if clearance < 2:
            raise ValueError(
                f"Numerical outflow could truncate the plume inside the image ({clearance:.1f} px)"
            )
    im = Image.open(args.scene / "architecture.png").convert("RGBA")
    background = np.array(
        Image.alpha_composite(Image.new("RGBA", im.size, "white"), im).convert("L")
    )
    b = np.interp(
        background,
        [0, 48, 90, 120, 145, 165, 190, 213, 234, 255],
        [0, 34, 60, 83, 113, 145, 190, 223, 246, 255],
    )
    yy, xx = np.meshgrid(np.arange(h), np.arange(w), indexing="ij")
    opaque_depth = RegularGridInterpolator(
        (depth["y"], depth["x"]), depth["depth"], bounds_error=False, fill_value=3500
    )((yy, xx))
    source_distance = np.linalg.norm(np.array(cam["origin_camera"]) - np.array([0, 0, 60]))
    # Aerial perspective makes distant terrain quieter. Plant and foreground retain contrast.
    d = np.clip((opaque_depth - source_distance - 15) / 230, 0, 1)
    haze = 0.46 * d * d * (3 - 2 * d)
    b = b * (1 - haze) + 255 * haze
    base = np.repeat(b[:, :, None], 3, axis=2)
    soft = np.array([184, 57, 79])
    centre = np.array([116, 15, 39])
    rgb = base * (1 - shell[:, :, None]) + soft * shell[:, :, None]
    rgb = rgb * (1 - core[:, :, None]) + centre * core[:, :, None]
    Image.fromarray(rgb.clip(0, 255).astype("u1")).save(
        args.out, quality=95, subsampling=0, dpi=(450, 450), optimize=True
    )
    stats = dict(
        field_sha256=hashlib.sha256(args.field.read_bytes()).hexdigest(),
        image_sha256=hashlib.sha256(args.out.read_bytes()).hexdigest(),
        cutoff_C_over_Cin=args.shell,
        core_cutoff_C_over_Cin=args.core,
        shell_power=args.shell_power,
        core_power=0.85,
        shell_gain=args.shell_gain,
        core_gain=args.core_gain,
        ray_step_m=args.step,
        azimuth_degrees=35,
        outlet_min_screen_u=float(np.min(visible_end[:, 0]) / w) if len(visible_end) else None,
        visible_px_above_3_5pct=int((shell > 0.035).sum()),
        shell_max_alpha=float(shell.max()),
        core_max_alpha=float(core.max()),
        native_visible_extent_m=st["native_visible_extent_m"],
        registration_error_px=st["registration_error_px"],
        crop="Right edge is inside the supported CFD domain. The plume continues downwind.",
    )
    if args.exit_edge == "top":
        stats["outlet_max_screen_v"] = float(visible_end[:, 1].max() / h)
        stats["crop"] = (
            "The downwind tracer crosses the top edge before reaching the numerical outlet."
        )
    args.out.with_suffix(".json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
