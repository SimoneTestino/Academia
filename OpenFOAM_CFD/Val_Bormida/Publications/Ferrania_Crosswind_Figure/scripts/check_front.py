"""Check the front elevation in the rendered geometry and the CFD projection."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.interpolate import RegularGridInterpolator


def inspect(image_file, scene_dir, field_file, render_record=None):
    camera = json.loads((scene_dir / "camera.json").read_text())
    render = json.loads((render_record or image_file.with_suffix(".json")).read_text())
    for path, key in [(image_file, "image_sha256"), (field_file, "field_sha256")]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != render[key]:
            raise ValueError(f"{key} mismatch")
    angle = np.deg2rad(-18)
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0],
                         [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
    forward = np.asarray(camera["forward"])
    facing = (rotation @ [0, -1, 0])[:2]
    azimuth_error = np.rad2deg(np.arccos(np.clip(-forward[:2] @ facing /
                                                   np.linalg.norm(forward[:2]), -1, 1)))
    if azimuth_error > 0.1:
        raise ValueError("Camera is not facing the reception bays")
    origin = np.asarray(camera["origin_camera"])
    width, height = camera["width_px"], camera["height_px"]
    focal_px = np.linalg.norm(np.asarray(camera["target"]) - origin) * width / camera["width_m"]

    def project(xyz):
        vec = xyz - origin
        return np.column_stack((width / 2 + (vec @ camera["right"]) / (vec @ forward) * focal_px,
                                height / 2 - (vec @ camera["up"]) / (vec @ forward) * focal_px))

    doors = np.array([rotation @ [x, -22.75, 4.0] for x in [65, 74.9, 84.8]])
    door_pixels = project(doors)
    with np.load(scene_dir / "occlusion.npz") as depth:
        at_surface = RegularGridInterpolator((depth["y"], depth["x"]), depth["depth"])
        residuals = at_surface(door_pixels[:, ::-1]) - np.linalg.norm(doors - origin, axis=1)
    if (np.max(np.abs(residuals)) >= 1.25 or np.ptp(door_pixels[:, 1]) >= 0.02 or
            min(np.diff(door_pixels[:, 0])) <= 20):
        raise ValueError("The camera cannot see all three doors in front elevation")
    # These are the four surveyed-scene coordinates of the illustrative asphalt pad.
    corners = project(np.array([[x, y, 0.24] for x in [-46, 96] for y in [-46, 30]]))
    clearances = np.concatenate((corners[:, 0], width - corners[:, 0],
                                 corners[:, 1], height - corners[:, 1]))
    rgb = np.asarray(Image.open(image_file), dtype=float)
    r, g, b = np.moveaxis(rgb, 2, 0)
    red = (r - g > 30) & (r - b > 20)
    if (render["registration_error_px"] >= 0.1 or render["outlet_max_screen_v"] >= 0
            or red.sum() <= 0.02 * red.size or red[0].sum() <= 20):
        raise ValueError("The projected tracer is clipped or misregistered")
    if image_file.stem == "front-wide" and np.min(clearances) < 20:
        raise ValueError("The wider camera must leave a clear margin around the entire yard")
    return {"image": image_file.name, "source_field_sha256": render["field_sha256"],
            "camera_azimuth_error_to_door_facing_deg": float(azimuth_error),
            "horizontal_field_at_focus_m": round(camera["width_m"], 3),
            "three_door_centres_image_px": door_pixels.round(2).tolist(),
            "door_depth_residual_m": residuals.round(3).tolist(),
            "outer_yard_corners_image_px": corners.round(2).tolist(),
            "minimum_yard_clearance_px": round(float(np.min(clearances)), 2),
            "outlet_max_normalised_y": render["outlet_max_screen_v"],
            "stack_registration_error_px": render["registration_error_px"],
            "printed_burgundy_pixels": int(red.sum()),
            "burgundy_pixels_on_top_border": int(red[0].sum())}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image", type=Path)
    parser.add_argument("scene", type=Path)
    parser.add_argument("field", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--render-record", type=Path, help="Camera render record, if stored separately from the image")
    args = parser.parse_args()
    args.receipt.write_text(json.dumps(inspect(args.image, args.scene, args.field, args.render_record), indent=2) + "\n")
