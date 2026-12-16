#!/usr/bin/env python3
"""Subtract microtubule lattice from cryo-ET tilt images, using 3D filament traces.

For every tomogram with a filament .star file (from `easymode pick --filament`):
  1. load the 3D filament traces
  2. project them into every tilt image            (WarpTools ts_eval_model)
  3. fit a smooth curve to each projected filament (multi-curve-fitting)
  4. average the 41 A repeat along each curve and subtract it from the image
                                                   (tubulin-lattice-subtraction)
Run from the Warp project directory. Input frame averages are never modified.
"""
import argparse
import subprocess
import sys
import tempfile
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import mrcfile
import numpy as np
import pandas as pd
import starfile
from scipy.ndimage import zoom

EXTERNAL = Path(__file__).resolve().parent / "external"
CURVE_FIT = EXTERNAL / "multi-curve-fitting/bin/mcurve_fitting_2D.py"
SUBTRACT = EXTERNAL / "tubulin-lattice-subtraction/bin/mrc_2d_curve_weaken"
MASK = EXTERNAL / "tubulin-lattice-subtraction/CommonMasks/MT-250A_mask_angpix1A_box400X40.mrc"

REPEAT = 41       # A, tubulin monomer repeat along the filament
MIN_POINTS = 5    # shortest filament (in trace points) worth fitting


def load_filaments(coords_star, segmentation, min_radius):
    """Read traces as (xyz in A relative to the tomogram centre, filament index per point)."""
    df = starfile.read(coords_star)

    # Two touching microtubules can be traced as one, with a sharp kink where they meet.
    # Drop the kink and treat what is left on either side as separate filaments.
    kink = df["aisRadiusOfCurvature"] < min_radius
    new_filament = df["aisFilamentID"] != df["aisFilamentID"].shift()
    df["filament"] = (kink | new_filament).cumsum()
    df = df[~kink]
    df = df[df.groupby("filament")["filament"].transform("size") >= MIN_POINTS]

    with mrcfile.open(segmentation, header_only=True) as mrc:
        centre = np.array([mrc.header.nx, mrc.header.ny, mrc.header.nz]) / 2
        apix = float(mrc.voxel_size.x)
    xyz = df[["rlnCoordinateX", "rlnCoordinateY", "rlnCoordinateZ"]].to_numpy()
    return (xyz - centre) * apix, df["filament"].to_numpy()


def project(xyz, tomo, settings, tomostar_dir, tmp):
    """Project 3D points into every tilt. Returns the tilt table and the projected points."""
    columns = [f"tomoCenteredCoordinate{axis}Angst" for axis in "XYZ"]
    starfile.write(pd.DataFrame(xyz, columns=columns), tmp / "points.star")
    subprocess.run(["WarpTools", "ts_eval_model",
                    "--settings", settings,
                    "--input_data", f"{tomostar_dir}/{tomo}.tomostar",
                    "--input_star", tmp / "points.star",
                    "--output", tmp], check=True, stdout=subprocess.DEVNULL)
    result = starfile.read(tmp / f"{tomo}.star")
    return result["tilts"], result["mappings"]


def fit_curves(points, filament, apix, tmp):
    """Fit each filament in one tilt image. Returns rows of (x, y, psi, curve id), in pixels."""
    inputs = []
    for i in np.unique(filament):
        np.savetxt(tmp / f"filament_{i:04d}.txt", points[filament == i], fmt="%.3f")
        inputs.append(f"filament_{i:04d}.txt")
    # stderr is hidden: the fitter prints a harmless polyfit warning for nearly every filament
    subprocess.run([sys.executable, CURVE_FIT,
                    "--pixel_size_ang", str(apix),
                    "--sample_step_ang", str(REPEAT),
                    "--poly_expon", "3",
                    "--min_number_seed", "3",
                    "--min_number_growth", "2",
                    "--max_seed_fitting_error", "2",
                    "--max_angle_change_per_4nm", "20",
                    *inputs], check=True, cwd=tmp, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    curves, n_curves = [], 0
    for name in inputs:
        fitted = tmp / name.replace(".txt", "_resam_Zscore.txt")
        if fitted.stat().st_size == 0:
            continue
        curve = np.loadtxt(fitted, ndmin=2)
        curve[:, 3] += n_curves   # the fitter numbers curves from 0 in every file
        n_curves = curve[:, 3].max() + 1
        curves.append(curve)
    return np.concatenate(curves) if curves else np.empty((0, 4))


def subtract(image, curves, mask, tmp):
    """Run the subtraction program on one image. It only reads float32 .mrc files."""
    mrcfile.write(tmp / "image.mrc", image.astype(np.float32), overwrite=True)
    mrcfile.write(tmp / "mask.mrc", mask, overwrite=True)
    np.savetxt(tmp / "curves.txt", curves, fmt="%.3f %.3f %.3f %d")
    subprocess.run([SUBTRACT, "image.mrc", "mask.mrc", "curves.txt", "0"],   # 0 = subtract fully
                   check=True, cwd=tmp, stdout=subprocess.DEVNULL)
    return mrcfile.read(tmp / "image_sub.mrc").astype(image.dtype)


def process_tomogram(coords_star, args):
    segmentation = args.segmentations / coords_star.name.replace("_coords.star", ".mrc")
    tomo = segmentation.name.split("__")[0].rsplit("_", 1)[0]   # <tomo>_10.00Apx__microtubule.mrc
    xyz, filament = load_filaments(coords_star, segmentation, args.min_radius)
    if len(xyz) == 0:
        return f"{tomo}: no usable filaments"

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        tilts, mappings = project(xyz, tomo, args.settings, args.tomostar, tmp)
        n_subtracted = 0
        for tilt in tilts.itertuples():
            name = Path(tilt.imageName).stem + ".mrc"
            with mrcfile.open(args.frames / name) as mrc:
                image, apix = mrc.data.copy(), float(mrc.voxel_size.x)

            # A relative to the image centre -> pixels
            points = mappings[mappings["tiltID"] == tilt.tiltID].sort_values("pointID")
            xy = points[["centeredCoordinateXAngst", "centeredCoordinateYAngst"]].to_numpy()
            size = np.array([image.shape[1], image.shape[0]])
            curves = fit_curves(xy / apix + size / 2, filament, apix, tmp)
            curves = curves[((curves[:, :2] >= 0) & (curves[:, :2] < size)).all(axis=1)]
            if len(curves) == 0:
                continue

            mask = zoom(mrcfile.read(args.mask), 1 / apix, order=1).astype(np.float32)
            mrcfile.write(args.output / name, subtract(image, curves, mask, tmp),
                          voxel_size=apix, overwrite=True)
            n_subtracted += 1
    return f"{tomo}: {len(np.unique(filament))} filaments, {n_subtracted}/{len(tilts)} tilts subtracted"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--coords", type=Path, default="coordinates/microtubule", help="output of easymode pick --filament")
    p.add_argument("--segmentations", type=Path, default="segmented", help="output of easymode segment")
    p.add_argument("--settings", type=Path, default="warp_tiltseries.settings")
    p.add_argument("--tomostar", type=Path, default="tomostar")
    p.add_argument("--frames", type=Path, default="warp_frameseries/average", help="original frame averages")
    p.add_argument("--output", type=Path, default="warp_frameseries/average_mt_subtracted")
    p.add_argument("--mask", type=Path, default=MASK, help="1 A/px filament mask (default: 250 A microtubule singlet)")
    p.add_argument("--min_radius", type=float, default=1000, help="split filaments where they bend tighter than this (A)")
    p.add_argument("--workers", type=int, default=4, help="tomograms to process in parallel")
    args = p.parse_args()

    if args.output.resolve() == args.frames.resolve():
        sys.exit("--output must differ from --frames")
    args.output.mkdir(parents=True, exist_ok=True)

    jobs = sorted(args.coords.glob("*_coords.star"))
    print(f"{len(jobs)} tomograms with filaments")
    with Pool(args.workers) as pool:
        for message in pool.imap_unordered(partial(process_tomogram, args=args), jobs):
            print(message, flush=True)


if __name__ == "__main__":
    main()
