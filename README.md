# mt-subtract

Subtract the microtubule lattice from cryo-ET tilt images, so that what is bound to or inside
the microtubules can be averaged without the lattice dominating the alignment.

Lattice subtraction is an established single-particle trick that needs 2D filament coordinates
in every image. In tomography we get those by tracing the filaments once in 3D and projecting the
traces into the tilt images:

    tomogram -> segment -> trace filaments -> project into tilt images -> subtract -> reconstruct

The subtraction itself is done by Pengxin Chai's
[multi-curve-fitting](https://github.com/PengxinChai/multi-curve-fitting) and
[tubulin-lattice-subtraction](https://github.com/PengxinChai/tubulin-lattice-subtraction)
([paper](https://www.biorxiv.org/content/10.1101/2022.08.17.504273v1)). `mt_subtract.py` is the
glue between those and Warp.

![Original tomogram, subtracted signal, and tomogram with the microtubules subtracted](mt_subtraction.webp)

*Left: original tomogram. Middle: what was subtracted. Right: the result. Densities inside the
microtubules stay behind.*

## Install

```bash
git clone --recursive https://github.com/mgflast/mt-subtract
pip install easymode numpy scipy pandas mrcfile starfile
chmod +x mt-subtract/external/tubulin-lattice-subtraction/bin/mrc_2d_curve_weaken
```

`WarpTools` must be on your `PATH`.

## Use

Run everything from the Warp project directory, with tomograms already reconstructed.

```bash
# 1. segment microtubules in the tomograms
easymode segment microtubule --data warp_tiltseries/reconstruction --output segmented

# 2. trace them: one .star file per tomogram, a point every 50 A
easymode pick microtubule --data segmented --output coordinates/microtubule --filament --spacing 50

# 3. project the traces into the tilt images and subtract
cp -r warp_frameseries/average warp_frameseries/average_mt_subtracted
python /path/to/mt-subtract/mt_subtract.py

# 4. make Warp use the subtracted images, and reconstruct
mv warp_frameseries/average warp_frameseries/average_original
mv warp_frameseries/average_mt_subtracted warp_frameseries/average
WarpTools ts_reconstruct --settings warp_tiltseries.settings --input_data tomostar/*.tomostar \
    --output_processing warp_tiltseries_mt_subtracted --input_processing warp_tiltseries \
    --input_norawdata --angpix 10
```

The `cp` in step 3 matters: the script only writes images it subtracted something from, and Warp
needs the complete set. Swap the directories back before running step 3 again, or you will
subtract twice.

## Options

| | default | |
|---|---|---|
| `--coords` | `coordinates/microtubule` | output of `easymode pick --filament` |
| `--segmentations` | `segmented` | output of `easymode segment` (read for tomogram size and pixel size) |
| `--settings` | `warp_tiltseries.settings` | |
| `--tomostar` | `tomostar` | |
| `--frames` | `warp_frameseries/average` | original frame averages, never modified |
| `--output` | `warp_frameseries/average_mt_subtracted` | |
| `--mask` | 250 A singlet | filament mask at 1 A/px; its width sets the width that is subtracted |
| `--min_radius` | 1000 | split filaments where they bend tighter than this (A): usually two touching microtubules traced as one |
| `--workers` | 4 | tomograms in parallel |

## Good to know

- Only traced microtubules are subtracted, and only along the traced length. Discard particles
  that are not close to a trace.
- Look at a few subtracted images before processing everything.
- The lattice is averaged with a fixed 41 A step in every tilt image. For a microtubule that is
  inclined with respect to the image plane the projected repeat is shorter, so subtraction is
  less exact there.
