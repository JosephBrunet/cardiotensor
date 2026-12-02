# Explore the heart and vectors in a browser

`cardio-explore-web` starts a local Neuroglancer webpage with three orthogonal
slices and a 3D view. By default it streams the public LADAF-2021-17 complete heart
at 8.01 µm, using the OME-Zarr resolution pyramid as you zoom. The entire image
volume is never downloaded into Python memory.

## Start the viewer

From this repository, install just the browser viewer dependencies and run the
script directly. This avoids requiring Cardiotensor's desktop GUI dependencies:

```bash
python -m pip install 'neuroglancer>=2.41.2,<3' 'zarr>=3,<4' numpy
python src/cardiotensor/scripts/explore_web.py --open
```

For an installed Cardiotensor package, install the optional extra and use the CLI:

```bash
python -m pip install -e '.[web]'
cardio-explore-web --open
```

Keep the Python process running and open the URL it prints. Internet access is
needed to read the public image chunks. The local Neuroglancer client is bundled
with its Python package; no Node.js build is needed.

## Overlay computed vectors

Pass your existing vector output. Vectors are displayed as centred, unoriented
segments because eigenvectors represent an axis: `v` and `-v` are equivalent.
RGB encodes the absolute XYZ direction (red X, green Y, blue Z).

```bash
cardio-explore-web --vectors /path/to/output/eigen_vec.ome.zarr --open
```

The loader also accepts older `eigen_vec.zarr` stores, a completed binned subgroup
such as `eigen_vec.ome.zarr/bin8`, or a directory of
`eigen_vec_000000.npy` slices. Numeric NPY slice indices preserve their original
Z positions, including gaps. Zarr slices marked incomplete are skipped.
Vectors must be stored as `(3, Z, Y, X)` with components `(x, y, z)`.
No vector computation is performed by the viewer.

Only a neighbourhood around the view centre is read: by default a cube of 128
vector voxels per side, sampled every eight voxels. At most 10,000 candidates
are read per refresh. The sampling stride increases automatically to respect
that limit. Reads use Zarr windows or memory-mapped NPY slices, rather than loading
the whole vector field. Zarr still decompresses the storage chunks touched by
these windows. Prefer an existing binned subgroup for a larger overview:

```bash
cardio-explore-web \
  --vectors /path/to/output/eigen_vec.ome.zarr/bin8 \
  --roi-size 128 --stride 4 --vector-length-um 256.32
```

The initial position is the vector volume centre when vectors are supplied.
Use `--position X Y Z` to start at a specific location in level-0 image voxel
coordinates. After moving elsewhere, press `V` to replace the vector overlay
with vectors around the new view centre. This explicit refresh keeps navigation
responsive and makes disk reads predictable.

## Browser controls

Place the pointer over an image or 3D panel for keyboard shortcuts.

| Control | Action |
| --- | --- |
| Drag in a slice panel | Pan |
| Mouse wheel in a slice panel | Move through slices |
| Ctrl + mouse wheel | Zoom |
| Drag in the 3D panel | Rotate |
| `V` | Refresh vectors around the view centre |
| `[` / `]` | Make vector sampling sparser / denser |
| `,` / `.` | Shorten / lengthen vector segments |
| Ctrl + `S` | Save the view to `cardiotensor-view.json` on the server |
| Click a layer tab | Show image contrast or vector width/opacity controls |
| Click a layer's visibility checkbox | Show/hide that layer |

Restore the position, layout, layer visibility, and shader controls:

```bash
cardio-explore-web --vectors /path/to/eigen_vec.ome.zarr \
  --state-file cardiotensor-view.json
```

Supply the same image and vector paths when restoring. Vector glyphs are loaded
again using the current CLI sampling settings. Use `--save-state PATH` to choose
the JSON destination. Browser URLs depend on the running Python process and are
not a permanent hosted webpage.

## Align a cropped or resampled vector grid

OME metadata supplies spacing and bin-centre offsets for Cardiotensor Zarr
outputs. Without OME metadata the default assumes the same spacing and first
voxel centre as the image. Unitless Cardiotensor OME scales are interpreted in
level-0 image voxels. Physical OME translations are interpreted relative to the
level-0 image's first voxel centre, matching Cardiotensor's binning metadata.

Override the geometry when vectors came from a cropped or independently
resampled volume:

```bash
cardio-explore-web --vectors /path/to/eigen_vec \
  --vector-spacing-um 16.02 16.02 16.02 \
  --vector-origin-um 8014.005 4009.005 2407.005
```

Spacing and origin are always ordered **X Y Z**. The origin is the physical
position in micrometers of vector voxel `(0, 0, 0)`'s centre. For an unbinned crop
starting at image indices `(1000, 500, 300)`, the example origin is the image's
`(4.005, 4.005, 4.005)` µm translation plus those indices times `8.01` µm.
For NPY slices with global Z indices in their filenames, do not add that global
Z offset again. The loader cannot infer registrations, rotations, or crop offsets
that were not saved in metadata; adjust these before interpreting the overlay.

## Run on an ESRF machine over SSH

On the remote machine:

```bash
cardio-explore-web --vectors /path/to/eigen_vec.ome.zarr --port 8080
```

On your laptop:

```bash
ssh -N -L 8080:127.0.0.1:8080 your-user@your-esrf-host
```

Open the **complete** printed URL (including `/v/.../`) in your laptop browser.
The browser reads public image data directly from Google Cloud; the SSH tunnel
carries the local viewer session and vector annotations. The default server
binds to loopback. Stop the viewer with Ctrl+C.

A different public OME-Zarr image can be selected with `--image 'zarr://gs://…/'`
or an HTTP(S) URL. The image must have exactly three spatial axes with physical
units. Run `cardio-explore-web --help` for all options.
