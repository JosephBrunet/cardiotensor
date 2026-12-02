#!/usr/bin/env python3
"""Stream an OME-Zarr image and inspect local Cardiotensor vectors in a browser.

May also be run directly, without installing Cardiotensor's desktop dependencies:
    python src/cardiotensor/scripts/explore_web.py --vectors /path/eigen_vec.ome.zarr
"""

from __future__ import annotations

import argparse
import html
import json
import math
import re
import threading
import webbrowser
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

import numpy as np

DEFAULT_IMAGE = (
    "zarr://gs://ucl-hip-ct-35a68e99feaae8932b1d44da0358940b/"
    "LADAF-2021-17/heart/8.01um_complete-organ_bm18.ome.zarr/"
)
UNIT_TO_UM = {"meter": 1e6, "millimeter": 1e3, "micrometer": 1, "nanometer": 1e-3}
IMAGE_SHADER = """
#uicontrol invlerp contrast(range=[0, 65535], window=[0, 65535])
void main() { emitGrayscale(contrast()); }
"""
VECTOR_SHADER = """
#uicontrol float width slider(min=1, max=8, default=2)
#uicontrol float opacity slider(min=0, max=1, default=1)
void main() {
  setColor(vec4(prop_red(), prop_green(), prop_blue(), opacity));
  setLineWidth(width);
  setEndpointMarkerSize(0.0);
}
"""


def normalize_image_url(value: str) -> tuple[str, str]:
    """Return the Neuroglancer source and public HTTP metadata URL."""
    value = html.unescape(value).replace("\\", "").strip()
    if value.startswith("zarr://"):
        value = value[len("zarr://") :]
    if value.startswith("gs://"):
        value = "https://storage.googleapis.com/" + value[len("gs://") :]
    if not value.startswith(("https://", "http://")):
        raise ValueError("--image must be a public gs:// or HTTP(S) OME-Zarr URL")
    value = value.rstrip("/") + "/"
    return "zarr://" + value, value


def read_json(url: str) -> dict:
    with urlopen(url, timeout=30) as response:
        return json.load(response)


def multiscale(attrs: dict) -> dict:
    scales = attrs.get("ome", {}).get("multiscales") or attrs.get("multiscales")
    if not scales:
        raise ValueError("No OME-NGFF multiscales metadata found")
    return scales[0]


def affine_xyz(metadata: dict, dataset: dict) -> tuple[np.ndarray, np.ndarray]:
    """Compose NGFF scale/translation transforms, returning XYZ micrometers."""
    axes = metadata["axes"]
    names = [axis["name"] for axis in axes]
    scale, origin = np.ones(len(axes)), np.zeros(len(axes))
    transforms = dataset.get("coordinateTransformations", []) + metadata.get(
        "coordinateTransformations", []
    )
    for transform in transforms:
        if transform["type"] == "scale":
            factor = np.asarray(transform["scale"], dtype=float)
            scale *= factor
            origin *= factor
        elif transform["type"] == "translation":
            origin += np.asarray(transform["translation"], dtype=float)
        elif transform["type"] != "identity":
            raise ValueError(f"Unsupported coordinate transform: {transform['type']}")
    indices = [names.index(name) for name in ("x", "y", "z")]
    units = []
    for i in indices:
        unit = axes[i].get("unit")
        if unit not in UNIT_TO_UM:
            raise ValueError(f"Spatial axis {names[i]} needs a supported physical unit")
        units.append(UNIT_TO_UM[unit])
    spacing, offset = scale[indices] * units, origin[indices] * units
    if not np.isfinite(spacing).all() or (spacing <= 0).any():
        raise ValueError("Voxel spacing must be finite and positive")
    if not np.isfinite(offset).all():
        raise ValueError("Coordinate origin must be finite")
    return spacing, offset


@dataclass
class ImageInfo:
    source: str
    shape_xyz: np.ndarray
    spacing: np.ndarray
    origin: np.ndarray


def inspect_image(value: str) -> ImageInfo:
    source, base = normalize_image_url(value)
    try:
        attrs = read_json(base + "zarr.json")["attributes"]
        version = 3
    except HTTPError as exc:
        if exc.code != 404:
            raise
        attrs, version = read_json(base + ".zattrs"), 2
    metadata = multiscale(attrs)
    dataset = metadata["datasets"][0]
    array_url = base + dataset["path"].strip("/") + "/"
    array = read_json(array_url + ("zarr.json" if version == 3 else ".zarray"))
    names = [axis["name"] for axis in metadata["axes"]]
    if len(names) != 3 or set(names) != {"x", "y", "z"}:
        raise ValueError("The image must have exactly three spatial axes: x, y, z")
    shape = np.asarray([array["shape"][names.index(n)] for n in ("x", "y", "z")])
    spacing, origin = affine_xyz(metadata, dataset)
    return ImageInfo(source, shape, spacing, origin)


class VectorSource:
    """Read only requested XY windows of sampled Z slices; never load a volume."""

    def __init__(self, path: Path, image: ImageInfo, spacing=None, origin=None):
        self.path = path.resolve()
        self.array = self.completed = None
        self.files = {}
        self.spacing, self.origin = image.spacing.copy(), image.origin.copy()
        if (self.path / "zarr.json").is_file() or (self.path / ".zgroup").is_file():
            import zarr

            group = zarr.open_group(str(self.path), mode="r")
            self.array = group["vectors"]
            self.completed = group.get("completed")
            shape = self.array.shape
            if spacing is None or origin is None:
                self._read_geometry(group, image)
        else:
            for file in sorted(self.path.glob("*.npy")):
                match = re.fullmatch(r"eigen_vec_(\d+)\.npy", file.name)
                if match:
                    index = int(match[1])
                    if index in self.files:
                        raise ValueError(f"Duplicate vector slice index {index}")
                    self.files[index] = file
            if not self.files:
                raise ValueError(
                    f"No vectors group or eigen_vec_*.npy slices at {path}"
                )
            first = np.load(next(iter(self.files.values())), mmap_mode="r")
            shape = (first.shape[0], max(self.files) + 1, *first.shape[1:])
        if len(shape) != 4 or shape[0] != 3:
            raise ValueError(f"Expected vectors (3, Z, Y, X), got {shape}")
        self.shape_zyx = np.asarray(shape[1:], dtype=int)
        if self.completed is not None and self.completed.shape != (shape[1],):
            raise ValueError("Completion markers do not match the vector Z dimension")
        if spacing is not None:
            self.spacing = np.asarray(spacing, dtype=float)
        if origin is not None:
            self.origin = np.asarray(origin, dtype=float)

    def _read_geometry(self, group, image):
        # Cardiotensor OME translations are relative to the level-0 vector centre.
        # A binN subgroup obtains its transform from its parent OME metadata.
        dataset_path = "vectors"
        try:
            metadata = multiscale(dict(group.attrs))
        except ValueError:
            import zarr

            if not re.fullmatch(r"bin\d+", self.path.name):
                return
            parent = zarr.open_group(str(self.path.parent), mode="r")
            metadata = multiscale(dict(parent.attrs))
            dataset_path = self.path.name + "/vectors"
        dataset = next(
            (d for d in metadata["datasets"] if d["path"] == dataset_path), None
        )
        if dataset is None:
            raise ValueError(
                f"No OME transform for {dataset_path}; use a finished level"
            )
        # Unitless Cardiotensor metadata expresses lengths in image-level-0 voxels.
        metadata = json.loads(json.dumps(metadata))
        unitless = all(
            "unit" not in a for a in metadata["axes"] if a["name"] in ("x", "y", "z")
        )
        if unitless:
            for axis in metadata["axes"]:
                if axis["name"] in ("x", "y", "z"):
                    axis["unit"] = "micrometer"
        self.spacing, translation = affine_xyz(metadata, dataset)
        if unitless:
            self.spacing *= image.spacing
            translation *= image.spacing
        self.origin = image.origin + translation

    def plane(self, z: int, ys: slice, xs: slice) -> np.ndarray | None:
        if self.completed is not None and not bool(self.completed[z]):
            return None
        if self.array is not None:
            return np.asarray(self.array[:, z, ys, xs], dtype=np.float32)
        if z not in self.files:
            return None
        data = np.load(self.files[z], mmap_mode="r", allow_pickle=False)
        if data.shape != (3, *self.shape_zyx[1:]):
            raise ValueError(f"Inconsistent vector slice shape in {self.files[z]}")
        return np.asarray(data[:, ys, xs], dtype=np.float32)


def sample_segments(source, center_um, roi_size, stride, limit, length_um):
    """Return physical XYZ segment endpoints and sign-invariant RGB directions."""
    center = (np.asarray(center_um) - source.origin) / source.spacing
    start = np.floor(center[::-1] - roi_size / 2).astype(int)
    lower = np.maximum(0, start)
    upper = np.minimum(source.shape_zyx, start + roi_size)
    if (lower >= upper).any():
        return np.empty((0, 2, 3)), np.empty((0, 3)), stride
    # Cap the candidate count BEFORE reads, including zeros/unfinished slices.
    while math.prod((upper - lower + stride - 1) // stride) > limit:
        stride += 1
    zz, yy, xx = [np.arange(a, b, stride) for a, b in zip(lower, upper)]
    ys = slice(int(yy[0]), int(upper[1]), stride)
    xs = slice(int(xx[0]), int(upper[2]), stride)
    grid_y, grid_x = np.meshgrid(yy, xx, indexing="ij")
    segments, colors = [], []
    for z in zz:
        plane = source.plane(int(z), ys, xs)
        if plane is None:
            continue
        vectors = np.moveaxis(plane, 0, -1).reshape(-1, 3).astype(np.float64)
        norms = np.linalg.norm(vectors, axis=1)
        valid = np.isfinite(vectors).all(axis=1) & (norms > 1e-12)
        if not valid.any():
            continue
        directions = vectors[valid] / norms[valid, None]
        indices = np.column_stack(
            [grid_x.ravel(), grid_y.ravel(), np.full(grid_x.size, z)]
        )[valid]
        centers = source.origin + indices * source.spacing
        half = directions * (length_um / 2)
        segments.append(np.stack([centers - half, centers + half], axis=1))
        colors.append(np.abs(directions))
    if not segments:
        return np.empty((0, 2, 3)), np.empty((0, 3)), stride
    return np.concatenate(segments), np.concatenate(colors), stride


class Explorer:
    def __init__(self, ng, image, vectors, args):
        self.ng, self.image, self.vectors, self.args = ng, image, vectors, args
        self.stride, self.length = args.stride, args.vector_length_um
        self.executor = ThreadPoolExecutor(max_workers=1)
        self.busy = threading.Lock()
        self.viewer = ng.Viewer()
        dimensions = ng.CoordinateSpace(
            names=["x", "y", "z"], units="um", scales=image.spacing
        )
        with self.viewer.txn() as state:
            state.title = "CardioTensor · heart and orientation explorer"
            state.dimensions = dimensions
            state.layers["Heart image"] = ng.ImageLayer(
                source=image.source, shader=IMAGE_SHADER
            )
            state.layout = "4panel"
            state.position = image.shape_xyz / 2 + image.origin / image.spacing
            state.cross_section_scale = 32
            state.projection_scale = float(max(image.shape_xyz) * 1.5)
            if vectors is not None:
                center = (
                    vectors.origin + (vectors.shape_zyx[::-1] - 1) / 2 * vectors.spacing
                )
                state.position = center / image.spacing
                state.projection_scale = float(
                    args.roi_size * max(vectors.spacing / image.spacing) * 1.5
                )
                state.cross_section_scale = max(
                    1, float(max(vectors.spacing / image.spacing))
                )
                state.layers["Vectors · RGB = |x y z|"] = ng.LocalAnnotationLayer(
                    dimensions=dimensions,
                    annotation_properties=[
                        ng.AnnotationPropertySpec(id=c, type="float32", default=1)
                        for c in ("red", "green", "blue")
                    ],
                    shader=VECTOR_SHADER,
                )
        callbacks = {
            "keyv": ("refresh-vectors", lambda a: self.refresh(a.viewer_state)),
            "bracketleft": ("sparser-vectors", lambda a: self.change(a, 2)),
            "bracketright": ("denser-vectors", lambda a: self.change(a, 0.5)),
            "comma": ("shorter-vectors", lambda a: self.change(a, length=0.75)),
            "period": ("longer-vectors", lambda a: self.change(a, length=4 / 3)),
            "control+keys": ("save-view", lambda a: self.save(a.viewer_state)),
        }
        for key, (name, callback) in callbacks.items():
            self.viewer.actions.add(name, callback)
            with self.viewer.config_state.txn() as config:
                config.input_event_bindings.data_view[key] = name
        self.status(
            "V: load vectors at view centre | [ / ]: sparser / denser | , / .: length | "
            "Ctrl+S: save view | RGB: x / y / z | drag: pan, wheel: slices, Ctrl+wheel: zoom",
            "help",
        )
        if args.state_file is not None:
            self.viewer.set_state(json.loads(args.state_file.read_text()))
        if args.position is not None:
            with self.viewer.txn() as state:
                state.position = args.position
        self.refresh(self.viewer.state)

    def status(self, message, key="vectors"):
        with self.viewer.config_state.txn() as config:
            config.status_messages[key] = message

    def change(self, action, factor=1, length=1):
        self.stride = max(1, math.ceil(self.stride * factor))
        self.length *= length
        self.refresh(action.viewer_state)

    def refresh(self, state):
        if self.vectors is None:
            self.status(
                "Image only. Start with --vectors PATH to overlay computed eigenvectors."
            )
            return
        if not self.busy.acquire(blocking=False):
            self.status(
                "Vectors are loading; press V again after the current request finishes."
            )
            return
        try:
            # Neuroglancer normalizes physical dimensions to meters internally.
            dims = state.dimensions
            center = np.asarray(
                [
                    state.position[list(dims.names).index(axis)]
                    * dims[axis].scale
                    * 1e6
                    for axis in ("x", "y", "z")
                ]
            )
            settings = (
                self.args.roi_size,
                self.stride,
                self.args.max_vectors,
                self.length,
            )
            self.status("Loading vectors around the view centre…")
            self.executor.submit(self._load, center, settings)
        except Exception:
            self.busy.release()
            raise

    def _load(self, center, settings):
        try:
            segments, colors, stride = sample_segments(self.vectors, center, *settings)
            annotations = [
                self.ng.LineAnnotation(
                    id=str(i),
                    point_a=points[0] / self.image.spacing,
                    point_b=points[1] / self.image.spacing,
                    props=color.tolist(),
                )
                for i, (points, color) in enumerate(zip(segments, colors))
            ]
            with self.viewer.txn() as state:
                state.layers["Vectors · RGB = |x y z|"].annotations = annotations
            self.status(
                f"{len(annotations):,} vectors | stride {stride} | length {settings[-1]:g} µm | "
                f"ROI {settings[0]}³ vector voxels | V reloads after navigation"
            )
        except Exception as exc:
            self.status(f"Cannot load vectors: {exc}")
            print(f"Cannot load vectors: {exc}", flush=True)
        finally:
            self.busy.release()

    def save(self, state):
        # Reload the vector ROI on restore instead of serializing thousands of glyphs.
        from neuroglancer.json_utils import encode_json

        data = json.loads(encode_json(state.to_json()))
        for layer in data.get("layers", []):
            if layer.get("name") == "Vectors · RGB = |x y z|":
                layer["annotations"] = []
        self.args.save_state.write_text(json.dumps(data, indent=2) + "\n")
        self.status(f"View saved to {self.args.save_state.resolve()}", "saved")

    def close(self):
        self.executor.shutdown(wait=True, cancel_futures=True)


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--image",
        default=DEFAULT_IMAGE,
        help="Public OME-Zarr URL (default: LADAF-2021-17 heart)",
    )
    ap.add_argument(
        "--vectors",
        type=Path,
        help="Local eigen_vec.ome.zarr, binN subgroup, or eigen_vec NPY folder",
    )
    ap.add_argument(
        "--vector-spacing-um",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help="Override XYZ vector grid spacing in µm",
    )
    ap.add_argument(
        "--vector-origin-um",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help="World XYZ position of vector voxel (0,0,0)'s centre in µm",
    )
    ap.add_argument(
        "--roi-size",
        type=int,
        default=128,
        help="Vector ROI side in vector voxels (default: 128)",
    )
    ap.add_argument(
        "--stride",
        type=int,
        default=8,
        help="Sample every N vector voxels (default: 8)",
    )
    ap.add_argument(
        "--max-vectors",
        type=int,
        default=10000,
        help="Maximum candidate vectors per ROI (default: 10000)",
    )
    ap.add_argument(
        "--vector-length-um",
        type=float,
        default=64.08,
        help="Displayed segment length in µm (default: 64.08)",
    )
    ap.add_argument(
        "--position",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        help="Initial position in level-0 image voxels (XYZ)",
    )
    ap.add_argument(
        "--bind", default="127.0.0.1", help="Server bind address (default: loopback)"
    )
    ap.add_argument("--port", type=int, default=8080)
    ap.add_argument(
        "--open", action="store_true", help="Open the viewer in the default browser"
    )
    ap.add_argument(
        "--state-file", type=Path, help="Restore a JSON view saved with Ctrl+S"
    )
    ap.add_argument(
        "--save-state",
        type=Path,
        default=Path("cardiotensor-view.json"),
        help="Ctrl+S destination (default: cardiotensor-view.json)",
    )
    return ap


def script(argv=None):
    ap = parser()
    args = ap.parse_args(argv)
    for name in ("roi_size", "stride", "max_vectors", "vector_length_um"):
        if not math.isfinite(getattr(args, name)) or getattr(args, name) <= 0:
            ap.error(f"--{name.replace('_', '-')} must be finite and positive")
    if args.vector_spacing_um is not None and any(
        not math.isfinite(x) or x <= 0 for x in args.vector_spacing_um
    ):
        ap.error("--vector-spacing-um values must be finite and positive")
    for name in ("vector_origin_um", "position"):
        if getattr(args, name) is not None and not all(
            map(math.isfinite, getattr(args, name))
        ):
            ap.error(f"--{name.replace('_', '-')} values must be finite")
    if not 0 <= args.port <= 65535:
        ap.error("--port must be between 0 and 65535")
    try:
        import neuroglancer as ng
    except ImportError:
        ap.error('Install the viewer with: pip install neuroglancer "zarr>=3,<4" numpy')
    explorer = None
    try:
        print("Reading OME-Zarr metadata (the image volume stays remote)…", flush=True)
        image = inspect_image(args.image)
        print(
            f"Image XYZ shape: {tuple(image.shape_xyz)}; spacing: {image.spacing} µm",
            flush=True,
        )
        vectors = (
            None
            if args.vectors is None
            else VectorSource(
                args.vectors, image, args.vector_spacing_um, args.vector_origin_um
            )
        )
        if vectors is not None:
            print(
                f"Vector ZYX shape: {tuple(vectors.shape_zyx)}; XYZ spacing: {vectors.spacing} µm; origin: {vectors.origin} µm",
                flush=True,
            )
        ng.set_server_bind_address(bind_address=args.bind, bind_port=args.port)
        explorer = Explorer(ng, image, vectors, args)
        url = str(explorer.viewer)
        print(
            f"\nOpen this webpage:\n{url}\n\nKeep this process running. Stop with Ctrl+C.",
            flush=True,
        )
        if args.open:
            webbrowser.open(url)
        threading.Event().wait()
    except KeyboardInterrupt:
        pass
    except (OSError, ValueError, KeyError) as exc:
        ap.exit(1, f"Cannot start viewer: {exc}\n")
    finally:
        if explorer is not None:
            explorer.close()
        ng.stop()


if __name__ == "__main__":
    script()
