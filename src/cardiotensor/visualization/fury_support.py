"""Shared FURY 2 / PyGfx rendering helpers."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pygfx as gfx
from fury import ui


class ScalarColors:
    """Keep numeric limits together with their display colormap."""

    def __init__(self, cmap, value_range):
        self.cmap = plt.get_cmap(cmap) if isinstance(cmap, str) else cmap
        self.value_range = tuple(map(float, value_range))

    def map(self, values):
        low, high = self.value_range
        normalized = (np.asarray(values) - low) / (high - low or 1.0)
        return np.asarray(self.cmap(normalized), dtype=np.float32)


def materials(obj):
    """Yield materials even when FURY batches a large actor into a group."""
    if getattr(obj, "material", None) is not None:
        yield obj.material
    for child in obj.children:
        yield from materials(child)


def set_opacity(obj, opacity):
    for material in materials(obj):
        material.opacity = float(opacity)


def ink_color(background):
    """Black text and lines on a light background, white on a dark one."""
    return (0.0, 0.0, 0.0) if sum(background[:3]) > 1.5 else (1.0, 1.0, 1.0)


def scalar_bar(colors, title, background=(0.0, 0.0, 0.0)):
    """Title on top, color strip, then min / mid / max labels below it.

    The panel is transparent, so it never hides the data behind it, and the
    text colour follows the background (dark or white for publication).
    """
    width, steps, margin = 256, 64, 10
    ink = ink_color(background)
    panel = ui.Panel2D(
        size=(width + 2 * margin, 72),
        position=(12, 12),
        color=tuple(background[:3]),
        opacity=0.0,
    )
    panel.add_element(
        ui.TextBlock2D(text=title, font_size=14, size=(width, 22), color=ink),
        (margin, 4),
    )

    step = width // steps
    for i, color in enumerate(colors.cmap(np.linspace(0, 1, steps))):
        strip = ui.Rectangle2D(size=(step, 12), color=tuple(color[:3]))
        panel.add_element(strip, (margin + i * step, 28))

    low, high = colors.value_range
    label_width = 80
    labels = (
        (low, margin, "left"),
        # Integer pixel coordinates: FURY reads floats as panel fractions.
        ((low + high) / 2, margin + (width - label_width) // 2, "center"),
        (high, margin + width - label_width, "right"),
    )
    for value, x, justification in labels:
        text = ui.TextBlock2D(
            text=f"{value:.3g}",
            font_size=13,
            size=(label_width, 20),
            justification=justification,
            color=ink,
        )
        panel.add_element(text, (x, 44))
    return panel


def nice_length(value):
    """Largest 1, 2 or 5 x 10^n that does not exceed value."""
    power = 10 ** np.floor(np.log10(value))
    return max(d * power for d in (1, 2, 5) if d * power <= value)


def capture(showm, path, scale=1):
    """Capture the current camera and overlays at the requested resolution."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    previous = showm.renderer.pixel_ratio
    try:
        showm.renderer.pixel_ratio = previous * scale
        showm.render()
        # request_draw schedules a frame; force it before reading the GPU texture.
        if hasattr(showm.window, "force_draw"):
            showm.window.force_draw()
        else:
            showm.window.draw()
        pixels = showm.snapshot(fname=str(path))
        return pixels.shape[1], pixels.shape[0]
    finally:
        showm.renderer.pixel_ratio = previous


def camera_for_scene(scene, size, headlight=True):
    camera = gfx.PerspectiveCamera(45, aspect=size[0] / size[1])
    if headlight:
        camera.add(gfx.DirectionalLight(intensity=1.0))
    scene.add(camera)
    camera.show_object(scene.main_scene)
    return camera


def streamtube_batches(lines, colors, segments, max_buffer_size):
    """Keep point colors aligned and bound temporary tube mesh allocations.

    Use a conservative budget compatible with FURY's internal batch sizing.
    CPU meshes avoid padded GPU compute buffers, but FURY still counts those
    when deciding whether to split a batch. Keep each call below that limit.
    """
    if len(lines) != len(colors):
        raise ValueError("Each streamline needs its own point-color array")
    start = count = points = longest = 0
    for index, (line, color) in enumerate(zip(lines, colors)):
        length = len(line)
        if length != len(color):
            raise ValueError("Each streamline needs one color per point")
        # Float32 XYZ positions/normals/RGBA and uint32 triangle indices:
        # 64 bytes per ring side, 104 bytes per line including caps/offsets,
        # plus padded XYZ and RGB input arrays (24 bytes per padded point).
        single_bytes = 64 * segments * length + 104 + 24 * length
        if single_bytes > max_buffer_size:
            raise ValueError(
                "A streamline exceeds the GPU batch limit. Increase --downsample "
                "or reduce --tube-sides."
            )
        next_longest = max(longest, length)
        required = (
            64 * segments * (points + length)
            + 104 * (count + 1)
            + 24 * (count + 1) * next_longest
        )
        if count and required > max_buffer_size:
            yield lines[start:index], colors[start:index]
            start, count, points, longest = index, 0, 0, 0
        count += 1
        points += length
        longest = max(longest, length)
    if count:
        yield lines[start:], colors[start:]


def tube_allocation_estimate(batches, segments):
    """Estimate FURY tube buffers, including padding within each batch.

    This is a planning estimate, not a query of available VRAM. Driver,
    framebuffer, line-preview and duplicated highlight allocations are extra.
    """
    total = 0
    for lines, _colors in batches:
        count = len(lines)
        points = sum(map(len, lines))
        longest = max(map(len, lines), default=0)
        total += 64 * segments * points + 104 * count + 24 * count * longest
    return total


def tube_batch_limit(limits, requested=None):
    # A device's maximum buffer size is a validity limit, not a suitable
    # mesh construction workload. Bound CPU temporaries on high-memory GPUs too.
    limit = min(
        limits["max-storage-buffer-binding-size"],
        limits["max-buffer-size"],
        64 * 1024**2,
    )
    return min(limit, requested) if requested is not None else limit


def colored_streamtubes(lines, colors, radius, segments, *, max_buffer_size=None):
    """Build tube geometry on the CPU and preserve per-point RGBA colors."""
    from fury import actor
    from pygfx.renderers.wgpu import get_shared

    shared = get_shared()
    limits = shared.device.limits
    info = shared.adapter.info
    print(
        "WebGPU adapter: "
        f"{info.get('device', 'unknown')} | "
        f"{info.get('adapter_type', 'unknown')} | "
        f"{info.get('backend_type', 'unknown')}",
        flush=True,
    )
    limit = tube_batch_limit(limits, max_buffer_size)
    batches = list(streamtube_batches(lines, colors, segments, limit))
    estimated = tube_allocation_estimate(batches, segments)
    print(
        f"CPU tube generation: up to {estimated / 1024**3:.2f} GiB across "
        f"{len(batches)} batches ({segments} sides). "
        "Batching limits individual buffers, not total GPU memory.",
        flush=True,
    )
    if estimated >= 1024**3 or info.get("adapter_type", "").lower() == "cpu":
        print(
            "For a smaller rendering workload, use --mode line or "
            "--max-streamlines 5000. If the device is lost, restart the viewer "
            "with a smaller selection; check the graphics driver/display "
            "setup if small selections also fail.",
            flush=True,
        )
    group = gfx.Group()
    for batch_lines, batch_colors in batches:
        # FURY's CPU path supports per-line colors, but not per-point colors.
        # Generate a white mesh, then color each ring and its two end caps.
        mesh = actor.streamtube(
            batch_lines,
            colors=(1.0, 1.0, 1.0, 1.0),
            radius=radius,
            segments=segments,
            backend="cpu",
            end_caps=True,
        )
        rgba = np.concatenate(
            [
                np.concatenate((np.repeat(color, segments, axis=0), color[[0, -1]]))
                for color in batch_colors
            ]
        ).astype(np.float32)
        if len(rgba) != mesh.geometry.positions.nitems:
            raise RuntimeError("FURY tube vertex layout does not match point colors")
        mesh.geometry.colors = gfx.Buffer(rgba)
        group.add(mesh)
    return group
