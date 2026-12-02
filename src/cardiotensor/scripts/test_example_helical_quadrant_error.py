import matplotlib.pyplot as plt
import numpy as np
from structure_tensor.multiprocessing import parallel_structure_tensor_analysis

shape = (32, 64, 64)  # z, y, x
helix_z = 0.35
z, y, x = np.meshgrid(
    np.arange(shape[0], dtype=np.float64),
    np.arange(shape[1], dtype=np.float64),
    np.arange(shape[2], dtype=np.float64),
    indexing="ij",
)

cx = (shape[2] - 1) / 2
cy = (shape[1] - 1) / 2
cz = (shape[0] - 1) / 2
dx = x - cx
dy = y - cy
radius = np.hypot(dx, dy)
theta = np.arctan2(dy, dx)

in_plane = np.sqrt(1.0 - helix_z**2)
mean_radius = min(shape[1], shape[2]) / 4
frequency = 2 * np.pi / 8

# Same local axis everywhere, but opposite contrast phase by quadrant.
# The structure-tensor eigenvector is an axis, so v and -v are equivalent.

helical_cross = helix_z * mean_radius * theta - in_plane * (z - cz)
volume = (
    0.55
    + 0.26 * np.sin(frequency * radius)
    + 0.22 * np.sin(frequency * helical_cross + 0.4)
)
volume = volume.astype(np.float64)

_, _, vec = parallel_structure_tensor_analysis(
    volume,
    1.0,  # sigma
    3.0,  # rho
    devices=["cpu"],
    block_size=32,
    truncate=4.0,
    structure_tensor=None,
    eigenvectors=np.float64,
    eigenvalues=np.float64,
)

# vec has shape (3, z, y, x), with components in x/y/z order.
slice_index = 16
z_vec = vec[2, slice_index]
vmax = np.nanmax(np.abs(z_vec))

fig, axes = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)

axes[0].imshow(volume[slice_index], cmap="gray")
axes[0].set_title("Input slice")
axes[0].axis("off")

im = axes[1].imshow(z_vec, cmap="coolwarm", vmin=-vmax, vmax=vmax)
axes[1].set_title("Raw z eigenvector component")
axes[1].axis("off")
fig.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)

im = axes[2].imshow(np.abs(z_vec), cmap="magma", vmin=0, vmax=vmax)
axes[2].set_title("|z eigenvector component|")
axes[2].axis("off")
fig.colorbar(im, ax=axes[2], fraction=0.046, pad=0.04)

plt.savefig("z_eigenvector_sign_ambiguity.png", dpi=200)
plt.show()
