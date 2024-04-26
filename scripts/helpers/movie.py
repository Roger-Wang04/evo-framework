import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon
import tempfile
import os
from matplotlib.collections import PatchCollection

def make_movie(development, cells, output_path, cmap=mpl.cm.magma, n_genes=12,
               every_frame=1):
    fig, axs = plt.subplots(nrows=3, ncols=5, figsize=(10.5, 2.0833333333333335*3), dpi=300)

    artists = []
    collections = []
    for i in range(n_genes):
        ax = axs.flat[i]
        ax.set_xlim(-5, 85)
        ax.set_ylim(3, 93)

        prot_artists = []
        for cell in cells:
            prot_artists.append(Polygon(cell["edges"]))

        p = PatchCollection(prot_artists)
        collections.append(p)
        ax.add_collection(p)
        p.set_cmap(cmap)

        # Axes titles
        if i in (7, 8):
            ax.set_title(f"[{i}]", color="red", fontweight="bold", fontsize=15)
        elif i in (0, 1, 2):
            ax.set_title(f"{i}", color="blue", fontsize=15)
        elif i in (3, 4, 5):
            ax.set_title(f"{i}", color="orange", fontsize=15)
        else:
            ax.set_title(f"{i}", fontsize=15)

    for ax in axs.flat:
        ax.axis("off")

    sample_frames = development["samples"][::every_frame]

    max_protein_concs = []
    for i in range(n_genes):
        max_protein = 0.0
        for _, sample in sample_frames:
            max_protein = max(max_protein, np.max(sample["protein_states"][i]))

        max_protein_concs.append(max_protein)

    with tempfile.TemporaryDirectory() as tmp_dir:
        for t, sample in sample_frames:
            for i in range(n_genes):
                ax = axs.flat[i]
                p_min = 0
                p_max = max_protein_concs[i]

                norm = mpl.colors.Normalize(vmin=p_min, vmax=p_max)

                protein_concs = sample["protein_states"][i]
                collections[i].set_facecolor(cmap(norm(protein_concs)))

            filename = f"{tmp_dir}/{t:04}.png"
            plt.savefig(filename, dpi=300)

        os.system(f"ffmpeg -y -framerate 14 -pattern_type glob -i '{tmp_dir}/*.png' -vf 'tpad=stop_mode=clone:stop_duration=1,pad=ceil(iw/2)*2:ceil(ih/2)*2' -c:v libx264 -pix_fmt yuv420p {output_path}")
