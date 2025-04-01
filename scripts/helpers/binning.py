import numpy as np
import pandas as pd

def x_bin_cols(protein_cell_df, bin_cols, xstart = 0, xend = 1, nbins = 10):
    bins = np.linspace(xstart, xend, nbins + 1)

    bins_df = pd.DataFrame.from_records([[bins[i-1], bins[i]] + [0.0] * len(bin_cols) for i in range(1, len(bins))],
                                          columns=["bin_start", "bin_end"] + bin_cols)

    for _, row in bins_df.iterrows():
        this_bin_df = protein_cell_df[(protein_cell_df["x"] >= row["bin_start"]) & (protein_cell_df["x"] < row["bin_end"])]
        row[bin_cols] = this_bin_df[bin_cols].mean()

    return bins_df, bins
