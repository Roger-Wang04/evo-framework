from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn import cluster

import pandas as pd
import numpy as np

def cell_pca(x_all, x_fit, exclusion_list=None):
    # Set up the dataframes for PCA. x contains the data, y contains the descriptors
    if exclusion_list is None:
        exclusion_list = []

    # drop the specified columns (genes)
    x_all = x_all.drop(exclusion_list, axis=1)
    x_fit = x_fit.drop(exclusion_list, axis=1)

    # Standardise the data (mean = 0, SD = 1 for each)
    SScaler = StandardScaler()
    SScaler.fit(x_all)
    x_fit = SScaler.transform(x_fit)
    x_all = SScaler.transform(x_all)

    # Set up the PCA
    pca = PCA(n_components=2)

    # Get the PCs and the relative contributions of PC1 and PC2
    pca.fit(x_fit)
    principal_components = pca.transform(x_all)
    percPC1 = round(list(pca.explained_variance_ratio_)[0] * 100, 2)
    percPC2 = round(list(pca.explained_variance_ratio_)[1] * 100, 2)

    # Create a transformed dataframe
    df_PCA = pd.DataFrame(data=principal_components)
    df_PCA.rename(columns={0: "PC1", 1: "PC2"}, inplace=True)

    return [df_PCA, percPC1, percPC2]

def hex(rgb):
    r, g, b = rgb
    return mpl.colors.to_hex((r/255.0, g/255.0, b/255.0))

# LABELCOLOURS = [(187, 187, 187), (170, 51, 119), (204, 187, 68), (102, 204, 238),
#                 (51, 34, 136), (238, 102, 119), (68, 119, 170), (34, 136, 51),
#                 (255, 255, 255), (255, 255, 255), (255, 255, 255), (255, 255, 255)]

LABELCOLOURS = ["#cc6677", "#332288", "#ddcc77", "#117733", "#88ccee", "#882255",
                "#44aa99", "#999933", "#aa4499", "#cccccc"]

def cell_cluster(df_PCA, perc_noise=0.025):
    # HDBSCAN CLUSTERING
    # Useful websites for HDBSCAN and more generally clustering:
    # https://hdbscan.readthedocs.io/en/latest/how_hdbscan_works.html
    # https://scikit-learn.org/stable/modules/clustering.html

    df_clust = df_PCA[["PC1", "PC2"]].copy()
    # Add gaussian noise
    maxPC1 = max(df_clust["PC1"])
    minPC1 = min(df_clust["PC1"])
    rangePC1 = maxPC1 - minPC1
    maxPC2 = max(df_clust["PC2"])
    minPC2 = min(df_clust["PC2"])
    rangePC2 = maxPC2 - minPC2

    # Ensures the same random numbers for each instance of the script
    np.random.seed(0)
    df_clust["PC1"] = df_clust["PC1"] + np.random.normal(0, perc_noise * rangePC1, len(df_clust["PC1"]))
    df_clust["PC2"] = df_clust["PC2"] + np.random.normal(0, perc_noise * rangePC2, len(df_clust["PC2"]))

    clustering = cluster.HDBSCAN(min_cluster_size=20, min_samples=5).fit(df_clust)
    label_colours = [LABELCOLOURS[l] for l in clustering.labels_]
    return [clustering.labels_, label_colours]
