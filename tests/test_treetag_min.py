# tests/test_treetag_min.py
import pandas as pd, scipy.sparse as sp, anndata as ad, treetag as tt


def test_public_api():
    assert hasattr(tt, "TreeTag") and hasattr(tt, "markers")


def test_markers_returns_genes(yaml_paths):
    _, markers = yaml_paths
    out = tt.markers("B", markers_yaml=markers)
    assert isinstance(out, list) and "MS4A1" in out


def test_treetag_labels_inplace_or_return(tiny_ad, yaml_paths):
    tree, markers = yaml_paths
    a = tiny_ad.copy()
    res = tt.TreeTag(
        adata=a, tree_yaml=tree, markers_yaml=markers, root="root", verbose=False
    )
    b = res if hasattr(res, "obs") else a
    assert "TreeTag" in b.obs and b.obs["TreeTag"].notna().all()


def test_save_scores_under_copy_on_write(tiny_ad, yaml_paths):
    """save_scores=True under pandas Copy-on-Write (always on from pandas 3):
    obs[col].values is read-only there, so scores must not be written into it."""
    import numpy as np
    tree, markers = yaml_paths
    a = tiny_ad.copy()
    with pd.option_context("mode.copy_on_write", True):
        res = tt.TreeTag(adata=a, tree_yaml=tree, markers_yaml=markers, root="root",
                         verbose=False, save_scores=True)
    b = res if hasattr(res, "obs") else a
    for col in ("B_score", "T_score"):
        assert col in b.obs
        assert np.isfinite(b.obs[col].to_numpy()).all()
