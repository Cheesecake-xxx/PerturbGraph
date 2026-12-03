"""Edge cases that affect whether cells may be treated as negative controls."""
import h5py
import numpy as np
from perturbgraph.data_audit import classify_guide, scan_csr, scan_csc


def test_label_classes_and_missing_reads_are_distinct():
    cases = [
        ("NegCtrl0_NegCtrl0;NegCtrl0_NegCtrl0", "control", "NegCtrl", True),
        ("no_reads_found", "control", "no_reads_found", True),
        ("ARID1A_NegCtrl0;ARID1A_NegCtrl0", "ARID1A", "single_gene", True),
        ("SET_KLF1;SET_KLF1", "SET_KLF1", "combination", True),
        ("TGFBR2_IGDCC3;TGFBR2_IGDCC3_1", "TGFBR2_IGDCC3", "combination", True),
        ("ZBTB10_NegCtrl0;ZBTB10_NegCtrl0_2", "ZBTB10", "single_gene", True),
        ("SET_KLF1;SET_KLF1", "control", "combination", False),
        ("SET_KLF1;SET_NegCtrl0", "SET_KLF1", "unknown", False),
        ("unexpected", "control", "unknown", False),
        (None, "control", "unknown", False),
    ]
    for guide, label, category, consistent in cases:
        result = classify_guide(guide, label)
        assert (result["category"], result["annotation_consistent"]) == (category, consistent)


def test_chunked_csr_counts_empty_rows_and_invalid_values(tmp_path):
    path = tmp_path / "synthetic.h5"
    with h5py.File(path, "w") as f:
        group = f.create_group("X")
        group.attrs["shape"] = [4, 3]
        group["data"] = np.array([1., 2., 0., -1., np.nan])
        group["indices"] = [0, 2, 1, 0, 1]
        group["indptr"] = [0, 2, 2, 3, 5]
        stats, qc, genes = scan_csr(group, np.array([False, False, True]), rows_per_block=1)
        assert stats["nan"] == 1 and stats["negative"] == 1 and stats["explicit_zero"] == 1
        np.testing.assert_equal(qc["x_total_counts"].to_numpy(), [3., 0., 0., np.nan])
        np.testing.assert_equal(qc["x_detected_genes"].to_numpy(), [2., 0., 0., 0.])
        assert qc.loc[0, "x_pct_mito"] == 200 / 3
        assert genes.loc[2, "x_detected_cells"] == 1


def test_csc_column_blocks_preserve_cell_and_gene_statistics(tmp_path):
    with h5py.File(tmp_path / "csc.h5", "w") as f:
        group = f.create_group("X")
        group.attrs["shape"] = [4, 3]
        group["data"] = np.array([1., 2., 3., 4.],dtype=np.float32)
        group["indices"] = [0, 2, 0, 1]
        group["indptr"] = [0, 2, 2, 4]
        stats, qc, genes = scan_csc(group, np.array([False,False,True]),columns_per_block=1)
        np.testing.assert_equal(qc.x_total_counts.to_numpy(),[4,4,2,0])
        np.testing.assert_equal(qc.x_detected_genes.to_numpy(),[2,1,1,0])
        np.testing.assert_equal(genes.x_total_counts.to_numpy(),[3,0,7])
        np.testing.assert_equal(genes.x_detected_cells.to_numpy(),[2,0,2])
        assert stats['shape']==[4,3] and stats['encoding']=='csc_matrix'
