"""Verify CPU dependencies using tiny synthetic inputs; no model is trained."""

from __future__ import annotations

import argparse
import importlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import sys
import tempfile
from datetime import datetime, timezone

PACKAGES = {
    "numpy": "numpy", "scipy": "scipy", "pandas": "pandas",
    "scikit-learn": "sklearn", "h5py": "h5py", "anndata": "anndata",
    "scanpy": "scanpy", "torch": "torch", "pytest": "pytest", "psutil": "psutil",
}


def check_environment() -> dict:
    """Check imports, CPU autograd, sparse arithmetic and sparse h5ad I/O."""
    cache_root = Path(__file__).resolve().parents[1] / ".cache"
    # Keep plotting/JIT caches in the workspace, including under restricted Windows profiles.
    for variable, folder in (("MPLCONFIGDIR", "matplotlib"), ("NUMBA_CACHE_DIR", "numba")):
        location = cache_root / folder
        location.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault(variable, str(location))
    for module in PACKAGES.values():
        importlib.import_module(module)

    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd
    import psutil
    from scipy import sparse
    import torch

    torch.set_num_threads(4)
    assert torch.version.cuda is None, "Expected an actual CPU-only PyTorch build"
    assert not torch.cuda.is_available()
    x = torch.tensor([[1., 2.], [3., 4.]], device="cpu", requires_grad=True)
    y = x @ torch.tensor([[2.], [1.]], device="cpu")
    torch.testing.assert_close(y, torch.tensor([[4.], [10.]]))
    y.sum().backward()
    torch.testing.assert_close(x.grad, torch.tensor([[2., 1.], [2., 1.]]))

    matrix = sparse.csr_matrix(np.array([[1., 0., 2.], [0., 3., 0.]], dtype=np.float32))
    np.testing.assert_allclose(matrix @ np.array([1., 2., 3.]), [7., 6.])
    indices = torch.tensor([[0, 0, 1], [0, 2, 1]])
    sparse_tensor = torch.sparse_coo_tensor(
        indices, torch.tensor([1., 2., 3.]), (2, 3), check_invariants=True
    ).coalesce()
    vector = torch.tensor([[1.], [2.], [3.]], requires_grad=True)
    product = torch.sparse.mm(sparse_tensor, vector)
    torch.testing.assert_close(product, torch.tensor([[7.], [6.]]))
    product.sum().backward()
    torch.testing.assert_close(vector.grad, torch.tensor([[1.], [3.], [2.]]))

    # Temporary synthetic file only; never reads or downloads a research dataset.
    with tempfile.TemporaryDirectory(prefix="perturbgraph-smoke-") as temporary:
        path = Path(temporary) / "synthetic.h5ad"
        data = ad.AnnData(matrix, obs=pd.DataFrame(index=["cell0", "cell1"]),
                         var=pd.DataFrame(index=["gene0", "gene1", "gene2"]))
        data.write_h5ad(path)
        with h5py.File(path, "r") as handle:
            assert handle["X"].attrs["encoding-type"] == "csr_matrix"
        loaded = ad.read_h5ad(path, backed="r")
        try:
            assert loaded.shape == (2, 3)
            block = loaded.X[:]
            assert sparse.issparse(block)
            assert (block != matrix).nnz == 0
        finally:
            loaded.file.close()

    return {
        "status": "passed", "recorded_at_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "executable": sys.executable,
        "platform": platform.platform(), "versions": {name: version(name) for name in PACKAGES},
        "torch_cuda_build": torch.version.cuda, "cuda_available": torch.cuda.is_available(),
        "torch_device": str(x.device), "torch_threads": torch.get_num_threads(),
        "checks": ["all_imports", "cpu_matmul", "cpu_autograd", "scipy_csr_matvec",
                   "torch_sparse_mm_and_autograd", "sparse_h5ad_backed_roundtrip"],
        "memory_total_gib": round(psutil.virtual_memory().total / 2**30, 2),
        "process_rss_mib": round(psutil.Process().memory_info().rss / 2**20, 2),
        "training_performed": False, "research_data_downloaded": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = check_environment()
    payload = json.dumps(result, indent=2, ensure_ascii=False)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload + "\n", encoding="utf-8")
    print(payload)
