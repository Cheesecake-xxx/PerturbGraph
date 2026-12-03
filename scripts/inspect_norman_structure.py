"""Small read-only schema probe, used before writing dataset-specific audit rules."""
import json
from pathlib import Path
import h5py
from anndata.io import read_elem

root = Path(__file__).resolve().parents[1]
path = root / "data/raw/NormanWeissman2019_filtered.h5ad"
with h5py.File(path, "r") as handle:
    print("TOP", list(handle))
    for key in ("obs", "var"):
        frame = read_elem(handle[key])
        print(key, "SHAPE", frame.shape, "INDEX", frame.index.name,
              "DUPLICATES", int(frame.index.duplicated().sum()))
        print("DTYPES", frame.dtypes.to_dict())
        for column in frame:
            values = frame[column]
            print(key, column, "missing", int(values.isna().sum()),
                  "nunique", values.nunique(), "examples", values.dropna().astype(str).unique()[:12].tolist())
            if key == "obs" and column in ["perturbation", "guide_id", "gemgroup", "good_coverage", "number_of_cells"]:
                print("COUNTS", values.value_counts(dropna=False).to_dict())
    def describe(name, item):
        print(name, "DATASET" if isinstance(item, h5py.Dataset) else "GROUP",
              getattr(item, "shape", None), getattr(item, "dtype", None),
              {k:str(v) for k,v in item.attrs.items()})
    for key in ("X", "layers", "raw", "uns"):
        if key in handle:
            describe(key, handle[key])
            handle[key].visititems(lambda name, item: describe(key+"/"+name, item)) if isinstance(handle[key],h5py.Group) else None
