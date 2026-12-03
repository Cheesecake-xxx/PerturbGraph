import zipfile
import numpy as np
from numpy.lib import format


def load_development_responses(path):
    """Decode only train/validation rows of compressed delta.npy.

    ZIP seeking may decompress skipped bytes internally, but test response bytes
    are never converted to numerical labels, returned, scored or used in fitting.
    """
    with np.load(path,allow_pickle=False) as z:
        ids=z['target_ids'];splits=z['splits'];genes=z['gene_ids']
    selected=np.flatnonzero(np.isin(splits,['train','validation']))
    with zipfile.ZipFile(path) as archive,archive.open('delta.npy') as stream:
        version=format.read_magic(stream)
        if version==(1,0):shape,fortran,dtype=format.read_array_header_1_0(stream)
        elif version==(2,0):shape,fortran,dtype=format.read_array_header_2_0(stream)
        else:raise ValueError('Unsupported NPY header')
        if fortran or dtype.hasobject or len(shape)!=2:raise ValueError('Unsupported response array layout')
        assert shape==(len(ids),len(genes))
        offset=stream.tell();row_bytes=shape[1]*dtype.itemsize;rows=[]
        for i in selected:
            stream.seek(offset+int(i)*row_bytes)
            payload=stream.read(row_bytes)
            if len(payload)!=row_bytes:raise ValueError('Truncated response row')
            rows.append(np.frombuffer(payload,dtype=dtype).copy())
    return {'target_ids':ids[selected],'splits':splits[selected],'gene_ids':genes,'y':np.asarray(rows),
            'decoded_target_ids':ids[selected].tolist(),'sealed_test_ids':ids[splits=='test'].tolist()}
