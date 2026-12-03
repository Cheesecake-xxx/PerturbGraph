"""CPU inference for a non-test panel gene using stage-3 saved model artifacts."""
import argparse,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from perturbgraph.training.inference import predict_gene

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target-id',required=True)
    parser.add_argument('--model',choices=['Zero-effect','Mean-response','Ridge','MLP'],default='Ridge')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();genes,prediction=predict_gene(ROOT,args.model,args.target_id)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.output,gene_ids=genes,prediction=prediction,target_id=args.target_id,model=args.model)
    print('Saved CPU prediction',prediction.shape,'to',args.output)
