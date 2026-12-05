import sys; sys.path.insert(0,'/workspace/sam3-142/experiments/doc143'); import run143 as R
b=R.get_basis(170,600); print('done', {k:b.deg[k]['n'] for k in b.deg})
