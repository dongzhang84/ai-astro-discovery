"""does the final orbit still pass through the TESS signals? pixel likelihood of joint.py"""
import sys; sys.path.insert(0,'src'); import numpy as np, joint
joint.init(); ch=np.load('work/chain_v2.npy'); p=np.load('work2/final.npz')['p']; i=ch[:,6].argmax()
for nm,q in (('TESS best',ch[i,:6]),('final',p)): print(nm,'L %.2f'%joint.L(q),{s:round(float(n/w**.5/joint.NN[s]),2) for s,(n,w) in joint.parts(q).items()})
