import sys,numpy as np,numba as nb, search
s,seed,nt=sys.argv[1],sys.argv[2],int(sys.argv[3]); nb.set_num_threads(nt); ol=search.load
search.load=lambda q,name,**k: ol(f'{s}i{seed}',name,**k)
np.save(f'work/cand_{s}_inj{seed}.npy',search.run(s,'real',range(1,7)))
