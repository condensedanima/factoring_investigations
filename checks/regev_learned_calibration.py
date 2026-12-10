"""python3 checks/regev_learned_calibration.py. Fixed dictionaries, moduli and positive/negative controls below.
Calibration sees the modular labels only. Small full-law reference uses finite_phase_law and graph_law from the same checks/ directory.
"""
from math import gcd, prod
from sys import version
from collections import deque
import numpy as np
from quantum_wave_lattice import finite_phase_law, graph_law


def calibrate(N, anchors, bases, m, dictionary):
    index={}; ties=[]
    for c in dictionary:
        word=prod(pow(a,k,N) for a,k in zip(anchors,c,strict=True))%N
        key=pow(word,m,N)
        if key in index:
            ties.append((index[key][0],c))
        else:
            index[key]=c,word
    cols=[]; residuals=[]
    for z in bases:
        match=index.get(pow(z,m,N))
        if match is None: return None, ties
        c,word=match; cols.append(c); residuals.append((z*pow(word,-1,N))%N)
    group={1}; queue=deque([1]); steps=set(residuals)-{1}
    while queue:
        a=queue.popleft()
        for t in steps:
            b=(a*t)%N
            if b not in group:
                group.add(b); queue.append(b)
    return (cols,residuals,group),ties


if __name__=='__main__':
    print('Python',version.split()[0],'NumPy',np.__version__)
    menu=[(0,),(1,),(2,)]
    calibrated,ties=calibrate(65,(4,),(4,36),2,menu)
    cols,ts,T=calibrated
    assert not ties and cols==[(1,),(2,)] and T=={1,51} and gcd(ts[1]-1,65)==5
    print('65: learned mixed residual',ts[1],'factor',gcd(ts[1]-1,65))
    assert calibrate(65,(4,),(4,),2,[(0,)])[0] is None
    assert calibrate(65,(4,),(4,),2,[(1,),(4,)])[1]==[((1,),(4,))]
    # No square root of the residual, its order or the exponent matrix is fed to calibrate.
    N=871; bases=(4,58**2%N)
    calibrated,ties=calibrate(N,(4,),bases,3,menu+[(8,)])
    cols,ts,T=calibrated
    assert not ties and cols==[(1,),(1,)] and ts[0]==1 and len(T)==3
    D,R,M=8,2.,32
    actual=np.array(graph_law(N,(2,58),D,R)).reshape(D,D)
    combined=np.zeros_like(actual)
    for v in range(M):
        for j in range(len(T)):
            x=finite_phase_law(D,R,cols[0][0]*v/M)
            y=finite_phase_law(D,R,cols[1][0]*v/M+j/len(T))
            combined+=np.outer(x,y)/(M*len(T))
    tv=abs(actual-combined).sum()/2
    assert tv<1e-12
    print(f'871: learned residuals {ts}, subgroup size {len(T)}, full-law TV {tv:.2e}')
    N=107*167; k=(1<<41)+3
    calibrated,ties=calibrate(N,(4,),(pow(4,k,N),),3,[(0,),(1,),(-1,),(k,)])
    assert not ties and calibrated==([(k,)],[1],{1})
    print('Recovered sparse exponent',k,'from the modular label')
    N=65; units=[z for z in range(N) if gcd(z,N)==1]; sq={z*z%N for z in units}
    assert len(sq)==len(units)//4
    for m,menu in ((2,[(0,)]),(3,[(0,),(1,)])):
        hits=sum(calibrate(N,(4,),(z,),m,menu)[0] is not None for z in sq)
        assert hits<=m*m*len(menu)
    print('ALL PASS')
