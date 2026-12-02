#!/usr/bin/env python3
"""Independent exact audit of arXiv:2611.34921v1 Appendix A.

Python standard library only. Run: python3 check_faisal_certificate_exact.py

Constructs the listed permutation matrices after the literal partial
transposes. Uses the five phase blocks of sizes 1,3,6,22,42, and exact
rational Schur elimination (including correct zero-pivot handling).
The common simultaneous basis-permutation symmetry relates all blocks of
each type; phase counting below checks all 4096 basis vectors are covered.

Also checks a stronger interior Werner point with e=37+1/15 in M_e,
using Q_e=Q+(e-37)*(J_L on factors1,3)*(P on factors2,4).
The script proves matrix identities/positivity. The analytic tensorization
and coherence proof must be audited separately.
"""
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import permutations, product
import json

D=8
COEFF=(88,77,16,24,24,16,380,40,-288,128,-525,760,
       -288,-525,884,-876,612,-756,128,760,-876,2060,-756,-172)
PERMS=tuple(permutations(range(4)))

def q40_entry(row,col,transpose=1):
    r=list(row); c=list(col)
    r[transpose],c[transpose]=c[transpose],r[transpose]
    return sum(m for p,m in zip(PERMS,COEFF)
               if all(r[i]==c[p[i]] for i in range(4)))

def j_entry(r,c):
    # (5 I-3 F_13)(18 I+37 P_24), P=|Omega><Omega|.
    ans=90*int(r==c)-54*int(r==(c[2],c[1],c[0],c[3]))
    if r[1]==r[3] and c[1]==c[3]:
        ans+=185*int(r[0]==c[0] and r[2]==c[2])
        ans-=111*int(r[0]==c[2] and r[2]==c[0])
    return ans

def delta_j_gamma_entry(r,c):
    # [(5 I-3 F_13)P_24]^{Gamma_input}=(5 I-3 P_13)F_24.
    return (5*int(r[0]==c[0] and r[2]==c[2])
            -3*int(r[0]==r[2] and c[0]==c[2]))\
           *int(r[1]==c[3] and r[3]==c[1])

def exact_schur(matrix):
    n=len(matrix)
    assert all(matrix[i][j]==matrix[j][i] for i in range(n) for j in range(n))
    a=[[Fraction(x) for x in row] for row in matrix]
    pivots=[]
    for k in range(n):
        pivot=a[k][k]
        if pivot<0: raise AssertionError(('negative pivot',k,pivot))
        if pivot==0:
            if any(a[k][j] for j in range(k+1,n)):
                raise AssertionError(('nonzero row at zero pivot',k))
        else:
            for i in range(k+1,n):
                for j in range(i,n):
                    a[i][j]-=a[i][k]*a[k][j]/pivot
                    a[j][i]=a[i][j]
        pivots.append(pivot)
    return {'rank':sum(p>0 for p in pivots),'nullity':sum(p==0 for p in pivots)}

def shifted(h,diagonal=0,other=None,other_coefficient=0):
    return [[h[i][j]+diagonal*int(i==j)
             +(other_coefficient*other[i][j] if other is not None else 0)
             for j in range(len(h))] for i in range(len(h))]

def main():
    groups=defaultdict(list)
    for row in product(range(D),repeat=4):
        weight=[0]*D
        weight[row[1]]+=1
        for i in (0,2,3): weight[row[i]]-=1
        groups[tuple(weight)].append(row)
    counts=Counter(map(len,groups.values()))
    assert counts==Counter({1:56,3:336,6:280,22:8,42:28})
    assert sum(size*count for size,count in counts.items())==D**4
    representative={}
    for b in groups.values(): representative.setdefault(len(b),b)
    report={'dimension':D**4,'block_multiplicities':dict(sorted(counts.items())),
            'exact_blocks':[],'all_conditions_pass':False}
    for size,basis in sorted(representative.items()):
        q=[[q40_entry(r,c) for c in basis] for r in basis]
        j=[[40*j_entry(r,c) for c in basis] for r in basis]
        plus=[[j[i][k]+q[i][k] for k in range(size)] for i in range(size)]
        minus=[[j[i][k]-q[i][k] for k in range(size)] for i in range(size)]
        data={'size':size,'J_plus_Q':exact_schur(plus),'J_minus_Q':exact_schur(minus)}
        # Stronger exact spectral margin J+Q >= 12 I.
        data['J_plus_Q_ge_12I']=exact_schur(shifted(plus,diagonal=-480))
        # U = |Omega><Omega| on input, identity on output; P_K=U/8.
        u=[[int(r[0]==r[1] and c[0]==c[1] and r[2:]==c[2:])
            for c in basis] for r in basis]
        # 40*(J-Q-(2/5)*(I-P_K)) = 40*(J-Q)-16I+2U.
        data['J_minus_Q_face_gap_ge_2_over_5']=exact_schur(shifted(minus,-16,u,2))
        # Q^{Gamma_input} = sum m_pi U_pi^{Gamma_first}/40.
        gamma_basis=[(r[1],r[0],r[2],r[3]) for r in basis]
        q_gamma=[[q40_entry(r,c,transpose=0) for c in gamma_basis] for r in gamma_basis]
        data['Q_gamma_ge_3_over_40_I']=exact_schur(shifted(q_gamma,diagonal=-3))
        delta_gamma=[[40*delta_j_gamma_entry(r,c) for c in gamma_basis] for r in gamma_basis]
        # At t=1/15, positivity is exactly PSD of 15*(40Q^Gamma)+40DeltaJ^Gamma.
        extended=[[15*q_gamma[i][k]+delta_gamma[i][k] for k in range(size)] for i in range(size)]
        data['extended_Q_gamma_t_1_over_15']=exact_schur(extended)
        assert data['extended_Q_gamma_t_1_over_15']['nullity']==0
        report['exact_blocks'].append(data)
    # Exact kernel tests for the two output-label patterns. Simultaneous
    # permutations carry these to every one of the 64 output basis vectors.
    for k,l in ((0,0),(0,1)):
        key=[0]*D;key[k]-=1;key[l]-=1
        basis=groups[tuple(key)]
        v=[int(r[0]==r[1] and r[2:]==(k,l)) for r in basis]
        h=[[40*j_entry(r,c)-q40_entry(r,c) for c in basis] for r in basis]
        assert all(sum(h[i][j]*v[j] for j in range(len(v)))==0 for i in range(len(v)))
    report['kernel_identity_exact']=True
    report['global_rank_J_minus_Q']=sum(counts[b['size']]*b['J_minus_Q']['rank'] for b in report['exact_blocks'])
    assert report['global_rank_J_minus_Q']==4096-64
    report['all_conditions_pass']=True
    report['additional_certified_state']={
        'rho':'(6385 I - 834 SWAP)/401968',
        'alpha':'-834/6385',
        'negative_partial_transpose_eigenvalue':'-287/401968',
        'certificate_parameter':'t=1/15 in M_t=18 Tr(.)I+(37+t)Id',
        'scope':'Conditional on the analytic Lemmas4-6, which are separate from this arithmetic script.'}
    print(json.dumps(report,indent=2))

if __name__=='__main__': main()
