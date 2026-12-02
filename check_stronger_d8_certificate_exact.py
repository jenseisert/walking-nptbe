#!/usr/bin/env python3
"""Exact finite certificate for rho=(250 I-33 SWAP)/15736 in C^8 x C^8.

Python standard library only.  Run: python3 check_stronger_d8_certificate_exact.py

Factor order is (A_in,B_in,A_out,B_out).  Put
 L=Tr(.)I-(5/8)T, M=Tr(.)I+(1947/986)Id, C=L tensor M,
 J=(I-(5/8)F_13)(I+(1947/986)P_24), P=|Omega><Omega|.
 Define R=sum_pi RESIDUAL[pi] U_pi^{Gamma_2}/DEN and Q=J-R.
 Permutations use itertools lexicographic order and
 U_pi(row,col)=product_i delta(row[i],col[pi[i]]).

All arithmetic is rational.  Positivity uses exact Schur elimination with
correct zero-pivot handling, on every symmetry-block type.  Each summand
commutes with diag(Ubar,U,Ubar,Ubar) for diagonal U and with simultaneous
basis permutations.  Hence the five phase-block representatives exhaust
all 4096 dimensions; block multiplicities are checked explicitly below.
For Q^Gamma_input, interchange the first two tensor factors and replace
Gamma_2 by Gamma_1 to obtain the same block structure.

This proves the finite CP/coCP/kernel certificate.  The all-copy analytic
lifting is the separate coherence/tensorization argument of Faisal,
arXiv:2611.34921v1, Lemmas 4--6; the script does not substitute for it.
"""
from collections import defaultdict, Counter
from fractions import Fraction as F
from itertools import permutations, product
import json

D=8
R_PARAMETER=F(5,8)
S_PARAMETER=F(1947,986)
DEN=8000000
RESIDUAL=(7986020,-1,0,0,0,15797160,-874895,-113103,661704,-276674,
          1181499,-1648564,661704,1181499,-7095448,1766936,-11218928,
          1801816,-276674,-1648564,1766936,-4410464,1801816,446456)
PERMS=tuple(permutations(range(4)))
GAP=F(1,1000)

def residual_entry(row,col,transpose=1):
    a=list(row); b=list(col)
    a[transpose],b[transpose]=b[transpose],a[transpose]
    return F(sum(m for p,m in zip(PERMS,RESIDUAL)
                 if all(a[i]==b[p[i]] for i in range(4))),DEN)

def j_entry(a,b):
    ans=F(a==b)-R_PARAMETER*int(a==(b[2],b[1],b[0],b[3]))
    if a[1]==a[3] and b[1]==b[3]:
        ans+=S_PARAMETER*int(a[0]==b[0] and a[2]==b[2])
        ans-=R_PARAMETER*S_PARAMETER*int(a[0]==b[2] and a[2]==b[0])
    return ans

def j_gamma_entry(a,b):
    ans=F(a==b)+S_PARAMETER*int(a==(b[0],b[3],b[2],b[1]))
    if a[0]==a[2] and b[0]==b[2]:
        ans-=R_PARAMETER*int(a[1]==b[1] and a[3]==b[3])
        ans-=R_PARAMETER*S_PARAMETER*int(a[1]==b[3] and a[3]==b[1])
    return ans

def exact_schur(matrix):
    n=len(matrix)
    assert all(matrix[i][j]==matrix[j][i] for i in range(n) for j in range(n))
    a=[[F(x) for x in row] for row in matrix]
    rank=0
    for k in range(n):
        p=a[k][k]
        assert p>=0,('negative pivot',k,str(p))
        if p==0:
            assert not any(a[k][j] for j in range(k+1,n)),('zero pivot with nonzero row',k)
        else:
            rank+=1
            for i in range(k+1,n):
                for j in range(i,n):
                    a[i][j]-=a[i][k]*a[k][j]/p
                    a[j][i]=a[i][j]
    return {'rank':rank,'nullity':n-rank}

def main():
    # Complete positivity of the two local maps.
    assert 1-R_PARAMETER>0 and 1+R_PARAMETER>0 and S_PARAMETER>0
    alpha=-R_PARAMETER*S_PARAMETER/(D+S_PARAMETER-R_PARAMETER)
    assert alpha==F(-33,250)
    assert (1+D*alpha)/(D*D+D*alpha)==F(-7,7868)
    groups=defaultdict(list)
    for a in product(range(D),repeat=4):
        w=[0]*D; w[a[1]]+=1
        for k in (0,2,3):w[a[k]]-=1
        groups[tuple(w)].append(a)
    counts=Counter(map(len,groups.values()))
    assert counts==Counter({1:56,3:336,6:280,22:8,42:28})
    assert sum(n*m for n,m in counts.items())==D**4
    reps={}
    for basis in groups.values():reps.setdefault(len(basis),basis)
    report={'local_dimension':D,'alpha':str(alpha),
            'state':'(250 I - 33 SWAP)/15736',
            'negative_partial_transpose_eigenvalue':'-7/7868',
            'exact_gap':str(GAP),
            'block_multiplicities':dict(sorted(counts.items())),
            'blocks':[]}
    for n,basis in sorted(reps.items()):
        R=[[residual_entry(a,b) for b in basis] for a in basis]
        J=[[j_entry(a,b) for b in basis] for a in basis]
        # R >= GAP (I-P_K), P_K=|Omega><Omega|/D on input.
        Rgap=[[R[i][j]-GAP*(int(i==j)-F(int(a[0]==a[1] and b[0]==b[1] and a[2:]==b[2:]),D))
               for j,b in enumerate(basis)] for i,a in enumerate(basis)]
        plusgap=[[2*J[i][j]-R[i][j]-GAP*int(i==j) for j in range(n)] for i in range(n)]
        gbasis=[(a[1],a[0],a[2],a[3]) for a in basis]
        cogap=[[j_gamma_entry(a,b)-residual_entry(a,b,transpose=0)-GAP*int(i==j)
                for j,b in enumerate(gbasis)] for i,a in enumerate(gbasis)]
        data={'size':n,'J_minus_Q':exact_schur(R),
              'J_minus_Q_face_gap':exact_schur(Rgap),
              'J_plus_Q_gap':exact_schur(plusgap),
              'Q_gamma_gap':exact_schur(cogap)}
        assert data['J_plus_Q_gap']['rank']==n and data['Q_gamma_gap']['rank']==n
        report['blocks'].append(data)
    # Kernel identity for equal/distinct output labels; all remaining
    # output labels follow by simultaneous basis-permutation symmetry.
    for k,l in ((0,0),(0,1)):
        w=[0]*D;w[k]-=1;w[l]-=1
        basis=groups[tuple(w)]
        v=[int(a[0]==a[1] and a[2:]==(k,l)) for a in basis]
        assert all(sum(residual_entry(a,b)*v[j] for j,b in enumerate(basis))==0 for a in basis)
    rank=sum(counts[x['size']]*x['J_minus_Q']['rank'] for x in report['blocks'])
    assert rank==D**4-D**2
    report['global_rank_J_minus_Q']=rank
    report['kernel_identity_exact']=True
    report['all_finite_certificate_conditions_pass']=True
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
