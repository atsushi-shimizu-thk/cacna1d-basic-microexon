# @kind: tool
"""Affine-gap global alignment (Gotoh) and alignment statistics for the neutral-expectation area.

Scores: match +2, mismatch -3, gap open -5, gap extend -1 (open_includes_ext=False: a gap of length L
costs O + E*(L-1)). Traceback ties are broken exactly as in the code below.
The code is the audit re-implementation, unchanged except for these comments.

gotoh(a, b) -> (score, columns)   columns = list of (char_a, char_b); '-' marks a gap
stats(columns) -> (substitutions, aligned_columns_without_gap, indel_events)
    an indel event is a maximal run of gap columns on the same side
"""
import json,sys
NEG=-10**9
def gotoh(a,b,M=2,X=-3,O=-5,E=-1,open_includes_ext=False):
    n,m=len(a),len(b)
    go = O+E if open_includes_ext else O
    H=[[NEG]*(m+1) for _ in range(n+1)]; Ix=[[NEG]*(m+1) for _ in range(n+1)]; Iy=[[NEG]*(m+1) for _ in range(n+1)]
    H[0][0]=0
    for i in range(1,n+1): Ix[i][0]=go+E*(i-1)
    for j in range(1,m+1): Iy[0][j]=go+E*(j-1)
    for i in range(1,n+1):
        ai=a[i-1]; Hi=H[i]; Hp=H[i-1]; Ixi=Ix[i]; Ixp=Ix[i-1]; Iyi=Iy[i]; Iyp=Iy[i-1]
        for j in range(1,m+1):
            s=M if ai==b[j-1] else X
            Hi[j]=max(Hp[j-1],Ixp[j-1],Iyp[j-1])+s
            Ixi[j]=max(Hp[j]+go,Ixp[j]+E,Iyp[j]+go)
            Iyi[j]=max(Hi[j-1]+go,Iyi[j-1]+E,Ixi[j-1]+go)
    # traceback
    i,j=n,m; st=max((H[n][m],0),(Ix[n][m],1),(Iy[n][m],2))[1]
    cols=[]
    while i>0 or j>0:
        if st==0:
            s=M if a[i-1]==b[j-1] else X; v=H[i][j]-s
            cols.append((a[i-1],b[j-1]))
            st = 0 if H[i-1][j-1]==v else (1 if Ix[i-1][j-1]==v else 2); i-=1;j-=1
        elif st==1:
            v=Ix[i][j]; cols.append((a[i-1],'-'))
            if i-1>=0 and H[i-1][j]+go==v and not(i-1==0 and j==0 and False): st=0
            elif Ix[i-1][j]+E==v: st=1
            else: st=2
            i-=1
            if i==0 and j>0: st=2
        else:
            v=Iy[i][j]; cols.append(('-',b[j-1]))
            if H[i][j-1]+go==v: st=0
            elif Iy[i][j-1]+E==v: st=2
            else: st=1
            j-=1
            if j==0 and i>0: st=1
    cols.reverse(); return max(H[n][m],Ix[n][m],Iy[n][m]),cols
def stats(cols):
    sub=sum(1 for x,y in cols if x!='-' and y!='-' and x!=y); al=sum(1 for x,y in cols if x!='-' and y!='-')
    ev=0; prev=None
    for x,y in cols:
        g = 'x' if y=='-' else ('y' if x=='-' else None)
        if g and g!=prev: ev+=1
        prev=g
    return sub,al,ev
