#!/usr/bin/env python3
"""Exact checks of the twelve-player payoff table, the rotation R, the target and the role orbit (Section 4).

Usage: python3 check_rotation_table.py            runs the checks
       python3 check_rotation_table.py --export   prints the payoff table and the target as JSON
"""
import argparse
import json
from fractions import Fraction as F
from itertools import combinations

R = [[F(i, 7) for i in row] for row in ((3, -2, 6), (6, 3, -2), (-2, 6, 3))]
def tr(m):
    return [list(x) for x in zip(*m)]
def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),F(0))
def mm(a,b):
    return [[dot(a0,b0) for b0 in tr(b)] for a0 in a]
def mv(a,b):
    return [dot(a0,b) for a0 in a]
def ident(n):
    return [[F(i==j) for j in range(n)] for i in range(n)]
def det(a):
    m=[row[:] for row in a]
    d=F(1)
    for k in range(len(m)):
        piv=next((i for i in range(k,len(m)) if m[i][k]),None)
        if piv is None:
            return F(0)
        if piv!=k:
            m[k],m[piv]=m[piv],m[k]
            d=-d
        v=m[k][k]
        d*=v
        for i in range(k+1,len(m)):
            t=m[i][k]/v
            for j in range(k+1,len(m)):
                m[i][j]-=t*m[k][j]
            m[i][k]=F(0)
    return d

def table():
    C=[[F(i==j)-1 for j in range(3)] for i in range(3)]
    CR=mm(C,tr(R))
    core = [C[i]+[-2*q for q in C[i]] for i in range(3)]
    core += [[-2*q for q in CR[i]]+C[i] for i in range(3)]
    M=[row+[F(0)]*6 for row in core]
    for i in range(6):
        nxt=3*(i//3)+(i+1)%3
        M.append([x-y/2 for x,y in zip(core[i],core[nxt])]+[F(i!=j) for j in range(6)])
    return M

def target():
    b=[F(1,3)+F(1,100),F(1,3)-F(1,100),F(1,3)]
    return b, [2*x/3 for x in b]+[x/3 for x in b]+[F(0)]*6

def orbit(n):
    M=table()
    c=[F(1,3)]*3
    b,x=target()
    for j in range(n):
        u=mv(R,b)
        assert sum(u)==sum(b)==1
        assert dot([a-z for a,z in zip(b,c)],[a-z for a,z in zip(b,c)])==F(1,5000)
        A=[2*q/3 for q in b]+[q/3 for q in b]
        Bd=[q/3 for q in u]+[2*q/3 for q in b]
        An=[2*q/3 for q in u]+[q/3 for q in u]
        z=[(4*x-y)/3 for x,y in zip(b,u)]
        assert sum(z)==1 and min(z)>=F(7,24)
        za=z+[F(0)]*3; zb=[F(0)]*3+z
        assert A==[(x+y)/2 for x,y in zip(za,Bd)]
        assert Bd==[(x+y)/2 for x,y in zip(zb,An)]
        va=mv(M,A+[F(0)]*6); vb=mv(M,Bd+[F(0)]*6)
        assert min(va+vb)>=0
        assert va[:3]==va[6:9]==vb[3:6]==vb[9:]==[F(0)]*3
        yield za,zb,va,vb
        b=u

def check():
    assert mm(R,tr(R))==ident(3)
    assert det(R)==1 and sum(R[i][i] for i in range(3))==F(9,7)
    power=ident(3)
    for d in range(1,65):
        power=mm(power,R)
        gap=3-sum(power[i][i] for i in range(3))
        assert gap >= F(1,7**d) and (gap*7**d).denominator == 1
    M=table()
    assert all(M[i][i]==0 for i in range(12))
    assert det([row[:6] for row in M[:6]])!=0
    b,x=target()
    w=mv(M,x)
    assert w[:3]==w[6:9]==[F(0)]*3
    assert w[3:6]==[F(j,2100) for j in (1419,1413,1368)]
    assert w[9:]==[F(j,4200) for j in (1425,1458,1317)]
    for j in range(12):
        marker_bonus=0 if j<6 else 2 if j<9 else 3
        assert sum(M[i][j] for i in range(6,9))==sum(M[i][j] for i in range(3))/2+marker_bonus
    for _ in orbit(24):
        pass
    print("PASS: rational rotation (trace 9/7), core invertibility, exact target, and trace separation through order 64.")
    print("PASS: 48 successive A/B role recurrences, fixed-radius orbit, support zeros, and marker margins.")

def export():
    M=table()
    names=[f"{g}{i}" for g in ("A","B","A-marker-","B-marker-") for i in range(3)]
    data={"players":names,"Never":["-1"]*12,"terminal":{}}
    for n in range(1,13):
        for S in combinations(range(12),n):
            data["terminal"][",".join(map(str,S))] = [str(M[i][S[0]]) if n==1 else str(int(i in S)) for i in range(12)]
    data["target_payoff"]=[str(q) for q in mv(M,target()[1])]
    data["target_singletons"]=[str(q) for q in target()[1]]
    print(json.dumps(data,indent=2))

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--export",action="store_true",help="write full exact payoff table and target as JSON")
    export() if a.parse_args().export else check()

