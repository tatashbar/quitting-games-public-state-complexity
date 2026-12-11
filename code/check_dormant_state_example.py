"""Exact arithmetic for the two-player example of Proposition 2 and a signed variant.

Usage: python3 check_dormant_state_example.py
"""
from fractions import Fraction as F


def check():
    p1,p2=F(1),F(1,2)
    # Solo 1: (0,1). Solo 2: (1,0). Pair: (1,1).
    # Never (-1,-1). At A the truthful outcome needs at least one quitter.
    solo1,solo2,pair=(p1*(1-p2)),((1-p1)*p2),(p1*p2)
    assert (solo1,solo2,pair)==(F(1,2),F(0),F(1,2))
    V=(pair+solo2,solo1+pair)
    assert V==(F(1,2),F(1))
    # D has both players waiting and is a public self-loop. Either
    # immediate own solo0 or waiting with benchmark0 yields value0.
    D=(F(0),F(0))
    Q=(p2,p1)
    Wait=(p2+(1-p2)*D[0],p1+(1-p1)*D[1])
    assert Q==Wait==V
    # In a one-public-state profile, terminal-mass ratios determine
    # opposing hazard odds, whenever limiting pair mass is positive.
    ratio1,ratio2=solo2/pair,solo1/pair
    assert (1/(1+ratio1),1/(1+ratio2))==(p1,p2)
    # Player1 Never against stationary p2>0 gives solo2 payoff 1
    # eventually; the target's truthful payoff is .5.
    assert 1-V[0]==F(1,2)
    print("PASS: exact 2-cue equilibrium at the target, including dormant guards;")
    print("any convergent 1-cue sequence at this terminal target has liminf regret >= 1/2.")

    # Signed witness: at A, actor1 always quits and actor2 quits at .5.
    # At dormant D, actor3 always quits; all outcomes with 3 pay actor1 -2.
    q1=p2*F(-1,2)
    wait_cash=p2
    survival=1-p2
    threshold=(q1-wait_cash)/survival
    assert threshold==F(-3,2)
    assert wait_cash+survival*F(-2) <= q1
    assert wait_cash+survival*0 > q1
    # Any live-root successor whose outcomes lie in the target support
    # has truthful value at least -.5; even that cannot punish the Wait.
    assert wait_cash+survival*F(-1,2)>q1
    print("PASS: signed variant needs a negative dormant bound; all-Wait cannot supply it.")


if __name__=="__main__":
    check()
