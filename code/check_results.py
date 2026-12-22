"""Separate checks of the published-marginal analysis and the simulation outputs.

Run after Uncertainty_Tests.py. This uses the SciPy exact binomial API as an
alternate calculation of the confidence boxes, not a second laboratory data set.
"""
import csv
from math import sqrt, isclose
from fractions import Fraction
from pathlib import Path
from itertools import product
import numpy as np
from scipy.stats import binomtest

BASE = Path(__file__).resolve().parents[1]


def entries(name):
    with (BASE/name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def check(a,b):
    if not isclose(float(a),float(b),rel_tol=1.e-10,abs_tol=5.e-11):
        raise AssertionError((a,b))


def recompute(k,n,family,row):
    raw = sum((Fraction(2*u,v)-1)**2 for u,v in zip(k,n))
    corrected = sum(Fraction((2*u-v)**2-v,v*(v-1)) for u,v in zip(k,n))
    low = high = 0
    for u,v in zip(k,n):
        bounds = binomtest(u,v).proportion_ci(1-.05/family,method="exact")
        a,b = (2*x-1 for x in bounds)
        low += 0 if a<=0<=b else min(a*a,b*b)
        high += max(a*a,b*b)
    for name,val in (("S_plugin",raw),("S_unbiased",corrected),("S_low",low),("S_high",high)):
        check(row[name],val)


def check_photons():
    data = {r["setting"]:r for r in entries("data/huang_marginals.csv")}
    check(sum(int(v["n"]) for v in data.values()),33770)
    # Separate implementation of the three observables, now in A,B,C order.
    x = np.array([[0.,1.],[1.,0.]])
    z = np.diag([1.,-1.])
    eye = np.eye(2)
    def tensor(a,b,c):
        return np.kron(np.kron(a,b),c)
    total = 0
    for row in entries("results/photon_reanalysis.csv"):
        side=int(row["z"])
        a,t=(z,x) if side==0 else (x,z)
        ops=[tensor(a,eye,a),tensor(t,(z+x)/sqrt(2),eye),tensor(t,(z-x)/sqrt(2),eye)]
        for i,j in product(range(3),repeat=2):
            np.testing.assert_allclose(ops[i]@ops[j]+ops[j]@ops[i],2*int(i==j)*np.eye(8),atol=1.e-14)
        keys = ("020","100","110") if side==0 else ("121","001","011")
        k=[]; n=[]
        for key,tag in zip(keys,("D","0","1")):
            if row["setting_D" if tag=="D" else "setting_T"+tag]!=key:
                raise AssertionError("Setting permuted")
            k.append(int(data[key]["ac_equal" if tag=="D" else "ab_equal"]))
            n.append(int(data[key]["n"]))
            check(row["k"+tag],k[-1])
            check(row["n"+tag],n[-1])
        total += sum(n)
        recompute(k,n,6,row)
    check(total,16953)
    print("Six settings and both Pauli triples verified. Events used:",total)


def check_models():
    rows = entries("results/model_trials.csv")
    check(len(rows),6)
    for row in rows:
        k=[int(row[s]) for s in ("hits","xx_plus","xy_plus")]
        n=[int(row["n_per_axis"])]*3
        recompute(k,n,3,row)
        check(row["p_obs"], k[0]/n[0])
        check(row["S"],sum(float(row[t])**2 for t in ("D","XX","XY")))
    for row in entries("results/repeated_trials.csv"):
        check(row["raw_fraction"],int(row["raw_above_one"])/int(row["replicates"]))
        check(row["lower_fraction"],int(row["lower_above_one"])/int(row["replicates"]))
    print("Simulated count summaries, exact binomial limits and reporting fractions verified.")


def check_emission_scores():
    """Compute the two calibrated Brier risks directly from path weights."""
    for side in ("A", "B"):
        # Rows are click and silence. Columns are final A=0 and A=1.
        joint = ((Fraction(1,20), 0), (Fraction(9,20),Fraction(1,2)))
        if side=="A":
            joint = (joint[0],joint[1][::-1])
        prob_zero = sum(a for a,b in joint)
        check(sum(sum(row) for row in joint),1)
        check(joint[1][0]/sum(joint[1]), Fraction(10 if side=="A" else 9,19))
        blind = prob_zero*(1-prob_zero)
        live = sum(a*b/(a+b) for a,b in joint)
        check(blind, .2475 if side=="A" else .25)
        check(live, Fraction(9,38))
        check(sum(max(a,b) for a,b in joint),.55)
        check(max(prob_zero,1-prob_zero),.55 if side=="A" else .5)
        print(f"Emission on {side}. Blind Brier {float(blind):.6f}, "
              f"live {float(live):.6f}, gain {float(blind-live):.6f}.")


def check_misalignment():
    """Verify equation 47, including the extremal choice of direction."""
    eye = np.eye(2)
    x = np.array([[0.,1.],[1.,0.]])
    y = np.array([[0.,-1j],[1j,0.]])
    z = np.diag([1.,-1.])
    g = np.kron(np.kron(z,z),eye)
    v = np.kron(np.kron(eye,x),x)
    for angle in (-90,-10,-1,0,1,10,90):
        epsilon = np.deg2rad(angle)
        delta = np.sin(epsilon)
        w = np.kron(np.kron(eye,x),delta*x+np.cos(epsilon)*y)
        for a in (v,w):
            np.testing.assert_allclose(a@g+g@a,0,atol=1e-14)
        np.testing.assert_allclose(v@w+w@v,2*delta*np.eye(8),atol=1e-14)
        for u in ((1,2,3),(0,1,1 if delta>=0 else -1)):
            a,b,c = u/np.linalg.norm(u)
            h = a*g+b*v+c*w
            np.testing.assert_allclose(h@h,(1+2*delta*b*c)*np.eye(8),atol=1e-14)
            if a==0:
                check(np.linalg.eigvalsh(h).max()**2,1+abs(delta))
    check(round(1+np.sin(np.deg2rad(1)),5),1.01745)
    print("Axis error bound verified for seven angular offsets.")


if __name__=="__main__":
    check_photons()
    check_models()
    check_emission_scores()
    check_misalignment()
