"""Reproduce the uncertainty section of Measure the Static, Not the Answer.

All files are local. Execute this script with Python 3.12, NumPy and SciPy.
The models, finite-sample experiments and controls are simulated.
Only photon_reanalysis() uses data derived from physical measurements.
It uses aggregate counts from Huang et al., arXiv:2203.00889v2, Tables I-II.
No hardware access, quantum backend, or external account is required.
"""
import csv
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"
SEED = 20261222
N_SHOTS = 100_000
REPEATS = 20_000
Q = .55
I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1., -1.]).astype(complex)
kron = np.kron
XX, XY, YX, YY = [kron(a, b) for a,b in ((X,X),(X,Y),(Y,X),(Y,Y))]
ZA = kron(Z, I)
OPS = [kron(Z, ZA), kron(I, XX), kron(I, XY)]  # space G,A,B
ZERO, ONE = I[:, 0], I[:, 1]
B01, B10 = kron(ZERO, ONE), kron(ONE, ZERO)


def check(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=2e-12)


def csv_out(name, columns, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def ketbra(s):
    return np.outer(s, s.conj())


def act(m, rho):
    return m @ rho @ m.conj().T


def expect(op, rho):
    z = np.trace(op @ rho)
    check(z.imag, 0)
    return z.real


def project(op, sign):
    return (I + sign * op)/2


def register(branches):
    """Unnormalized A,B states ordered by forecast +1, -1."""
    state = kron(ketbra(ZERO), branches[0]) + kron(ketbra(ONE), branches[1])
    check(np.trace(state), 1.)
    check(state, state.conj().T)
    if np.linalg.eigvalsh(state).min() < -1.e-12:
        raise ArithmeticError("State must be positive")
    return state


def ideal(q, phi=0, flip_phase=False):
    s = (B01 + np.exp(1j*phi)*B10)/sqrt(2)
    left = kron(np.diag([sqrt(q),sqrt(1-q)]), I)
    right = kron(np.diag([sqrt(1-q),sqrt(q)]), I)
    if flip_phase:
        right = ZA @ right
    check(left.conj().T @ left + right.conj().T @ right, np.eye(4))
    return ketbra(left@s), ketbra(right@s)


def sharp_noisy(q):
    a, b = ketbra(B01)/2, ketbra(B10)/2
    return q*a + (1-q)*b, (1-q)*a + q*b


def emission(gamma, efficiency, side):
    """Monitor a zero-temperature decay. Count on B predicts A=0.
    With decay on A the best 0/1 guess is A=0 for either detector result.
    """
    if side not in ("A","B"):
        raise ValueError("Choose A or B")
    def local(m):
        return kron(I,m) if side == "B" else kron(m,I)
    k0 = local(np.diag([1,sqrt(1-gamma)]))
    k1 = local(sqrt(gamma)*np.outer(ZERO, ONE))
    check(k0.conj().T @ k0 + k1.conj().T @ k1, np.eye(4))
    s = ketbra((B01+B10)/sqrt(2))
    yes = efficiency*act(k1,s)
    no = act(k0,s)+(1-efficiency)*act(k1,s)
    check(yes+no, act(k0,s)+act(k1,s))
    if side == "A":
        if min(expect(ZA,yes),expect(ZA,no)) < -1e-12:
            raise ArithmeticError("Blind strategy no longer optimal")
        return yes+no, np.zeros_like(s)
    return yes, no


def moments(branches):
    r = register(branches)
    return np.array([expect(a,r) for a in OPS])


def interval(k, n, family=3, alpha=.05):
    """Simultaneous Clopper-Pearson box, propagated through sum of squares.

    Each setting estimates the chance of product +1 in iid trials. The family
    contains every coordinate covered together, e.g. six for two triples.
    Return an interval per triple. Never truncate the result at the null limit.
    """
    k = np.asarray(k, dtype=int)
    n = np.broadcast_to(np.asarray(n, dtype=int), k.shape)
    if k.shape[-1] != 3 or (k<0).any() or (k>n).any() or (n<=1).any():
        raise ValueError("Three valid counts with sample sizes > 1 required")
    tail = alpha / (2*family)
    l = np.zeros_like(k, dtype=float)
    u = np.ones_like(k, dtype=float)
    i = k>0
    l[i] = betaincinv(k[i],n[i]-k[i]+1,tail)
    i = k<n
    u[i] = 1-betaincinv(n[i]-k[i],k[i]+1,tail)
    l, u = 2*l-1, 2*u-1
    lo = np.maximum(np.maximum(l, -u), 0.)
    hi = np.maximum(abs(l),abs(u))
    return (lo**2).sum(axis=-1), (hi**2).sum(axis=-1)


def stats(k, n, family=3):
    n = np.asarray(n)
    m = 2*np.asarray(k)/n-1
    plug = (m**2).sum(axis=-1)
    corrected = ((n*m**2-1)/(n-1)).sum(axis=-1)
    low, high = interval(k,n,family)
    return m,plug,corrected,low,high


def checks(rng):
    for i, a in enumerate(OPS):
        check(a, a.conj().T)
        check(a@a, np.eye(8))
        for b in OPS[:i]:
            check(a@b + b@a, np.zeros((8,8)))
    # Numeric checks include arbitrary pure states, random mixed states and
    # eigenstates on the sphere. They provide diagnostics, not the proof.
    top = []
    for rank in (1,8):
        m = rng.normal(size=(5000,8,rank)) + 1j*rng.normal(size=(5000,8,rank))
        r = m @ m.conj().transpose(0,2,1)
        r /= np.trace(r,axis1=1,axis2=2)[:,None,None]
        v = np.einsum("nij,tji->nt",r,np.array(OPS)).real
        score = (v*v).sum(axis=1)
        if score.max() > 1+1e-12:
            raise ArithmeticError("Random-state check failed")
        top.append(score.max())
    err = []
    for q in np.linspace(.5,1,51):
        g = 2*sqrt(q*(1-q))
        for phi in np.linspace(0,2*np.pi,36,endpoint=False):
            b = ideal(q,phi)
            m = moments(b)
            check(m,[2*q-1,g*np.cos(phi),-g*np.sin(phi)])
            err.append(abs(m@m-1))
            r = sum(b)
            check(2*r[1,2],(expect(XX,r)+expect(YY,r)
                         +1j*(expect(XY,r)-expect(YX,r)))/2)
            check(r[1,2],g*np.exp(-1j*phi)/2)
    for gamma,eff in product(np.linspace(0,1,51),np.linspace(0,1,21)):
        for side in ("A","B"):
            b = emission(gamma,eff,side)
            check(moments(b),[gamma*(eff if side=="B" else 1),sqrt(1-gamma),0])
            check(sum(b),sum(emission(gamma,0.,side)))
    for b in (sharp_noisy(Q),ideal(Q,flip_phase=True)):
        check(moments(b),[2*Q-1,0,0])
    # Same matched-axis moments, different amount of entanglement.
    rot = sum(ideal(.5,np.pi/2))
    mix = sum(sharp_noisy(.5))
    for a in (XX,YY,kron(Z,Z)):
        check(expect(a,rot),expect(a,mix))
    check([expect(XY,r) for r in (rot,mix)],[-1,0])
    check([np.trace(r@r).real for r in (rot,mix)],[1,.5])
    print("10,000 random states. Maxima for rank 1 and rank 8:",*(f"{x:.7f}" for x in top))
    print(f"{len(err):,} phase/strength settings. Largest absolute residual {max(err):.3g}")
    print("2,142 decay, efficiency and source-side combinations verified.")


def simulate(branches, rng, n):
    """Draw the guess first. Only then assign a balanced random setting.
    Sample both outcomes in the two-qubit arms from their joint Born law.
    """
    pg = np.array([np.trace(b).real for b in branches])
    labels = rng.choice([0,1],size=3*n,p=pg)
    choice = rng.permutation(np.repeat(np.arange(3),n))
    hits = []
    for j,(a,b) in enumerate(((Z,None),(X,X),(X,Y))):
        lab = labels[choice==j]
        val = 0
        for i,state in enumerate(branches):
            count = int((lab==i).sum())
            if not count:
                continue
            if b is None:
                obs = [kron(project(a,u),I) for u in (1,-1)]
                signs = np.array([1,-1])*(1-2*i)
            else:
                obs = [kron(project(a,u),project(b,v)) for u,v in product((1,-1),repeat=2)]
                signs = np.array([1,-1,-1,1])
            ps = np.array([expect(o,state) for o in obs])/pg[i]
            check(ps.sum(),1)
            if ps.min() < -1e-12:
                raise ArithmeticError("Negative Born probability")
            ps = np.maximum(ps,0)
            sample = rng.choice(len(ps),size=count,p=ps/ps.sum())
            val += int((signs[sample]==1).sum())
        hits.append(val)
    return np.array(hits)


def model_experiments(rng):
    cases = [("ideal",ideal(Q)),("phase_pi_2",ideal(Q,np.pi/2)),
             ("sharp_noisy",sharp_noisy(Q)), ("B_count",emission(.1,1,"B")),
             ("B_half_eff",emission(.1,.5,"B")), ("A_count",emission(.1,1,"A"))]
    rows = []
    print("\nSynthetic trials per setting:", N_SHOTS)
    print("model       true_p   blind    XX         XY         S       observed_p    S_raw    CI_low   CI_high")
    for name,b in cases:
        mu = moments(b)
        p = (1+mu[0])/2
        blind = (1+abs(expect(ZA,sum(b))))/2
        k = simulate(b,rng,N_SHOTS)
        m,plug,unbiased,lo,hi = stats(k,N_SHOTS)
        hit = (1+m[0])/2
        rows.append([name,N_SHOTS,p,blind,*mu,mu@mu,*k,hit,*m,plug,unbiased,lo,hi])
        print(f"{name:12} {p:.4f}  {blind:.4f}  {mu[1]: .6f}  {mu[2]: .6f}  {mu@mu:.6f}    {hit:.5f}    {plug:.5f}  {lo:.5f}  {hi:.5f}")
    csv_out("model_trials.csv",["case","n_per_axis","p","blind","D","XX","XY","S","hits","xx_plus","xy_plus",
                                 "p_obs","D_obs","XX_obs","XY_obs","S_plugin","S_unbiased","S_low","S_high"],rows)


def repeated(rng):
    print(f"\n{REPEATS:,} simulated data sets per row. CI is per triple.")
    print("case            n     naive>1    lower>1    mean raw   corrected")
    rows = []
    # Separate ideal and mismatched preparations. The second is an intentional
    # violation of the experiment design, not an allowed common quantum state.
    for label,xx in [("ideal",sqrt(.99)), ("mismatch",.999)]:
        for n in (1000,5000,10000,20000,50000):
            k = rng.binomial(n,[Q,(1+xx)/2,.5],size=(REPEATS,3))
            _,s,u,l,h = stats(k,n)
            n1, n2 = int((s>1).sum()), int((l>1).sum())
            rows.append([label,n,REPEATS,n1,n2,n1/REPEATS,n2/REPEATS,s.mean(),u.mean()])
            print(f"{label:12} {n:6d}   {n1:6d}     {n2:6d}    {s.mean():.6f}   {u.mean():.6f}")
    csv_out("repeated_trials.csv",["case","n_per_axis","replicates","raw_above_one","lower_above_one",
                                   "raw_fraction","lower_fraction","mean_raw","mean_corrected"],rows)


def photon_reanalysis():
    """Two triples of pair correlations, with Charlie as the comparison record.
    Alice and Charlie chose settings independently. No live forecast is implied.
    """
    with (ROOT/"data"/"huang_marginals.csv").open(encoding="utf-8") as stream:
        data = {row["setting"]:tuple(int(row[f]) for f in ("n","ac_equal","ab_equal"))
                for row in csv.DictReader(stream)}
    if set(data) != {f"{x}{y}{z}" for x,y,z in product(range(2),range(3),range(2))}:
        raise ValueError("Expected all 12 settings")
    if sum(v[0] for v in data.values()) != 33770:
        raise ValueError("Check transcription against Table II")
    print("\nPublished photon counts, post hoc setting selection. Six-coordinate family.")
    rows=[]
    for z in (0,1):
        keys = [f"{z}2{z}",f"{1-z}0{z}",f"{1-z}1{z}"]
        n = np.array([data[key][0] for key in keys])
        k = np.array([data[key][i] for key,i in zip(keys,(1,2,2))])
        m,s,u,lo,hi = stats(k,n,6)
        print("settings",*keys,"matches",*k,"trials",*n)
        print("means",*(f"{x:.7f}" for x in m),f"S={s:.7f}, adjusted={u:.7f}, interval [{lo:.7f}, {hi:.7f}]")
        rows.append([z,*keys,*k,*n,*m,s,u,lo,hi])
        # Other Bob settings can also estimate Alice-Charlie agreement.
        alt = []
        for y in (0,1):
            n0,k0,_ = data[f"{z}{y}{z}"]
            alt.append((2*k0/n0-1)**2 + m[1:]@m[1:])
        print("sensitivity, substituting y=0,1 in AC:",*(f"{v:.7f}" for v in alt))
    csv_out("photon_reanalysis.csv",["z","setting_D","setting_T0","setting_T1","kD","k0","k1",
             "nD","n0","n1","D","T0","T1","S_plugin","S_unbiased","S_low","S_high"],rows)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    streams = [np.random.Generator(np.random.PCG64(s)) for s in np.random.SeedSequence(SEED).spawn(3)]
    print(f"Seed {SEED}. First three sections are numerical checks or simulations.")
    checks(streams[0])
    model_experiments(streams[1])
    repeated(streams[2])
    photon_reanalysis()
