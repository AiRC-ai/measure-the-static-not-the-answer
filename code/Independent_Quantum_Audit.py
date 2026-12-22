"""Independent checks for 'Measure the Static, Not the Answer', PDF revision 1.

Use Python 3.10+ with NumPy and SciPy installed.
Run python Independent_Quantum_Audit.py in the directory holding this file.
No inputs, network, experimental data, or author-supplied code are used.
All computed values are analytical examples or numerical consistency checks.
This cannot verify experimental data, priority, or a causal mechanism.
"""

from math import ceil, pi, sqrt
from statistics import NormalDist

import numpy as np
from scipy.stats import binom

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Y = np.array([[0, -1j], [1j, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
kron = np.kron
XX, YY, ZZ, XY, YX = (kron(a,b) for a,b in [(X,X),(Y,Y),(Z,Z),(X,Y),(Y,X)])
a, b = np.eye(4, dtype=complex)[[1,2]]  # 01, 10 in the full four-state basis
plus = (a + b) / sqrt(2)


def close(got, want):
    np.testing.assert_allclose(got, want, atol=2e-12, rtol=1e-11)


def density(v):
    return np.outer(v, v.conj())


def act(k, r):
    return k @ r @ k.conj().T


def channel(ks, r):
    return sum(act(k, r) for k in ks)


def mean(o, r):
    x = np.trace(o @ r)
    close(x.imag, 0)
    return float(x.real)


def purity(r):
    return mean(r, r)


def negativity(r):
    # Transpose on B. A negative eigenvalue proves entanglement.
    pt = r.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return max(0.0, -np.minimum(np.linalg.eigvalsh(pt), 0).sum())


def partial_a(r):
    return np.trace(r.reshape(2,2,2,2), axis1=0, axis2=2)


def check_setup():
    # Eqs. 1-2. Include a nonreal overlap to catch a conjugation error.
    u = np.array([1, 0], complex)
    v = np.array([0.3j, sqrt(0.91)], complex)
    state = (kron(u, u) + kron(I[:,1], v)) / sqrt(2)
    r = density(state)
    box = np.trace(r.reshape(2,2,2,2), axis1=1, axis2=3)
    close(np.diag(box), [0.5, 0.5])
    close(box[0,1], np.vdot(v, u)/2)
    # Eq. 3. Test a nonunitary trace-preserving channel on a correlated input.
    k = [np.diag([1,0.8]), np.array([[0,0.6],[0,0]])]
    close(sum(j.conj().T@j for j in k), I)
    close(partial_a(channel([kron(j,I) for j in k], r)), partial_a(r))
    # Eq. 4. Propagate then project, or pull the projector back to time t.
    e = density(np.array([1,1j])/sqrt(2))
    close(mean(e,channel(k,box)), mean(sum(j.conj().T@e@j for j in k),box))
    # Eqs. 5-6. Test the sign and normalization on synthetic samples only.
    t = np.arange(128)/128
    y = 4.2 + np.cos(2*pi*9*t)
    f = np.arange(128)
    spectrum = np.exp(-2j*pi*np.outer(f,t)) @ (y-y.mean())
    close(abs(spectrum)**2, abs(np.fft.fft(y-y.mean()))**2)
    close(abs(spectrum[9]), 64)
    # Eq. 7. Leading scaling only. No attempt to fit the ETH experiment.
    beta, ts = 0.02, 0.001
    close((beta/2)**2/(4*ts), (beta**2/(4*ts))/4)
    print("Eqs. 1-7, algebraic checks only")
    print(f"Four-hour spacing = {1e6/14400:.7f} microhertz")
    print(f"Shown sample intervals = {1.26/0.0042:.0f}, 260 nHz = {260/1000:.2f} microhertz")
    print(f"Signal ratio for 0.01 versus 0.02 radians = {np.sin(beta/2)/np.sin(beta):.8f}")


def instrument(q, mode):
    # Each item is a list of Kraus operators belonging to one displayed outcome.
    p0, p1 = (kron(density(I[:,i]), I) for i in (0,1))
    left = sqrt(q)*p0 + sqrt(1-q)*p1
    right = sqrt(1-q)*p0 + sqrt(q)*p1
    if mode == "ideal":
        return [[left], [right]]
    if mode == "phase on R":
        return [[left], [kron(Z,I)@right]]
    if mode == "sharp, noisy report":
        return [[sqrt(q)*p0, sqrt(1-q)*p1], [sqrt(1-q)*p0, sqrt(q)*p1]]
    raise ValueError(mode)


def predict(q, mode, source):
    groups = instrument(q, mode)
    close(sum(k.conj().T@k for g in groups for k in g), np.eye(4))
    for g,h in zip(groups, instrument(q,"ideal")):
        close(sum(k.conj().T@k for k in g), h[0].conj().T@h[0])
    branches = [channel(g,source) for g in groups]
    left, right = branches
    r = left + right
    table = np.array([[mean(density(s),z) for s in (a,b)] for z in branches])
    close(table, 0.5*np.array([[q,1-q],[1-q,q]]))
    cross = mean(XX, r)
    # Eq. 20, verify the Pauli signs as a full operator identity.
    close(density(plus), (np.eye(4) + XX + YY - ZZ)/4)
    f = mean(density(plus),r)
    # Eqs. 21-22, apply physical two-qubit gates to both conditional states.
    controlled = left + act(XX, right)
    random = (r + act(XX,r))/2
    pctrl = mean(density(a),controlled)
    close([mean(density(a),r),mean(density(a),random),pctrl],[.5,.5,q])
    nleft = negativity(2*left)
    if mode == "ideal" and purity(source) > .999999:
        g = 2*sqrt(q*(1-q))
        target = density(sqrt(q)*a + sqrt(1-q)*b)
        close(2*left, target)
        close(2*act(XX,right), target)
        close(controlled, target)
        close(r, (density(a)+density(b)+g*(np.outer(a,b)+np.outer(b,a)))/2)
        close([cross, mean(YY,r), mean(ZZ,r), f], [g,g,-1,(1+g)/2])
        close(cross**2+(2*q-1)**2,1)
        close(negativity(r),g/2)
        close(mean(kron(X,I),2*left), 0)
        close(mean(kron(X,I),2*right), 0)
        # Verify g^n for unobserved repetitions with fresh probes.
        rr = source.copy()
        for _ in range(9):
            rr = sum(channel(group,rr) for group in groups)
        close(mean(XX,rr), g**9)
    return table, cross, f, pctrl, negativity(r), nleft


def check_measurements():
    print("\nEqs. 8-14 and 19-22, full two-qubit calculation")
    source = density(plus)
    for q in np.linspace(.5,1,51):
        predict(float(q),"ideal",source)
    q = .55
    mixed = (density(a)+density(b))/2
    print("Case                       guess       P(01|policy)   XX         F       N(avg)    N(L)")
    for mode, input_state in [("ideal",source),("phase on R",source),
                              ("sharp, noisy report",source),("ideal",mixed)]:
        table,cx,f,ctrl,neg,nleft = predict(q,mode,input_state)
        name = mode if input_state is source else "unentangled input"
        success = np.trace(table)
        close(success,q)
        if name != "ideal":
            close([cx,f,neg],[0,.5,0])
        if name == "sharp, noisy report":
            close(nleft,0)
        print(f"{name:23} {success:11.8f} {ctrl:11.8f}    {cx:9.6f} {f:9.6f} {neg:9.6f} {nleft:9.6f}")
    table,cx,_,_,_,_ = predict(q,"ideal",source)
    print("Expected counts for 1,000 trials, columns 01 and 10")
    print(np.rint(1000*table).astype(int))
    print(f"X agreement = {(1+cx)/2:.8%}, disagreements per 10,000 = {(1-cx)*5000:.5f}")
    # Squared error averaged over all signal-outcome combinations.
    z = np.array([1.,0.])
    pred = table[:,0]/table.sum(axis=1)
    live = (table*(pred[:,None]-z)**2).sum()
    blind = (table*(0.5-z)**2).sum()
    close([live,blind,blind-live],[.2475,.25,.0025])
    print(f"Brier scores. Blind {blind:.4f}, informed {live:.4f}, gain {blind-live:.4f}")


def check_rare_and_code():
    print("\nEqs. 15-18, calibrated detectors, effective decay and error correction")
    s = sqrt(.999)*a + 1j*sqrt(.001)*b
    r = density(s)
    for f,hit in [(0.45,0.55),(0.,0.01),(.00001,.01)]:
        op = kron(np.diag([sqrt(f),sqrt(hit)]), I)
        branch = act(op,r)
        prob = np.trace(branch).real
        post = mean(density(b),branch)/prob
        close(post,.001*hit/(.999*f+.001*hit))
        print(f"f = {f:.6f}, hit = {hit:.3f}, signal rate = {prob:.8f}, posterior = {post:.8%}")
    rate = .001
    jump = sqrt(rate)*np.outer(b,a.conj())
    nojump = np.eye(4) + (sqrt(1-rate)-1)*density(a)
    close(jump.conj().T@jump + nojump.conj().T@nojump,np.eye(4))
    close(mean(density(b),channel([jump,nojump],r)),.001999)
    print("Final P(10) for the stipulated logical transition = 0.1999%")
    encoded = (3*np.eye(8)[0] - 4j*np.eye(8)[7])/5
    flip = kron(kron(I,X),I)
    broken = flip@encoded
    close(broken,(3*np.eye(8)[2] - 4j*np.eye(8)[5])/5)
    for check in (kron(ZZ,I), kron(I,ZZ)):
        close(check@broken,-broken)
    close(flip@broken,encoded)


def n_per_arm(p0,p1):
    # Normal approximation, two-sided 5%, 80% power, equal independent arms.
    mu = (p0+p1)/2
    z = NormalDist().inv_cdf
    return ceil(((z(.975)*sqrt(2*mu*(1-mu))+z(.8)*sqrt(p0*(1-p0)+p1*(1-p1)))/(p1-p0))**2)


def check_statistics():
    print("\nEq. 23, upper tails computed with SciPy, no optional stopping")
    p0, power = binom.sf(526,1000,[.50,.55])
    if not p0 <= .05 < binom.sf(525,1000,.5):
        raise ArithmeticError("Threshold mismatch")
    print(f"527 or more. Null {p0:.8%}, power at 55% {power:.8%}")
    print(f"526 or more. Null {binom.sf(525,1000,.5):.8%}")
    e0 = .01
    e1 = (1-(1-2*e0)*sqrt(.99))/2
    print("Additional design illustrations, approximate sample sizes per arm")
    print(f"Feedback 50% versus 55%, {n_per_arm(.50,.55):,}")
    print(f"X mismatch {e0:.6%} versus {e1:.6%}, {n_per_arm(e0,e1):,}")


def check_cue():
    # Complete dephasing and a coherent phase produce identical matching-axis data.
    print("\nEq. 24, estimates can be nonunique")
    initial = density(plus)
    dephased = (density(a)+density(b))/2
    c0 = mean(XX,initial)
    for lost in (0,.2,.75,1):
        mix = (1-lost)*initial + lost*dephased
        phi = np.arccos(1-lost)
        rotated = act(kron(np.diag([1,np.exp(1j*phi)]),I),initial)
        for observable in (XX,YY,ZZ,density(a),density(b),density(plus)):
            close(mean(observable,rotated),mean(observable,mix))
        close(1-mean(XX,rotated)/c0,lost)
        close(negativity(rotated),.5)
        for state in (mix,rotated):
            chi = (mean(XX,state)+mean(YY,state)+1j*(mean(XY,state)-mean(YX,state)))/2
            close(chi,2*state[1,2])
        print(f"Apparent r = {lost:.2f}, XY mixture {mean(XY,mix):.6f}, XY phase {mean(XY,rotated):.6f}")
    close(abs(mean(XY,rotated)),1)
    close(negativity(dephased),0)



def check_joint_limit():
    # Report p. 7. Tensor factors are the stored guess G and the two qubits A,B.
    # Each trial has a prediction before the final setting is selected.
    ops = [kron(Z,kron(Z,I)), kron(I,XX), kron(I,XY)]
    for i, op in enumerate(ops):
        close(op @ op, np.eye(8))
        for j in range(i):
            close(op @ ops[j] + ops[j] @ op, np.zeros((8,8)))
    def test(state):
        d, xx, xy = [mean(op, state) for op in ops]
        p = (1+d)/2
        length_sq = (2*p-1)**2 + xx**2 + xy**2
        if length_sq > 1+1e-11:
            raise ArithmeticError("Anticommutation bound exceeded")
        return p, xx, xy, length_sq
    # Build the joint state of the external label and conditional output.
    for q in np.linspace(0.5,1.0,51):
        for mode in ("ideal","phase on R","sharp, noisy report"):
            branches = [channel(group,density(plus)) for group in instrument(q,mode)]
            joint = sum(kron(density(I[:,j]),r) for j,r in enumerate(branches))
            p, xx, xy, total = test(joint)
            close(p, q)
            if mode == "ideal":
                close(total,1)
                # The bound remains tight under a phase rotation on B.
                u = kron(np.eye(4), np.diag([1,np.exp(.43j)]))
                close(test(act(u,joint))[3], 1)
    # Deterministic numerical spot checks on arbitrary two-branch density matrices.
    rng = np.random.default_rng(2701)
    for _ in range(200):
        matrices = rng.normal(size=(2,4,4)) + 1j*rng.normal(size=(2,4,4))
        joint = sum(kron(density(I[:,j]),m@m.conj().T) for j,m in enumerate(matrices))
        test(joint / np.trace(joint))
    print("\nJoint forecast limit, derived in the report")
    print(f"Maximum accuracy when XX = 0.999 is {(1+sqrt(1-.999**2))/2:.6%}")
    value = (2*.55-1)**2 + .999**2
    close(value, 1.008001)
    print(f"Lower bound on the sum at 55% with XX = 0.999 is {value:.6f}")


if __name__ == "__main__":
    check_setup()
    check_measurements()
    check_rare_and_code()
    check_statistics()
    check_cue()
    check_joint_limit()
    print("\nAll numerical checks passed. These examples use assumed models.")
