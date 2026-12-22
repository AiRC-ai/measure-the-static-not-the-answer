"""Numerical supplement to Measure the Static, Not the Answer, by Ryan Cox.

Run with Python 3.8 or newer. No packages, network, or data files are needed.
The script checks the analytical examples in Sections 4 through 12.
All inputs are explicit. Nothing here is an observation from a laboratory.

Amplitudes are real in the two-dimensional subspace ordered as 01, 10.
Only the qubits are represented. Measurement records label distinct branches.
Counts, Bayes updates, and binomial tail probabilities use exact rational
arithmetic. Quantum amplitudes use double-precision square roots.
"""

from fractions import Fraction as F
from math import comb, isclose, sqrt


def check(actual, expected, label):
    if not isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-13):
        raise ArithmeticError(f"{label} gave {actual}, expected {expected}")


def joint(prior_01, left_on_0, right_on_1):
    """Return rows L and R and columns 01 and 10 for the Z readout."""
    p = prior_01
    a, b = left_on_0, right_on_1
    if not all(0 <= x <= 1 for x in (p, a, b)):
        raise ValueError("Probabilities must lie in the unit interval.")
    return ((p * a, (1-p) * (1-b)), (p * (1-a), (1-p) * b))


def monitor(q, report=False):
    """Construct the quantum branches independently of the count table."""
    # The input Bell amplitudes are both 1/sqrt(2).
    # Each outcome multiplies them by the two entries in Eq. 9.
    a, b = sqrt(q), sqrt(1-q)
    states = [(a/sqrt(2), b/sqrt(2)), (b/sqrt(2), a/sqrt(2))]
    probabilities = joint(F(1, 2), q, q)
    for state, row in zip(states, probabilities):
        for amplitude, prob in zip(state, row):
            check(amplitude**2, prob, "Born probability")

    # Sum outer products of the unnormalized outcome vectors.
    rho = [[sum(s[i]*s[j] for s in states) for j in range(2)]
           for i in range(2)]
    check(rho[0][0], 0.5, "Z probability of 01")
    check(rho[1][1], 0.5, "Z probability of 10")
    # Restricted to 01,10, both XX and YY exchange the two states.
    # ZZ equals negative identity in this subspace.
    cx = cy = rho[0][1] + rho[1][0]
    cz = -rho[0][0] - rho[1][1]
    fidelity = (1 + cx + cy - cz)/4
    direct_overlap = sum(((u+v)/sqrt(2))**2 for u, v in states)
    check(fidelity, direct_overlap, "Bell fidelity")
    check(cx, 2*sqrt(q*(1-q)), "Complementary correlation")
    check((2*q-1)**2 + cx**2, 1, "Information and disturbance identity")
    # Each branch has two equal X-basis amplitudes (u+v)/2 for ++ and --.
    same_x = sum(2*((u+v)/2)**2 for u, v in states)
    check(same_x, (1+cx)/2, "X agreement")
    # Flipping both qubits on R swaps the second branch's amplitudes.
    feedback = states[0][0]**2 + states[1][1]**2
    random_flips = (rho[0][0] + rho[1][1])/2
    check(feedback, q, "Outcome rate with feedback")
    check(random_flips, 0.5, "Outcome rate with random flips")

    if report:
        print("\nSections 6 and 7. Expected counts and loss of coherence")
        for tag, row in zip(("L", "R"), probabilities):
            print(f"  {tag}     01 = {1000*row[0]}     10 = {1000*row[1]}")
        correct = sum(max(row) for row in probabilities)
        print(f"  Best forecast with the signal = {float(correct):.2%}")
        print(f"  XX correlation = {cx:.9f}")
        print(f"  Relative reduction from 1 = {1-cx:.6%}")
        print(f"  X agreement = {same_x:.6%}")
        print(f"  Expected X disagreements per 10,000 = {10000*(1-same_x):.4f}")
        print(f"  Bell fidelity from three axes = {fidelity:.9f}")
        print(f"  Final 01 frequency with random flips = {random_flips:.2%}")
        print(f"  Final 01 frequency with feedback = {feedback:.2%}")

    # Apply the unobserved channel 100 times and check the coherence.
    off_diagonal = 0.5
    for _ in range(100):
        off_diagonal = a*b*off_diagonal + b*a*off_diagonal
    check(2*off_diagonal, cx**100, "Repeated probes")
    return probabilities


def rare_events():
    print("\nSection 8. Prior odds of 999 to one")
    common, rare = F(999, 1000), F(1, 1000)
    right = joint(common, F(55, 100), F(55, 100))[1]
    posterior = right[1]/sum(right)
    check(posterior, F(55, 45010), "Rare branch posterior")
    print(f"  Right flash, expected 01 and 10 counts = {100000*right[0]}, {100000*right[1]}")
    print(f"  P(10 given R) = {float(posterior):.8%}")
    for false_rate in (F(0), F(1, 100000)):
        click = joint(common, 1-false_rate, F(1, 100))[1]
        after_click = click[1]/sum(click)
        expected = F(1) if not false_rate else F(1000, 1999)
        check(after_click, expected, "Click posterior")
        print(f"  False-alarm probability {false_rate}, P(10 given click) = {float(after_click):.6%}")
    # Upper 01 can decay to lower 10. Sum probabilities of orthogonal
    # environmental branches contributing to the final 10 state.
    rate = F(1, 1000)
    damped = rare + rate*common
    check(damped, F(1999, 1000000), "Amplitude damping")
    print(f"  P(10) after damping = {float(damped):.6%}")


def tail(n, k_min, p):
    """Exact upper tail, including k_min, of a binomial random variable."""
    a, d = p.numerator, p.denominator
    total = sum(comb(n, k) * a**k * (d-a)**(n-k)
                for k in range(k_min, n+1))
    return F(total, d**n)


def scoring(table):
    def brier(forecasts):
        return sum(p01*(p-1)**2 + p10*p**2
                   for p, (p01, p10) in zip(forecasts, table))

    blind = brier((F(1, 2), F(1, 2)))
    live = brier([row[0]/sum(row) for row in table])
    check(blind-live, F(1, 400), "Brier score gain")
    alpha = tail(1000, 527, F(1, 2))
    power = tail(1000, 527, F(55, 100))
    if not alpha <= F(1, 20) < tail(1000, 526, F(1, 2)):
        raise ArithmeticError("Incorrect threshold for a one-sided 5% test.")
    print("\nSections 10 and 11. Expected scores and exact binomial tails")
    print(f"  Blind Brier score = {float(blind):.4f}")
    print(f"  Live Brier score = {float(live):.4f}")
    print(f"  Improvement = {float(blind-live):.4f}")
    print(f"  P(K >= 527) at p = 0.50 is {float(alpha):.7%}")
    print(f"  P(K >= 527) at p = 0.55 is {float(power):.7%}")


def main():
    print("Analytical examples only. No experimental data are loaded.")
    print("\nSections 4 and 5. Timing and weak measurement")
    print(f"  Sample intervals in 1.26 s = {1.26 / 0.0042:.0f}")
    print(f"  Four-hour Fourier spacing = {1e6/(4*3600):.5f} microhertz")
    print(f"  260 nanohertz = {260/1000:.2f} microhertz")
    print("  Halving a small interaction angle scales the leading")
    print("  amplitude by 1/2 and the added dephasing rate by 1/4.")
    for k in range(50, 101):
        monitor(F(k, 100))
    table = monitor(F(55, 100), report=True)
    rare_events()
    for bits in ("010", "101"):
        if [bits[0] != bits[1], bits[1] != bits[2]] != [True, True]:
            raise ArithmeticError("Incorrect bit-flip syndrome.")
    scoring(table)
    print("\nSection 12. Hypothetical additional dephasing")
    for r in (F(0), F(1, 2), F(1)):
        # Choose a nonzero control correlation solely for illustration.
        baseline = F(9, 10)
        cued = (1-r)*baseline + r*0
        check(1-cued/baseline, r, "Dephasing fraction")
        print(f"  r = {float(r):.2f} gives C_cue / C_control = {float(cued/baseline):.2f}")
    print("\nAll consistency checks passed.")


if __name__ == "__main__":
    main()
