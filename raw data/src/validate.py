"""Check the saved starting points and both equality constraints independently."""
from itertools import product
import numpy as np
from scipy.special import gammaln, logsumexp
from solver import SOLAR
from starts import COUNT, write
from sweep import AXES, PERCENT, targets


def direct_log_shape(x):
    # Independent vectorized sum. Bound the decreasing tail at every energy.
    energy = SOLAR[:, 0]
    mixing = np.r_[x[12:14], 0.]
    parts = []
    for (c, d, s, w), log_q in zip(np.exp(x[:12]).reshape(3, 4), mixing-logsumexp(mixing)):
        n = 128
        while np.log(s/(n+1)) + d*(energy.max()-c-(n+.5)*d)/w**2 > -1:
            n *= 2
        # Beyond n the ratio is < exp(-1), so another 96 terms suffice.
        total = np.full(len(energy), -np.inf)
        for start in range(0, n+97, 128):
            k = np.arange(start, min(start+128, n+97))
            z = (energy[:, None] - c - k*d) / w
            block = logsumexp(k*np.log(s)-gammaln(k+1)-.5*z*z, axis=1)
            total = np.logaddexp(total, block)
        parts.append(total-s+log_q-np.log(np.sqrt(2*np.pi)*w))
    return logsumexp(parts, axis=0) + np.log(energy)


def check(folder, x, engine):
    if set(targets("all")) != set(targets("ideal")+targets("ere")+targets("kmap")):
        raise ValueError("Target union mismatch")
    # At fixed gap only ERE changes J0. Check all eight electrical masks.
    currents = np.array([engine.evaluate([8, .1, .9, .4, mask, 0], x[0])[0]["j0"]
                         for mask in range(8)])
    np.testing.assert_allclose(currents / currents[0], [1., 100.] * 4, rtol=1e-12)
    results = []
    for rank, state in enumerate(x):
        lf = direct_log_shape(state)
        for axis, pct in product(AXES, PERCENT):
            avt = axis == "AVT"
            row, _, _, spectrum = engine.evaluate([8, .1, .9, pct/100, 0, avt], state, spectrum=True)
            amp = row["log_amplitude"]
            np.testing.assert_allclose(spectrum[0], lf+amp, atol=1e-8, rtol=1e-10)
            transmission = np.exp(-np.exp(np.minimum(lf+amp+np.log(.10), 7.)))
            response = (.96**2*transmission/(1-.04**2*transmission**2)
                        if avt else .96*(1-transmission))
            error = abs(np.dot(response, SOLAR[:, 2+avt])-pct/100)
            if not error < 1e-7:
                raise ArithmeticError((rank, axis, pct, error))
            results.append((rank, axis, pct, amp, (lf.max()+amp)/np.log(10), error))
    if len(results) != COUNT*34 or set(r[:3] for r in results) != set(product(range(COUNT), AXES, PERCENT)):
        raise ValueError("Incomplete validation")
    write(folder/"target_checks.csv",
          ["rank", "axis", "target_pct", "log_amplitude", "log10_peak_grid_cm1", "error"], results)
    print(f"Verified {COUNT} inputs and {len(results)} targets. Max residual {max(r[-1] for r in results):.3g}.")
