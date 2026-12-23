"""Shared-pole vector AAA for matrix responses on a real frequency grid."""
import numpy as np


def predict(x, samples, targets):
    # Greedily add the knot with largest entrywise error. A shared
    # denominator keeps reciprocal entries on exactly the same support.
    scale = x[-1]-x[0]
    t = (targets-x[0])/scale
    x = (x-x[0])/scale
    y = samples.reshape(len(x), -1)
    err = np.max(abs(y-y.mean(axis=0)),axis=1)
    support = []
    for _ in range(min(24, (len(x)+1)//2)):
        support.append(int(err.argmax()))
        rest = np.setdiff1d(np.arange(len(x)),support)
        a,b = x[support],y[support]
        # Block Loewner least squares, reduced in chunks for many ports.
        c = 1/(x[rest,None]-a)
        r = np.empty((0,len(a)),complex)
        for i in range(0,len(rest),32):
            rows = rest[i:i+32]
            block = c[i:i+32,:,None]*(y[rows,None,:]-b)
            block = block.transpose(0,2,1).reshape(-1,len(a))
            r = np.linalg.qr(np.vstack((r,block)),mode="r")
        w = np.linalg.svd(r, full_matrices=len(r)<len(a))[2][-1].conj()

        def evaluate(points):
            basis = w/(points[:,None]-a)
            den = basis.sum(axis=1)
            bad = abs(den) <= 1e-12*np.sum(abs(basis),axis=1)
            result = (basis@b)/np.where(bad,1,den)[:,None]
            if bad.any():
                # Avoid artificial poles when the denominator cancels.
                right = np.searchsorted(x,points[bad]).clip(1,len(x)-1)
                left = right-1
                alpha = ((points[bad]-x[left])/(x[right]-x[left]))[:,None]
                result[bad] = y[left]*(1-alpha)+y[right]*alpha
            return result

        err[:] = -1.
        err[rest] = np.max(abs(evaluate(x[rest])-y[rest]),axis=1)
        if err.max() < 1e-11:
            break
    result = evaluate(t).reshape(len(t),*samples.shape[1:])
    # Nearest contraction in Frobenius norm at each predicted frequency.
    # This cannot certify passivity between samples or continuous-time stability.
    u,s,vh = np.linalg.svd(result,full_matrices=False)
    return (u*np.minimum(s,1.)[...,None,:])@vh
