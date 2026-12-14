"""Run with Python, NumPy and SciPy. Optional argument: output CSV path (created exclusively)."""
import os
for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import csv
import sys
import time
from itertools import product
from statistics import median
import numpy as np
from scipy.linalg import solve_triangular

RANKS = (1, 4, 8, 16, 32)
STEPS = (1, 2, 4, 8, 16)
M = 48
LIMIT = 1.01  # multiplier for the independently supplied common compliance cap


def model(design):
    warp, taper, brace = design
    nodes = np.array([(i, j + warp*np.sin(np.pi*i/14)*np.sin(np.pi*j/7))
                      for i in range(15) for j in range(8)])
    edges = [(8*i+j,8*(i+di)+j+dj) for i in range(15) for j in range(8)
             for di,dj in ((1,0),(0,1),(1,1),(1,-1))
             if i+di<15 and 0<=j+dj<8 and (i or di)]
    B = np.zeros((len(edges),240))
    area, lengths = [], []
    for e,(a,b) in enumerate(edges):
        v = nodes[b]-nodes[a]
        length = np.linalg.norm(v)
        B[e,2*a:2*a+2], B[e,2*b:2*b+2] = -v/length, v/length
        lengths.append(length)
        area.append(np.exp(taper*(1-(a//8+b//8)/14)) *
                    (brace if abs(b-a) in (7,9) else 1.))
    L = np.array(lengths)
    A = np.array(area)/(L@area)
    idx = [2*(8*(i-1)+j)+axis for i in range(3,15) for j in (0,7) for axis in (0,1)]
    return B[:,16:], L/A, np.eye(224)[:,idx]


def prepare(data):
    B,w,F = data
    Q,R = np.linalg.qr(B, mode='complete')
    d = B.shape[1]
    q0 = Q[:,:d] @ solve_triangular(R[:d].T,F,lower=True)
    return q0, Q[:,d:].copy()


def elastic(data):
    B,w,F = data
    D = B.T/w
    u = np.linalg.solve(D@B,F)
    return D.T@u, (F*u).sum(axis=0)


def generate(data, cache):
    _,w,_ = data
    q0,N = cache
    exact,J = elastic(data)
    yield 'base',0,b''
    yield 'full',0,exact.astype('<f8').tobytes()
    yield 'solve',0,b''
    # Relative energy POD. Store physical directions to avoid a QR basis convention.
    root = np.sqrt(w[:,None])
    U,s,V = np.linalg.svd(root*(exact-q0)/np.sqrt(J),full_matrices=False)
    for r in RANKS:
        left = U[:,:r]/root
        right = s[:r,None]*V[:r]*np.sqrt(J)
        yield 'pod',r,np.r_[left.ravel(),right.ravel()].astype('<f8').tobytes()
    q = q0.copy()
    alphas = []
    for k in range(1,max(STEPS)+1):
        g = N@(N.T@(w[:,None]*q))
        alpha = (g*g).sum(axis=0)/np.maximum((w[:,None]*g*g).sum(axis=0),1.e-100)
        q -= g*alpha
        alphas.append(alpha)
        if k in STEPS:
            yield 'step',k,np.array(alphas,dtype='<f8').tobytes()
            yield 'auto',k,b''


def replay(data, cache, method, k, payload, cap):
    """Checker has no access to reference forces or true compliance."""
    B,w,F = data
    values = np.frombuffer(payload,dtype='<f8')
    if method == 'full':
        q = values.reshape(B.shape[0],M)
    elif method == 'solve':
        q = elastic(data)[0]
    else:
        if cache is None:
            if method in ('pod','base','greedy'):
                cache = (B @ np.linalg.solve(B.T@B,F),None)
            else:
                cache = prepare(data)
        q0,N = cache
        if method == 'base':
            q = q0
        elif method in ('pod','greedy'):
            p = k*len(w)
            q = q0 + values[:p].reshape(-1,k)@values[p:].reshape(k,M)
        elif method in ('step','auto'):
            q = q0.copy()
            for i in range(k):
                g = N@(N.T@(w[:,None]*q))
                if method == 'auto':
                    alpha = (g*g).sum(axis=0)/np.maximum((w[:,None]*g*g).sum(axis=0),1.e-100)
                else:
                    alpha = values[i*M:(i+1)*M]
                q -= g*alpha
        else:
            raise ValueError(method)
    err = np.max(np.abs(B.T@q-F))
    bound = (w[:,None]*q*q).sum(axis=0)
    if not (err < 1.e-9 and np.isfinite(bound).all()):
        raise ValueError('invalid force evidence')
    return bound, bool(np.all(bound <= cap)), err


def screen(design):
    data = model(design)
    cache = prepare(data)
    J = elastic(data)[1]
    row = {'design':design, 'J':max(J)}
    for method,k,payload in generate(data,cache):
        if (method,k) in [('pod',8),('step',4)]:
            U,_,_ = replay(data,cache,method,k,payload,np.inf)
            row[method] = max(U/J-1)
    return row


def bench(label, design, cap):
    data = model(design)
    cache = prepare(data)
    J = elastic(data)[1]
    jobs = list(generate(data,cache))
    # Greedy projection stops as soon as all upper bounds pass the common cap.
    if max(J) <= cap:
        q0 = cache[0]
        root = np.sqrt(data[1][:,None])
        X = root*(elastic(data)[0]-q0)
        basis = []
        while True:
            bounds = J+(X*X).sum(axis=0)
            if max(bounds)<=cap:
                break
            v = X[:,bounds.argmax()]
            v = v/np.linalg.norm(v)
            basis.append(v)
            X = X-np.outer(v,v@X)
            if len(basis)>M:
                raise ArithmeticError("unresolved cap")
        if basis:
            L = np.column_stack(basis)
            R = L.T@(root*(elastic(data)[0]-q0))
            jobs.append(('greedy',len(basis),np.r_[(L/root).ravel(),R.ravel()].astype('<f8').tobytes()))
    timings = {}
    for job in jobs:
        assert np.allclose(replay(data,None,*job,cap)[0],replay(data,cache,*job,cap)[0],rtol=1e-10,atol=0)
    try:
        replay(data,None,'full',0,bytes(len(data[1])*M*8),cap)
    except ValueError:
        pass
    else:
        raise AssertionError('zero forces should fail equilibrium')
    for cold in (False,True):
        rng = np.random.default_rng(71)
        for rep in range(12 if cold else 32):
            for index in rng.permutation(len(jobs)):
                method,k,payload = jobs[index]
                c = None if cold else cache
                start = time.perf_counter_ns()
                replay(data,c,method,k,payload,cap)
                elapsed = (time.perf_counter_ns()-start)/1e6
                if rep>=2:
                    timings.setdefault((method,k,cold),[]).append(elapsed)
    for method,k,payload in jobs:
        U,ok,err = replay(data,cache,method,k,payload,cap)
        assert min(U/J)>1-1e-9
        warm = timings[method,k,False]
        cold = timings[method,k,True]
        stored = 0 if method in ('full','solve') else cache[0].nbytes
        if method in ('auto','step'):
            stored += cache[1].nbytes
        yield dict(case=label,design=design,method=method,k=k,bytes=len(payload),
                   cache_bytes=stored,J=max(J),upper=max(U),cap=cap,passed=ok,
                   max_pct=100*max(U/J-1),mean_pct=100*np.mean(U/J-1),
                   residual=err,warm_ms=median(warm),cold_ms=median(cold),
                   warm_p90_ms=np.percentile(warm,90),cold_p90_ms=np.percentile(cold,90))


def main():
    grid = list(product((-.8,-.4,0.,.4,.8), (0.,.3,.6,.9,1.2), (.2,.3,.4,.5,.6,.75,1.,1.25,1.5)))
    results = [screen(d) for d in grid]
    best = min(results,key=lambda a:a['J'])
    cases = {'frozen':best['design']}
    print('physical',best)
    for budget in (.01,.05):
        eligible = [a for a in results if a['J']<=best['J']*(1+budget)]
        for method in ('pod','step'):
            win = min(eligible,key=lambda a:a[method])
            print(budget,len(eligible),method,win)
            if win['design'] not in cases.values():
                cases[method+str(round(100*budget))] = win['design']
    cap = LIMIT*best['J']
    rows = []
    for label,d in cases.items():
        data = model(d)
        q0,N = prepare(data)
        q,J = elastic(data)
        Y = np.sqrt(data[1][:,None])*(q-q0)/np.sqrt(J)
        s = np.linalg.svd(Y,compute_uv=False)
        print(label, 'dimension',N.shape,'rank',np.linalg.matrix_rank(Y),
              'tail8 fraction', sum(s[8:]**2)/sum(s**2),
              'cond',np.linalg.cond(N.T@(data[1][:,None]*N)))
        for row in bench(label,d,cap):
            rows.append(row)
            print(label,row['method'],row['k'],row['bytes'],
                  *(round(row[x],6) for x in ('max_pct','warm_ms','cold_ms')),row['passed'])
    if len(sys.argv)>1:
        with open(sys.argv[1],'x',newline='') as f:
            out = csv.DictWriter(f,fieldnames=rows[0])
            out.writeheader()
            out.writerows(rows)


if __name__ == '__main__':
    main()

