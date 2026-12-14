"""Two-joint truss. Run with Python 3 and NumPy. No files written."""
import numpy as np

# Each column is a separate static load, ordered Lx,Ly,Rx,Ry.
F = np.array([[0,-1,0,-1],[0,-1,0,0],[0,0,0,-1],
              [.6,-1,.6,-1],[-.6,-1,-.6,-1],[1,0,-1,0]]).T
EDGES = [(0,2),(0,3),(1,3),(1,4),(0,1),(0,5)]


def geometry(h, k):
    nodes = np.array([[1,h],[3,k],[0,0],[2,0],[4,0],[0,3.]])
    B = np.zeros((6,4))
    lengths = []
    for i,(a,b) in enumerate(EDGES):
        d = nodes[a]-nodes[b]
        lengths.append(np.linalg.norm(d))
        B[i,2*a:2*a+2] = d/lengths[-1]
        if b < 2:
            B[i,2*b:2*b+2] = -d/lengths[-1]
    return B, np.array(lengths)


def solve(B, weights):
    # weights = axial flexibility, E = 1
    W = B.T/weights
    return W.T @ np.linalg.solve(W @ B, F)


def best_line(Y):
    """Minimize max_j (base_j + (normal . vector_j)^2) on the unit circle."""
    base, x, y = Y
    a, b, c = base+(x*x+y*y)/2, (x*x-y*y)/2, x*y
    # Every smooth extremum or pairwise crossing of the upper envelope.
    phi = np.arctan2(c,b)
    i,j = np.triu_indices(len(a),1)
    u,v = b[i]-b[j], c[i]-c[j]
    r = np.hypot(u,v)
    use = (r>0) & (abs(a[j]-a[i])<=r)
    t = np.arctan2(v[use],u[use])
    s = np.arccos(np.clip((a[j]-a[i])[use]/r[use],-1,1))
    angles = np.r_[phi,phi+np.pi,t+s,t-s,0.]/2
    normals = np.array([np.cos(angles), np.sin(angles)])
    worst = (base[:,None]+(Y[1:].T@normals)**2).max(axis=0)
    return normals[:,worst.argmin()]


def evaluate(h,k,ratio,mode):
    B,L = geometry(h,k)
    areas = np.array([1,1,1,1,ratio,1./ratio])
    areas /= L@areas
    w = L/areas
    Q = solve(B,w)
    Q0 = solve(B,np.ones(6) if mode=='norm' else L)
    # Columns of Z span null(B.T) and are orthonormal in the energy metric.
    N = np.linalg.svd(B.T)[2][4:].T
    Z = N @ np.linalg.inv(np.linalg.cholesky(N.T@(w[:,None]*N)).T)
    X = Z.T@(w[:,None]*(Q-Q0))
    def energy(q):
        assert np.max(abs(B.T@q-F)) < 1e-10
        return (w[:,None]*q**2).sum(axis=0)
    J = energy(Q)
    assert np.allclose(J,(F*np.linalg.solve((B.T/w)@B,F)).sum(axis=0))
    assert abs(L@areas-1)<1e-12
    n = best_line(np.vstack((J,X)))
    line = np.array([-n[1],n[0]])
    C = Q0 + np.outer(Z@line,line@X)
    U = energy(C)
    assert np.allclose(U,J+(n@X)**2,rtol=1e-11,atol=1e-11)
    m = best_line(np.vstack((np.ones_like(J),X/np.sqrt(J))))
    rel = energy(Q0+Z@((np.eye(2)-np.outer(m,m))@X))/J-1
    # One independent steepest descent step per load in raw null coordinates.
    H = N.T@(w[:,None]*N)
    g = N.T@(w[:,None]*Q0)
    scale = (g*g).sum(axis=0)/np.maximum((g*(H@g)).sum(axis=0),1e-100)
    step = energy(Q0-N@(g*scale))
    return (h,k,ratio,J.max(),energy(Q0).max(),U.max(),
            max(rel),max(step/J-1),max(energy(Q0)/J-1))


def sweep(mode):
    return np.array([evaluate(i/20,j/20,r,mode)
                     for i in range(12,41) for j in range(12,41)
                     for r in (.5,.75,1,1.25,1.5,2)])

if __name__ == '__main__':
    A = sweep('norm')
    labels = ('h','k','ratio','physical','uncorrected','rank1_absolute',
              'rank1_relative','step_relative','uncorrected_relative')
    print(len(A),'designs',*labels)
    np.set_printoptions(precision=10,linewidth=180)
    for i in (3,4,5):
        print('minimum',labels[i],A[A[:,i].argmin()])
    for budget in (0,.001,.01,.05):
        S = A[A[:,3]<=A[:,3].min()*(1+budget)]
        for i in (6,7):
            print('budget',budget,'count',len(S),labels[i],S[S[:,i].argmin()])
    x = A[A[:,3].argmin(),:3]
    print('uniform reference (full solve)',evaluate(*x,'uniform'))

