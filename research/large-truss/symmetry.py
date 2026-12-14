"""Replay the reflection-symmetric rank-one witness. Run beside large_truss.py."""
from large_truss import model, prepare, elastic, replay, np, time, median
for d in (.4,.5):
    data = model((0,.3,d))
    cache = prepare(data)
    q,J = elastic(data)
    root = np.sqrt(data[1][:,None])
    Y = root*(q-cache[0])
    cap = 1.01*max(elastic(model((0,.3,.4)))[1])
    u,v = Y[:,45],Y[:,47]
    angle = np.arccos(u@v/np.linalg.norm(u)/np.linalg.norm(v))
    radius = np.arcsin(np.sqrt(cap-J[45])/np.linalg.norm(u))
    h = (u+v)/np.linalg.norm(u+v)
    payload = np.r_[h/root[:,0],h@Y].astype('<f8').tobytes()
    print(d,'angle, radius (degrees)',np.degrees([angle,radius]))
    for c,count in ((cache,30),(None,10)):
        samples = []
        for _ in range(count+2):
            t = time.perf_counter_ns()
            U,ok,err = replay(data,c,'pod',1,payload,cap)
            samples.append((time.perf_counter_ns()-t)/1e6)
        assert ok
        print(len(payload),max(U),max(U/J-1),err,median(samples[2:]))

