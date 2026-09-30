# Usage: python3 bench_python.py <dir with efficient_kan.py and pykan> <threads>
import sys, time, numpy as np, torch
sys.path.insert(0, sys.argv[1])
torch.set_num_threads(int(sys.argv[2]))
from efficient_kan import KAN as EKAN
from kan import KAN as PyKAN
rng = np.random.default_rng(1); n, p = 20000, 10
X = rng.uniform(-1, 1, (n, p)); y = np.sin(np.pi*X[:,0]) + X[:,1]**2 + X[:,2]*X[:,3] + rng.normal(0, .1, n)
X = torch.tensor(X, dtype=torch.float64); y = torch.tensor(y, dtype=torch.float64)[:, None]
torch.set_default_dtype(torch.float64)
def run(model, epochs=5, bs=256):
    opt = torch.optim.Adam(model.parameters(), lr=0.01)
    t = time.time()
    for e in range(epochs):
        perm = torch.randperm(n)
        for s in range(0, n, bs):
            idx = perm[s:s+bs]
            opt.zero_grad(); loss = ((model(X[idx]) - y[idx])**2).mean(); loss.backward(); opt.step()
    return time.time() - t
for shape, G in [([10,16,1], 10), ([10,16,1], 50), ([10,32,32,1], 10)]:
    ek = EKAN(shape, grid_size=G, spline_order=3).double()
    pk = PyKAN(width=shape, grid=G, k=3, seed=1, auto_save=False, device='cpu', ckpt_path=sys.argv[1]+'/ckpt'); pk.speed()
    print(f"{str(shape):14s} G={G:3d}  efficient-kan {run(ek):6.2f}s   pykan {run(pk):6.2f}s", flush=True)
