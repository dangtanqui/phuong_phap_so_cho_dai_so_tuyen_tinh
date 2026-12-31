"""Dự án 3 (Python): PageRank trên đồ thị thưa 5000 nút.
Chạy trong thư mục bài 11:  python code/du_an_3_pagerank.py  (vẽ hinh/du_an3_hoi_tu.png)"""
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve, spsolve_triangular, gmres
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

E = np.loadtxt("code/do_thi_web.csv", delimiter=",", dtype=int) - 1   # về chỉ số từ 0
n, alpha = 5000, 0.85
W = sp.csr_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n))
bac_ra = np.asarray(W.sum(axis=1)).ravel()
cut = bac_ra == 0
d = np.where(cut, 0.0, 1.0 / np.maximum(bac_ra, 1))
H = (W.T @ sp.diags(d)).tocsr()                     # H[i,j] = 1/bac_ra(j) nếu j -> i

# 1. Phương pháp luỹ thừa (như pagerank.m của bài 07)
t = time.perf_counter()
r = np.full(n, 1 / n); ls_luythua = []
for k in range(1, 1001):
    r_moi = alpha * (H @ r) + (alpha * r[cut].sum() + 1 - alpha) / n
    ls_luythua.append(np.abs(r_moi - r).sum())
    r = r_moi
    if ls_luythua[-1] <= 1e-10:
        break
print(f"luy thua : {k} vong, {time.perf_counter() - t:.3f} s")

# 2. Giải trực tiếp hệ thưa (I - alpha H) x = 1
A = (sp.identity(n, format="csc") - alpha * H).tocsc()
b = np.ones(n)
t = time.perf_counter(); x = spsolve(A, b); r_tt = x / x.sum()
print(f"truc tiep: {time.perf_counter() - t:.3f} s, lech luy thua {np.abs(r - r_tt).sum():.1e}")

# 3. Jacobi, Gauss-Seidel, GMRES trên cùng hệ (lưu phần dư tương đối)
def jacobi(A, b, tol=1e-10):
    x, ls = np.zeros(n), []
    while True:
        x = x + (b - A @ x)                         # đường chéo của A bằng 1
        ls.append(np.linalg.norm(b - A @ x) / np.linalg.norm(b))
        if ls[-1] < tol: return x, ls
def gauss_seidel(A, b, tol=1e-10):
    M, U = sp.tril(A, format="csr"), sp.triu(A, 1, format="csr")
    x, ls = np.zeros(n), []
    while True:
        x = spsolve_triangular(M, b - U @ x, lower=True)
        ls.append(np.linalg.norm(b - A @ x) / np.linalg.norm(b))
        if ls[-1] < tol: return x, ls
xj, ls_j = jacobi(A, b)
xg, ls_g = gauss_seidel(A, b)
ls_m = []
xm, _ = gmres(A, b, rtol=1e-10, restart=200, maxiter=1,
              callback=lambda pr: ls_m.append(pr), callback_type="pr_norm")
for ten, xx, ls in [("Jacobi", xj, ls_j), ("Gauss-Seidel", xg, ls_g), ("GMRES", xm, ls_m)]:
    print(f"{ten:12s}: {len(ls):3d} vong, lech {np.abs(xx / xx.sum() - r_tt).sum():.1e}")

# 4. Đối chiếu networkx (cũng là luỹ thừa trên ma trận thưa)
G = nx.DiGraph(); G.add_nodes_from(range(n)); G.add_edges_from(E.tolist())
pr = nx.pagerank(G, alpha=alpha, tol=1e-12)
print("networkx lech:", f"{np.abs(np.array([pr[i] for i in range(n)]) - r_tt).sum():.1e}")
print("top 8:", (np.argsort(-r_tt)[:8] + 1).tolist())

plt.figure(figsize=(6.4, 3.6))
plt.semilogy(range(1, len(ls_luythua) + 1), ls_luythua, label="luỹ thừa (‖r_{k+1}−r_k‖₁)")
plt.semilogy(range(1, len(ls_j) + 1), ls_j, label="Jacobi (phần dư)")
plt.semilogy(range(1, len(ls_g) + 1), ls_g, label="Gauss–Seidel (phần dư)")
plt.semilogy(range(1, len(ls_m) + 1), ls_m, label="GMRES (phần dư)")
plt.xlabel("số vòng lặp"); plt.grid(alpha=0.3); plt.legend(fontsize=9)
plt.tight_layout(); plt.savefig("hinh/du_an3_hoi_tu.png", dpi=110)
