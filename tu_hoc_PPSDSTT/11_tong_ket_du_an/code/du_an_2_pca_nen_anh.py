"""Dự án 2 (Python): nén ảnh bằng SVD, PCA từ đầu, so với scikit-learn.
Chạy trong thư mục bài 11:  python code/du_an_2_pca_nen_anh.py  (vẽ hình vào hinh/)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
from scipy.sparse.linalg import svds
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestCentroid

# ---- Bước 1: nén ảnh
A = np.asarray(Image.open("code/anh_hoa.png"), dtype=float)
m, n = A.shape
U, s, Vt = np.linalg.svd(A, full_matrices=False)
def hang_k(k):
    return np.clip((U[:, :k] * s[:k]) @ Vt[:k], 0, 255)
for k in [10, 25, 50, 100]:
    psnr = 10 * np.log10(255**2 / np.mean((A - hang_k(k))**2))
    print(f"k={k:3d}: PSNR {psnr:.1f} dB, luu {100 * k * (m + n + 1) / (m * n):.1f}%")
fig, ax = plt.subplots(1, 4, figsize=(13, 2.9))
for a, k in zip(ax, [0, 10, 32, 100]):
    a.imshow(A if k == 0 else hang_k(k), cmap="gray", vmin=0, vmax=255)
    a.set_title("ảnh gốc" if k == 0 else f"hạng k = {k}", fontsize=11)
    a.axis("off")
fig.tight_layout(); fig.savefig("hinh/du_an2_nen_anh.png", dpi=110)

# ---- Bước 2: svds chỉ tính 25 giá trị kỳ dị lớn nhất
s25 = np.sort(svds(A, k=25, random_state=0)[1])[::-1]
print("svds lech:", np.abs(s25 - s[:25]).max())

# ---- Bước 3-4: PCA trên chữ số
D = np.loadtxt("../08_svd_pca/code/digits.csv", delimiter=",")
X, y = D[:, :64], D[:, 64]
Xtr, ytr, Xte, yte = X[:1500], y[:1500], X[1500:], y[1500:]
mu = Xtr.mean(0)
_, sv, Vt2 = np.linalg.svd(Xtr - mu, full_matrices=False)
ks, ss, acc, acc_sk = [2, 5, 10, 20, 30, 40, 64], [], [], []
for k in ks:
    W = Vt2[:k].T
    Ztr, Zte = (Xtr - mu) @ W, (Xte - mu) @ W
    ss.append(np.linalg.norm(Xte - (mu + Zte @ W.T)) / np.linalg.norm(Xte - mu))
    C = np.array([Ztr[ytr == c].mean(0) for c in range(10)])
    du_doan = np.argmin(((Zte[:, None, :] - C[None]) ** 2).sum(2), axis=1)
    acc.append(np.mean(du_doan == yte))
    pca = PCA(n_components=k, svd_solver="full").fit(Xtr)            # đối chiếu sklearn
    nc = NearestCentroid().fit(pca.transform(Xtr), ytr)
    acc_sk.append(nc.score(pca.transform(Xte), yte))
print("do chinh xac tu viet:", np.round(acc, 4))
print("do chinh xac sklearn:", np.round(acc_sk, 4))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
ax[0].plot(ks, ss, "o-"); ax[0].set_xlabel("số thành phần k"); ax[0].set_title("sai số tái tạo (tập kiểm tra)")
ax[1].plot(ks, acc, "s-", color="C2"); ax[1].set_xlabel("số thành phần k"); ax[1].set_title("độ chính xác tâm gần nhất")
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("hinh/du_an2_pca.png", dpi=110)

# ---- Bước 5: các svd_solver của sklearn PCA cho cùng hướng
for solver in ["full", "covariance_eigh", "arpack", "randomized"]:
    p = PCA(n_components=10, svd_solver=solver, random_state=0).fit(Xtr)
    lech = np.abs(np.abs(np.sum(p.components_ * Vt2[:10], axis=1)) - 1).max()
    print(f"{solver:16s} lech |cos| = {lech:.1e}")
