"""Dự án 1 (Python): Ridge giải 4 cách trên load_diabetes + đặc trưng bậc hai.
Chạy trong thư mục bài 11:  python code/du_an_1_ridge.py
Ghi code/ridge_ref.csv (nghiệm tham chiếu) để script Octave dùng lại."""
import time
from fractions import Fraction
import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular, qr
from scipy.sparse.linalg import LinearOperator, cg
from sklearn.preprocessing import PolynomialFeatures
from sklearn.linear_model import Ridge

# ---- Bước 1: dữ liệu
D = np.loadtxt("code/diabetes.csv", delimiter=",")
X, y = D[:, :10], D[:, 10]
F = PolynomialFeatures(2, include_bias=False).fit_transform(X)   # 10 + 55 = 65 cột
Fc, yc = F - F.mean(0), y - y.mean()
m, p = Fc.shape
U, s, Vt = np.linalg.svd(Fc, full_matrices=False)
print("F:", F.shape, f" cond(Fc) = {s[0] / s[-1]:.1e}")

# ---- Nghiệm tham chiếu: tinh chỉnh lặp với phần dư tính CHÍNH XÁC (số hữu tỉ)
XF = [[Fraction(v) for v in row] for row in Fc]
yF = [Fraction(v) for v in yc]
def grad_chinh_xac(w, a):                      # Fc'(yc - Fc w) - a w, không làm tròn
    wF = [Fraction(v) for v in w]
    r = [yF[i] - sum(XF[i][j] * wF[j] for j in range(p)) for i in range(m)]
    return np.array([float(sum(XF[i][j] * r[i] for i in range(m)) - Fraction(a) * wF[j])
                     for j in range(p)])
def ridge_svd(a):
    return Vt.T @ ((s / (s**2 + a)) * (U.T @ yc))
def tham_chieu(a):
    w = ridge_svd(a)
    for _ in range(2):
        w = w + Vt.T @ ((Vt @ grad_chinh_xac(w, a)) / (s**2 + a))
    return w

# ---- Bước 2: bốn cách, so với tham chiếu
def ridge_chol(a):
    return cho_solve(cho_factor(Fc.T @ Fc + a * np.eye(p)), Fc.T @ yc)
def ridge_qr(a):
    Q, R = qr(np.vstack([Fc, np.sqrt(a) * np.eye(p)]), mode="economic")
    return solve_triangular(R, Q.T @ np.concatenate([yc, np.zeros(p)]))
def ridge_cg(a, tol=1e-10):
    A = LinearOperator((p, p), matvec=lambda v: Fc.T @ (Fc @ v) + a * v)
    dem = [0]
    w, _ = cg(A, Fc.T @ yc, rtol=tol, maxiter=5000,
              callback=lambda xk: dem.__setitem__(0, dem[0] + 1))
    return w, dem[0]

alphas = [1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10]
REF = np.column_stack([tham_chieu(a) for a in alphas])
np.savetxt("code/ridge_ref.csv", REF, delimiter=",", fmt="%.17g")
sai = lambda w, wr: np.linalg.norm(w - wr) / np.linalg.norm(wr)
print("  alpha  kappa      Cholesky  QR       SVD      CG      vong")
for t, a in enumerate(alphas):
    wr = REF[:, t]
    wg, k = ridge_cg(a)
    print(f"{a:7.0e} {(s[0]**2 + a) / (s[-1]**2 + a):8.1e}  {sai(ridge_chol(a), wr):8.1e}"
          f" {sai(ridge_qr(a), wr):8.1e} {sai(ridge_svd(a), wr):8.1e} {sai(wg, wr):8.1e} {k:5d}")

# ---- Bước 4: các solver của sklearn cho đúng các thuật toán trên
print("sklearn, alpha = 1e-6:")
for solver in ["cholesky", "svd", "lsqr", "sparse_cg"]:
    mo_hinh = Ridge(alpha=1e-6, solver=solver, tol=1e-12, max_iter=20000).fit(F, y)
    print(f"  {solver:9s}: sai so {sai(mo_hinh.coef_, REF[:, 3]):.1e}")

# ---- Bước 3: thời gian trên bài toán lớn hơn (dữ liệu tổng hợp, seed cố định)
rng = np.random.default_rng(0)
m2, p2, a = 20000, 400, 1.0
Xb = rng.standard_normal((m2, p2)) * np.linspace(1, 10, p2)
yb = Xb @ rng.standard_normal(p2) + rng.standard_normal(m2)
def do_gio(f):                                  # thời gian nhỏ nhất của 3 lần chạy
    tg = []
    for _ in range(3):
        t = time.perf_counter(); w = f(); tg.append(time.perf_counter() - t)
    return w, min(tg)
w1, t1 = do_gio(lambda: cho_solve(cho_factor(Xb.T @ Xb + a * np.eye(p2)), Xb.T @ yb))
def qr_bb():
    Q, R = qr(np.vstack([Xb, np.sqrt(a) * np.eye(p2)]), mode="economic")
    return solve_triangular(R, Q.T @ np.concatenate([yb, np.zeros(p2)]))
w2, t2 = do_gio(qr_bb)
def svd_bb():
    U2, s2, Vt2 = np.linalg.svd(Xb, full_matrices=False)
    return Vt2.T @ ((s2 / (s2**2 + a)) * (U2.T @ yb))
w3, t3 = do_gio(svd_bb)
def cg_bb():
    A = LinearOperator((p2, p2), matvec=lambda v: Xb.T @ (Xb @ v) + a * v)
    dem = [0]
    w = cg(A, Xb.T @ yb, rtol=1e-10, maxiter=1000,
           callback=lambda xk: dem.__setitem__(0, dem[0] + 1))[0]
    return w, dem[0]
(w4, k4), t4 = do_gio(cg_bb)
print(f"m={m2}, p={p2}: chol {t1:.2f}s  qr {t2:.2f}s  svd {t3:.2f}s  cg {t4:.2f}s ({k4} vong)")
print("lech lon nhat so voi chol:", max(np.abs(w - w1).max() for w in (w2, w3, w4)))
