"""Tạo dữ liệu cho ba dự án của bài 11 (chạy MỘT lần trong thư mục bài 11):
    python code/tao_du_lieu.py
Sinh ra trong thư mục code/:
  diabetes.csv   : load_diabetes (442 x 10 đặc trưng + cột y), như bài 05
  anh_hoa.png    : ảnh mẫu flower.jpg của sklearn, chuyển sang ảnh xám 427 x 640
  do_thi_web.csv : đồ thị "web" tự sinh 5000 nút (seed cố định), mỗi dòng "nguon,dich"
                   (đánh số từ 1 cho Octave)
Không cần Internet: mọi dữ liệu đều có sẵn trong scikit-learn hoặc tự sinh.
"""
import numpy as np
from PIL import Image
from sklearn.datasets import load_diabetes, load_sample_image

# 1. Dữ liệu tiểu đường (bài 04, 05, 06)
X, y = load_diabetes(return_X_y=True)
np.savetxt("code/diabetes.csv", np.column_stack([X, y]), delimiter=",")

# 2. Ảnh xám (cùng công thức với bài 08)
im = load_sample_image("flower.jpg").astype(float)
A = np.round(0.299 * im[:, :, 0] + 0.587 * im[:, :, 1] + 0.114 * im[:, :, 2])
Image.fromarray(A.astype(np.uint8), mode="L").save("code/anh_hoa.png")   # PNG xám 8 bit

# 3. Đồ thị web: n trang, mỗi trang có số link ra ~ Poisson(6);
#    trang đích được chọn theo "độ nổi tiếng" giảm dần kiểu luật luỹ thừa,
#    4% trang là trang cụt (không có link ra).
rng = np.random.default_rng(2024)
n = 5000
noi_tieng = 1.0 / np.arange(1, n + 1) ** 0.9
noi_tieng = noi_tieng[rng.permutation(n)]
noi_tieng /= noi_tieng.sum()
canh = []
for i in range(n):
    if rng.random() < 0.04:
        continue                                  # trang cụt
    d = max(1, rng.poisson(6))
    dich = rng.choice(n, size=d, replace=False, p=noi_tieng)
    for j in dich:
        if j != i:
            canh.append((i + 1, j + 1))
canh = np.array(canh)
np.savetxt("code/do_thi_web.csv", canh, fmt="%d", delimiter=",")
print("diabetes:", X.shape, " anh:", A.shape, " do thi:", n, "nut,", len(canh), "canh")
