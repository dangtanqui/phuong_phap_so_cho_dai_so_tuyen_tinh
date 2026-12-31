function [W, Z, ti_le, mu] = pca_svd(X, k)
% PCA_SVD  Phân tích thành phần chính bằng SVD (giống sklearn.decomposition.PCA).
%   [W, Z, ti_le, mu] = pca_svd(X, k)
%   X     : ma trận dữ liệu m x n (m quan sát, n đặc trưng)
%   k     : số thành phần chính giữ lại
%   W     : n x k, cột j = thành phần chính thứ j (vector đơn vị trong R^n)
%   Z     : m x k, toạ độ mới (điểm số) của từng quan sát = Xc * W
%   ti_le : 1 x k, tỉ lệ phương sai giải thích của từng thành phần
%   mu    : 1 x n, trung bình từng cột (để biến đổi dữ liệu mới: (Xmoi - mu) * W)
  [m, n] = size(X);
  mu = mean(X, 1);
  Xc = X - mu;                         % bước 1: trung tâm hoá (bắt buộc!)
  [U, S, V] = svd(Xc, 'econ');         % bước 2: SVD của dữ liệu đã trung tâm hoá
  s = diag(S);
  W = V(:, 1:k);                       % bước 3: hướng chính = vector kỳ dị phải
  Z = U(:, 1:k) .* s(1:k)';            % bước 4: điểm số = U*Sigma (= Xc*W)
  phuong_sai = s.^2 / (m - 1);         % phương sai theo từng hướng
  ti_le = (phuong_sai(1:k) / sum(phuong_sai))';
end
