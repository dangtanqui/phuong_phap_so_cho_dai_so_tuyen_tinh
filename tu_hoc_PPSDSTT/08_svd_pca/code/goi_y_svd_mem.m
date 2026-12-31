function R_hat = goi_y_svd_mem(R, co_diem, k, lam, soVong)
% GOI_Y_SVD_MEM  Bản "mềm" của goi_y_svd (ý tưởng soft-impute):
%   giống goi_y_svd nhưng mỗi giá trị kỳ dị bị trừ đi lam (và cắt ở 0)
%   trước khi dựng lại ma trận, để dự đoán bớt "quá tay".
%   R_hat = goi_y_svd_mem(R, co_diem, k, lam, soVong)
%   lam = 0 cho lại đúng goi_y_svd.
  if nargin < 5, soVong = 200; end
  F = R;
  for j = 1:columns(R)
    F(~co_diem(:, j), j) = mean(R(co_diem(:, j), j));   % điền tạm trung bình phim
  end
  for t = 1:soVong
    [U, S, V] = svd(F, 'econ');
    s = max(diag(S) - lam, 0);                          % co giá trị kỳ dị
    R_hat = U(:, 1:k) * diag(s(1:k)) * V(:, 1:k)';
    F(~co_diem) = R_hat(~co_diem);
  end
end
