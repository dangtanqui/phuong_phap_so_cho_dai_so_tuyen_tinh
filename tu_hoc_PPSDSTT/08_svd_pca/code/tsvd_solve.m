function [x, s] = tsvd_solve(A, b, k)
% TSVD_SOLVE  Bình phương tối thiểu bằng SVD cắt cụt.
%   [x, s] = tsvd_solve(A, b, k)
%   x = sum_{i=1..k} (u_i' * b / sigma_i) * v_i
%   - k = hạng của A  : nghiệm bình phương tối thiểu có chuẩn NHỎ NHẤT (= pinv(A)*b)
%   - k < hạng số     : bỏ các sigma_i nhỏ (khuếch đại nhiễu) -> nghiệm ổn định hơn
%   s : các giá trị kỳ dị của A (để chọn k)
  [U, S, V] = svd(A, 'econ');
  s = diag(S);
  k = min(k, numel(s));
  c = U(:, 1:k)' * b;          % toạ độ của b theo u_1..u_k
  x = V(:, 1:k) * (c ./ s(1:k));
end
