function [Ak, nang_luong, sai_so] = xap_xi_hang_k(A, k)
% XAP_XI_HANG_K  Xấp xỉ hạng k tốt nhất của A (định lý Eckart--Young).
%   [Ak, nang_luong, sai_so] = xap_xi_hang_k(A, k)
%   Ak         : sum_{i=1..k} sigma_i * u_i * v_i'  (cắt SVD sau k số hạng)
%   nang_luong : tỉ lệ "năng lượng" giữ lại = sum(sigma(1:k).^2) / sum(sigma.^2)
%   sai_so     : sai số tương đối theo chuẩn Frobenius ||A - Ak||_F / ||A||_F
  [U, S, V] = svd(A, 'econ');      % SVD rút gọn: U là m x r, S là r x r, V là n x r
  s = diag(S);
  k = min(k, numel(s));
  Ak = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';
  nang_luong = sum(s(1:k).^2) / sum(s.^2);
  sai_so = sqrt(sum(s(k+1:end).^2)) / sqrt(sum(s.^2));   % không cần tính A - Ak
end
