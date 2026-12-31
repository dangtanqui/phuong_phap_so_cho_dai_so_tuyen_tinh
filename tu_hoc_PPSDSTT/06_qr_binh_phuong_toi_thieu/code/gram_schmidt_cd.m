function [Q, R] = gram_schmidt_cd(A)
% GRAM_SCHMIDT_CD  Gram–Schmidt CỔ ĐIỂN: A = Q*R (dạng rút gọn).
%   A : m x n, các cột độc lập tuyến tính (m >= n).
%   Q : m x n, các cột trực chuẩn;  R : n x n tam giác trên, đường chéo > 0.
%   Cột k: lấy a_k, trừ đi hình chiếu của CHÍNH a_k lên q_1..q_{k-1}
%   (mọi hệ số r_jk = q_j' * a_k tính cùng lúc từ a_k gốc), rồi chuẩn hoá.
%   Chi phí ~ 2mn^2 flop. Nhược điểm: mất trực giao khi A có số điều kiện lớn.
  [m, n] = size(A);
  Q = zeros(m, n);  R = zeros(n, n);
  for k = 1:n
    R(1:k-1, k) = Q(:, 1:k-1)' * A(:, k);     % các hệ số chiếu, dùng a_k gốc
    v = A(:, k) - Q(:, 1:k-1) * R(1:k-1, k);  % phần "mới" của a_k
    R(k, k) = norm(v);
    Q(:, k) = v / R(k, k);
  end
end
