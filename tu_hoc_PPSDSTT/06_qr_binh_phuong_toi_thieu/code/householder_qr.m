function [Q, R, V] = householder_qr(A)
% HOUSEHOLDER_QR  Phân rã QR bằng phép phản xạ Householder.
%   A : m x n (m >= n).  Kết quả (dạng rút gọn):
%   Q : m x n cột trực chuẩn,  R : n x n tam giác trên,  A = Q*R.
%   V : m x n, cột k chứa vector Householder v_k (chuẩn hoá ||v_k|| = 1),
%       H_k = I - 2*v_k*v_k'.  Thư viện thật chỉ lưu V, không tạo Q.
%   Bước k: phản xạ x = A(k:m,k) thành (-sign(x1)*||x||, 0, ..., 0).
%   Chi phí tạo R: ~ 2mn^2 - 2n^3/3 flop.
  [m, n] = size(A);
  V = zeros(m, n);
  for k = 1:n
    x = A(k:m, k);
    s = sign(x(1));  if s == 0, s = 1; end
    v = x;
    v(1) = x(1) + s * norm(x);       % cộng cùng dấu: tránh triệt tiêu (bài 03)
    v = v / norm(v);
    % áp dụng H_k = I - 2 v v' lên phần còn lại của A (không tạo ma trận H_k)
    A(k:m, k:n) = A(k:m, k:n) - 2 * v * (v' * A(k:m, k:n));
    V(k:m, k) = v;
  end
  R = triu(A(1:n, 1:n));
  % Q = H_1 H_2 ... H_n áp lên n cột đầu của I (chỉ để minh hoạ/kiểm tra)
  Q = eye(m, n);
  for k = n:-1:1
    v = V(k:m, k);
    Q(k:m, :) = Q(k:m, :) - 2 * v * (v' * Q(k:m, :));
  end
end
