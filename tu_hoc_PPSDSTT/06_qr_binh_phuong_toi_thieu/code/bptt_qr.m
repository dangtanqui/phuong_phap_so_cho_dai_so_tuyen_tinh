function [x, r_norm] = bptt_qr(A, b)
% BPTT_QR  Bình phương tối thiểu min ||A*x - b|| bằng QR Householder.
%   Bước 1: [~, R, V] = householder_qr(A)
%   Bước 2: c = Q'*b, tính bằng cách áp lần lượt H_1, ..., H_n lên b
%           (không cần tạo Q).
%   Bước 3: giải R*x = c(1:n) bằng thế ngược.
%   r_norm = ||A*x - b|| = ||c(n+1:m)||  (phần Q không "với tới" được).
  [m, n] = size(A);
  [~, R, V] = householder_qr(A);
  c = b(:);
  for k = 1:n
    v = V(k:m, k);
    c(k:m) = c(k:m) - 2 * v * (v' * c(k:m));
  end
  x = zeros(n, 1);
  for i = n:-1:1                              % thế ngược
    x(i) = (c(i) - R(i, i+1:n) * x(i+1:n)) / R(i, i);
  end
  r_norm = norm(c(n+1:m));
end
