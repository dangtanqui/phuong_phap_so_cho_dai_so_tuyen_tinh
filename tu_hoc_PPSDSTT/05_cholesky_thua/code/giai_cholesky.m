function x = giai_cholesky(A, b)
% GIAI_CHOLESKY  Giải A*x = b với A đối xứng xác định dương, qua A = L*L'.
%   Ba bước:  (1) L = cholesky_tay(A)            ~ n^3/3 flop
%             (2) thế xuôi   L*y  = b            ~ n^2 flop
%             (3) thế ngược  L'*x = y            ~ n^2 flop
%   b có thể có nhiều cột (nhiều vế phải dùng chung một lần phân rã).
  L = cholesky_tay(A);
  n = size(A, 1);
  y = zeros(size(b));
  for i = 1:n                       % thế xuôi: từ trên xuống
    y(i,:) = (b(i,:) - L(i,1:i-1) * y(1:i-1,:)) / L(i,i);
  end
  x = zeros(size(b));
  for i = n:-1:1                    % thế ngược với L' (tam giác trên)
    x(i,:) = (y(i,:) - L(i+1:n,i)' * x(i+1:n,:)) / L(i,i);
  end
end
