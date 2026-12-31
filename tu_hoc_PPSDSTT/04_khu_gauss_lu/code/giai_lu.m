function X = giai_lu(L, U, P, B)
% GIAI_LU  Giải A*X = B khi đã có P*A = L*U (B có thể có nhiều cột).
%   A*x = b  <=>  L*U*x = P*b:  thế xuôi L*y = P*b, rồi thế ngược U*x = y.
%   Mỗi cột vế phải chỉ tốn khoảng 2n^2 flop (không phải phân rã lại).
  PB = P * B;
  X = zeros(size(U,2), size(B,2));
  for j = 1:size(B, 2)
    y = the_xuoi(L, PB(:, j));
    X(:, j) = the_nguoc(U, y);
  end
end
