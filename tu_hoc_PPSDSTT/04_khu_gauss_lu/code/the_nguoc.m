function x = the_nguoc(U, c)
% THE_NGUOC  Giải hệ tam giác trên U*x = c bằng thế ngược (back substitution).
%   Đi từ ẩn cuối lên ẩn đầu: x(i) = (c(i) - sum_{j>i} U(i,j)*x(j)) / U(i,i).
%   Chi phí: khoảng n^2 flop.
  n = length(c);
  x = zeros(n, 1);
  for i = n:-1:1
    if U(i,i) == 0
      error("the_nguoc: U(%d,%d) = 0, ma tran suy bien", i, i);
    end
    s = c(i) - U(i, i+1:n) * x(i+1:n);   % trừ phần đã biết
    x(i) = s / U(i,i);
  end
end
