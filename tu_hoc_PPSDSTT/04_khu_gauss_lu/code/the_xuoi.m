function y = the_xuoi(L, b)
% THE_XUOI  Giải hệ tam giác dưới L*y = b bằng thế xuôi (forward substitution).
%   Đi từ ẩn đầu xuống ẩn cuối: y(i) = (b(i) - sum_{j<i} L(i,j)*y(j)) / L(i,i).
%   Với L của phân rã LU (đường chéo bằng 1) phép chia là chia cho 1.
%   Chi phí: khoảng n^2 flop.
  n = length(b);
  y = zeros(n, 1);
  for i = 1:n
    if L(i,i) == 0
      error("the_xuoi: L(%d,%d) = 0, ma tran suy bien", i, i);
    end
    s = b(i) - L(i, 1:i-1) * y(1:i-1);
    y(i) = s / L(i,i);
  end
end
