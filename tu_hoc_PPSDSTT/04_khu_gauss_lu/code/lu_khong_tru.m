function [L, U] = lu_khong_tru(A)
% LU_KHONG_TRU  Phân rã A = L*U bằng khử Gauss KHÔNG chọn trụ.
%   L: tam giác dưới, đường chéo bằng 1, chứa các hệ số nhân l(i,k).
%   U: tam giác trên (ma trận sau khi khử).
%   Hỏng khi gặp trụ bằng 0; KHÔNG ỔN ĐỊNH khi gặp trụ rất nhỏ.
%   Chi phí: khoảng 2n^3/3 flop.
  n = size(A, 1);
  L = eye(n);
  U = A;
  for k = 1:n-1                       % bước k: khử cột k dưới đường chéo
    if U(k,k) == 0
      error("lu_khong_tru: tru U(%d,%d) = 0", k, k);
    end
    for i = k+1:n
      L(i,k) = U(i,k) / U(k,k);               % hệ số nhân
      U(i,k:n) = U(i,k:n) - L(i,k) * U(k,k:n); % hàng i -= l(i,k) * hàng k
    end
  end
end
