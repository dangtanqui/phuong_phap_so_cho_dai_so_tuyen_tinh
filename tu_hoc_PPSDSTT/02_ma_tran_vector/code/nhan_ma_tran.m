function C = nhan_ma_tran(A, B)
  % NHAN_MA_TRAN  Tích C = A*B bằng ba vòng lặp (định nghĩa "hàng nhân cột")
  %   A cỡ m x n, B cỡ n x p  ->  C cỡ m x p
  %   C(i,j) = sum_k A(i,k)*B(k,j).  Chi phí: 2mnp flop.
  %   Chỉ để học: lệnh A*B có sẵn nhanh hơn hàng trăm lần (dùng BLAS).
  [m, n] = size(A);
  [n2, p] = size(B);
  if n ~= n2
    error('nhan_ma_tran: A có %d cột nhưng B có %d hàng', n, n2);
  end
  C = zeros(m, p);
  for i = 1:m
    for j = 1:p
      for k = 1:n
        C(i, j) = C(i, j) + A(i, k) * B(k, j);
      end
    end
  end
end
