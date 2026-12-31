function y = matvec_hang(A, x)
  % MATVEC_HANG  Tính y = A*x theo HÀNG: y(i) = (hàng i của A) . x
  %   Mỗi phần tử của y là một tích vô hướng.
  %   Chi phí: m*n phép nhân + m*n phép cộng = 2mn flop.
  [m, n] = size(A);
  if numel(x) ~= n
    error('matvec_hang: A có %d cột nhưng x có %d phần tử', n, numel(x));
  end
  y = zeros(m, 1);
  for i = 1:m
    s = 0;
    for j = 1:n
      s = s + A(i, j) * x(j);   % cộng dồn tích vô hướng hàng i với x
    end
    y(i) = s;
  end
end
