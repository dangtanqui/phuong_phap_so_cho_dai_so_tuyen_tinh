function y = matvec_cot(A, x)
  % MATVEC_COT  Tính y = A*x theo CỘT: y = x(1)*A(:,1) + ... + x(n)*A(:,n)
  %   Kết quả là tổ hợp tuyến tính các cột của A với trọng số lấy từ x.
  %   Chi phí: vẫn 2mn flop, chỉ đổi thứ tự hai vòng lặp so với matvec_hang.
  [m, n] = size(A);
  if numel(x) ~= n
    error('matvec_cot: A có %d cột nhưng x có %d phần tử', n, numel(x));
  end
  y = zeros(m, 1);
  for j = 1:n
    y = y + x(j) * A(:, j);     % cộng thêm cột j, nhân trọng số x(j)
  end
end
