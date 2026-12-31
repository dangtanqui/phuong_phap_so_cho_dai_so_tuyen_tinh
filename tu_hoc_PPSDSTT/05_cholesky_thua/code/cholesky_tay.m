function L = cholesky_tay(A)
% CHOLESKY_TAY  Phân rã Cholesky A = L*L' (L tam giác dưới, đường chéo > 0).
%   Tính L theo từng cột j = 1..n:
%     L(j,j) = sqrt( A(j,j) - tổng_{k<j} L(j,k)^2 )
%     L(i,j) = ( A(i,j) - tổng_{k<j} L(i,k)*L(j,k) ) / L(j,j),   i > j
%   Chỉ đọc nửa dưới của A (giả sử A đối xứng).
%   Gặp số dưới căn <= 0  =>  A KHÔNG xác định dương  =>  báo lỗi.
%   Chi phí: khoảng n^3/3 flop (một nửa LU).
  n = size(A, 1);
  L = zeros(n);
  for j = 1:n
    % phần còn lại trên đường chéo sau khi trừ đóng góp của các cột trước
    s = A(j,j) - L(j,1:j-1) * L(j,1:j-1)';
    if s <= 0
      error('cholesky_tay: A khong xac dinh duong (buoc %d, so duoi can = %g)', j, s);
    end
    L(j,j) = sqrt(s);
    % các phần tử dưới đường chéo của cột j
    for i = j+1:n
      L(i,j) = (A(i,j) - L(i,1:j-1) * L(j,1:j-1)') / L(j,j);
    end
  end
end
