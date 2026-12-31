function [L, U, P] = lu_tru_mot_phan(A)
% LU_TRU_MOT_PHAN  Phân rã P*A = L*U bằng khử Gauss chọn trụ một phần.
%   Ở bước k, chọn hàng có |phần tử| lớn nhất trong cột k (từ hàng k trở
%   xuống) làm trụ, đổi chỗ hàng đó lên vị trí k. Nhờ vậy |l(i,k)| <= 1.
%   P: ma trận hoán vị ghi lại các lần đổi hàng (cùng quy ước [L,U,P] = lu(A)).
%   Chi phí: khoảng 2n^3/3 flop + O(n^2) phép so sánh.
  n = size(A, 1);
  U = A;
  L = eye(n);
  p = 1:n;                              % thứ tự hàng hiện tại
  for k = 1:n-1
    [~, r] = max(abs(U(k:n, k)));       % vị trí trụ lớn nhất trong cột k
    r = r + k - 1;
    if U(r,k) == 0
      continue;                         % cột đã bằng 0: không cần khử
    end
    if r ~= k                           % đổi hàng k <-> r trong U, p
      U([k r], :) = U([r k], :);        % và trong phần L đã tính
      p([k r]) = p([r k]);
      L([k r], 1:k-1) = L([r k], 1:k-1);
    end
    for i = k+1:n
      L(i,k) = U(i,k) / U(k,k);
      U(i,k:n) = U(i,k:n) - L(i,k) * U(k,k:n);
    end
  end
  I = eye(n);
  P = I(p, :);                          % P*A = A(p,:)
end
