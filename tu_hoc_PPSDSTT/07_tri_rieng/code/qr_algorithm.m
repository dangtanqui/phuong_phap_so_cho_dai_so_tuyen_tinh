function [Ak, lich_su] = qr_algorithm(A, soVong)
% QR_ALGORITHM  Thuật toán QR cơ bản (KHÔNG dịch chuyển) -- bản minh hoạ.
%   [Ak, lich_su] = qr_algorithm(A, soVong)
%   Lặp:  A_k = Q_k R_k  (phân rã QR, bài 06),  A_{k+1} = R_k Q_k.
%   Vì A_{k+1} = Q_k' A_k Q_k nên mọi A_k có CÙNG trị riêng với A; với ma trận
%   có trị riêng thực, khác nhau về trị tuyệt đối, A_k tiến về tam giác trên
%   (đối xứng: đường chéo) và đường chéo chứa các trị riêng.
%   lich_su(:,k) = diag(A_k) sau vòng k.
%   Lưu ý: hàm eig thật dùng thêm dạng Hessenberg + dịch chuyển, nhanh hơn nhiều.
  n = size(A, 1);
  Ak = A;
  lich_su = zeros(n, soVong);
  for k = 1:soVong
    [Q, R] = qr(Ak);
    Ak = R * Q;                 % đổi thứ tự nhân: phép biến đổi đồng dạng
    lich_su(:, k) = diag(Ak);
  end
end
