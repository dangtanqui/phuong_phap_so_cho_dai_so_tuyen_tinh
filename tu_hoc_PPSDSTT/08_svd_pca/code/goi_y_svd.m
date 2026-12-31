function [R_hat, lich_su] = goi_y_svd(R, co_diem, k, soVong)
% GOI_Y_SVD  Dự đoán ô trống của ma trận đánh giá bằng SVD cắt cụt lặp
%            (thuật toán "hard impute" đơn giản).
%   [R_hat, lich_su] = goi_y_svd(R, co_diem, k, soVong)
%   R       : ma trận người dùng x phim (giá trị ở ô trống bị bỏ qua)
%   co_diem : ma trận logic cùng cỡ, true tại ô ĐÃ có đánh giá
%   k       : hạng (số "gu" ẩn) muốn dùng
%   soVong  : số vòng lặp (mặc định 100)
%   R_hat   : ma trận hạng k; ô trống trong R_hat là dự đoán
%   lich_su : mức thay đổi ||R_hat_moi - R_hat_cu||_F qua từng vòng
  if nargin < 4, soVong = 100; end
  % khởi tạo ô trống bằng trung bình cột (điểm trung bình của phim)
  F = R;
  for j = 1:columns(R)
    tb = mean(R(co_diem(:, j), j));
    F(~co_diem(:, j), j) = tb;
  end
  R_hat = F;
  lich_su = zeros(soVong, 1);
  for t = 1:soVong
    [U, S, V] = svd(F, 'econ');
    R_moi = U(:, 1:k) * S(1:k, 1:k) * V(:, 1:k)';   % xấp xỉ hạng k
    lich_su(t) = norm(R_moi - R_hat, 'fro');
    R_hat = R_moi;
    F(~co_diem) = R_hat(~co_diem);   % chỉ thay ô trống, giữ nguyên ô đã biết
  end
end
