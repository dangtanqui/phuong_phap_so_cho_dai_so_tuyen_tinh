function [w, w0] = ridge_bptt(X, y, alpha)
% RIDGE_BPTT  Hồi quy Ridge như một bài toán BÌNH PHƯƠNG TỐI THIỂU MỞ RỘNG.
%   min ||y - w0 - X*w||^2 + alpha*||w||^2
%     = min || [Xc; sqrt(alpha)*I] * w - [yc; 0] ||^2   (sau khi trung tâm hoá)
%   Giải bằng QR (bptt_qr), không bao giờ tạo X'*X.
  mx = mean(X, 1);  my = mean(y);
  Xc = X - mx;      yc = y(:) - my;
  p  = size(X, 2);
  A  = [Xc; sqrt(alpha) * eye(p)];      % thêm p hàng "dữ liệu ảo"
  bb = [yc; zeros(p, 1)];
  w  = bptt_qr(A, bb);
  w0 = my - mx * w;
end
