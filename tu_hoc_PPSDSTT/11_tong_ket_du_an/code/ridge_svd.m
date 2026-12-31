function [w, w0, s] = ridge_svd(X, y, alpha)
% RIDGE_SVD  Hồi quy Ridge giống sklearn Ridge(solver='svd').
%   Cực tiểu  ||y - w0 - X*w||^2 + alpha*||w||^2   (không phạt hệ số chặn w0).
%   Sau khi trung tâm hoá: Xc = U*S*V' (SVD rút gọn, bài 08), và
%       w = sum_i  s_i/(s_i^2 + alpha) * (u_i'*yc) * v_i
%   tức "hệ số lọc" s_i^2/(s_i^2+alpha) của bài 08, mục Lọc nhiễu.
%   Không tạo Xc'*Xc. Chi phí chính: SVD ~ 4mp^2 + 8p^3 flop (đắt nhất trong
%   các cách trực tiếp), nhưng một lần SVD dùng lại được cho MỌI alpha.
%   s : các giá trị kỳ dị của Xc (để tính kappa, chọn alpha).
  mx = mean(X, 1);   my = mean(y);
  Xc = X - mx;       yc = y(:) - my;
  [U, S, V] = svd(Xc, 'econ');
  s  = diag(S);
  w  = V * ((s ./ (s.^2 + alpha)) .* (U' * yc));
  w0 = my - mx * w;
end
