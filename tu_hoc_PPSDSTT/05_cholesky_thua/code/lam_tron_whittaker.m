function z = lam_tron_whittaker(y, lambda, bac)
% LAM_TRON_WHITTAKER  Làm trơn chuỗi thời gian y (Whittaker / Hodrick–Prescott).
%   z = argmin  ||y - z||^2 + lambda * ||D z||^2,
%   D = ma trận sai phân bậc `bac` (bac = 1: z(t+1)-z(t);  bac = 2: độ cong).
%   Điều kiện cực tiểu:  (I + lambda*D'*D) z = y.
%   Ma trận I + lambda*D'*D đối xứng xác định dương và có dạng BĂNG
%   (bac = 1: ba đường chéo, bac = 2: năm đường chéo) -> lưu thưa, giải O(n).
  if nargin < 3, bac = 2; end
  y = y(:);  n = length(y);
  D = diff(speye(n), bac);             % (n-bac) x n, thưa
  A = speye(n) + lambda * (D' * D);    % thưa, băng, xác định dương
  z = A \ y;                           % Octave nhận ra ma trận băng/xđd
end
