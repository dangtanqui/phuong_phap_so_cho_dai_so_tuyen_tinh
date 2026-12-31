function [lambda, v, k, lich_su] = power_method(A, x0, tol, maxit)
% POWER_METHOD  Phương pháp luỹ thừa: tìm trị riêng trội (|lambda| lớn nhất)
%               và vector riêng tương ứng của ma trận vuông A.
%   [lambda, v, k, lich_su] = power_method(A, x0, tol, maxit)
%   A      : ma trận n x n (chỉ cần biết cách nhân A*x)
%   x0     : vector khởi đầu (khác 0, nên có thành phần theo vector riêng trội)
%   tol    : dừng khi phần dư ||A*v - lambda*v|| <= tol   (mặc định 1e-10)
%   maxit  : số vòng lặp tối đa                           (mặc định 1000)
%   lambda : ước lượng trị riêng = thương Rayleigh v'*A*v
%   v      : vector riêng, chuẩn hoá ||v||_2 = 1
%   k      : số vòng lặp đã dùng
%   lich_su: vector các ước lượng lambda qua từng vòng (để vẽ/so sánh)
  if nargin < 3, tol = 1e-10; end
  if nargin < 4, maxit = 1000; end
  v = x0 / norm(x0);
  lich_su = zeros(maxit, 1);
  for k = 1:maxit
    w = A * v;                 % bước chính: nhân ma trận với vector
    v = w / norm(w);           % chuẩn hoá để số không tràn / không tiến về 0
    lambda = v' * A * v;       % thương Rayleigh: ước lượng trị riêng
    lich_su(k) = lambda;
    if norm(A*v - lambda*v) <= tol
      break;                   % phần dư đủ nhỏ thì dừng
    end
  end
  lich_su = lich_su(1:k);
end
