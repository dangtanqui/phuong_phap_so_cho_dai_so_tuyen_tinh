function [w, w0, k, resvec] = ridge_cg(X, y, alpha, tol, maxit)
% RIDGE_CG  Hồi quy Ridge giống sklearn Ridge(solver='sparse_cg').
%   Giải (Xc'*Xc + alpha*I) w = Xc'*yc bằng gradient liên hợp cg_co_ban
%   (bài 10), chỉ qua phép nhân v -> Xc'*(Xc*v) + alpha*v: KHÔNG tạo Xc'*Xc.
%   tol   : dừng khi phần dư tương đối < tol      (mặc định 1e-10)
%   maxit : số vòng tối đa                         (mặc định 10*số cột)
%   k     : số vòng CG đã dùng;  resvec: lịch sử phần dư tương đối.
%   Mỗi vòng ~ 4*m*p flop (hai phép nhân Xc*v, Xc'*u); số vòng ~ sqrt(kappa).
%   (Với X thưa, sklearn không trừ trung bình mà gộp nó vào phép nhân, bài 10.)
  if nargin < 4 || isempty(tol),   tol = 1e-10;          end
  if nargin < 5 || isempty(maxit), maxit = 10*size(X,2); end
  mx = mean(X, 1);   my = mean(y);
  Xc = X - mx;       yc = y(:) - my;
  nhanA = @(v) Xc' * (Xc * v) + alpha * v;
  [w, k, resvec] = cg_co_ban(nhanA, Xc' * yc, [], tol, maxit);
  w0 = my - mx * w;
end
