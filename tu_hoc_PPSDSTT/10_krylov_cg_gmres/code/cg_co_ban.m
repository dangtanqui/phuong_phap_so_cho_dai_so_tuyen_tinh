function [x, k, resvec, X] = cg_co_ban(A, b, x0, tol, maxit)
% CG_CO_BAN  Phương pháp gradient liên hợp (Conjugate Gradient, Hestenes-Stiefel)
% cho A*x = b với A đối xứng xác định dương.
%   [x, k, resvec, X] = cg_co_ban(A, b, x0, tol, maxit)
%   A      : ma trận (đầy hoặc thưa) HOẶC hàm @(v) trả về A*v
%            (khi chỉ biết cách nhân A với vector, ví dụ A = X'*X + alpha*I)
%   tol    : dừng khi ||b - A*x|| / ||b|| < tol   (mặc định 1e-8)
%   maxit  : số vòng tối đa (mặc định n)
%   resvec(j+1) = phần dư tương đối sau j vòng; X(:, j+1) = x_j (lưu đường đi).
%   Mỗi vòng: 1 phép nhân A*p, 2 tích vô hướng, 3 phép "vector + số*vector".
  n = length(b);
  if nargin < 3 || isempty(x0),    x0 = zeros(n, 1); end
  if nargin < 4 || isempty(tol),   tol = 1e-8;       end
  if nargin < 5 || isempty(maxit), maxit = n;        end
  if isa(A, 'function_handle'), nhanA = A; else, nhanA = @(v) A*v; end
  x = x0;
  r = b - nhanA(x);                  % phần dư = -gradient
  p = r;                             % hướng đầu tiên: giảm nhanh nhất
  rr = r'*r;
  nb = norm(b);
  resvec = zeros(maxit + 1, 1);  resvec(1) = sqrt(rr) / nb;
  luu = (nargout > 3);
  if luu, X = zeros(n, maxit + 1); X(:, 1) = x; end
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    Ap = nhanA(p);
    alpha = rr / (p'*Ap);            % bước tối ưu dọc hướng p
    x = x + alpha*p;
    r = r - alpha*Ap;
    rr_moi = r'*r;
    beta = rr_moi / rr;              % hệ số "quán tính"
    p = r + beta*p;                  % hướng mới: liên hợp-A với các hướng cũ
    rr = rr_moi;
    k = k + 1;
    resvec(k + 1) = sqrt(rr) / nb;
    if luu, X(:, k + 1) = x; end
  end
  resvec = resvec(1:k + 1);
  if luu, X = X(:, 1:k + 1); end
end
