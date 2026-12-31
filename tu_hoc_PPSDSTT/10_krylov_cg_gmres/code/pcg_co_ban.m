function [x, k, resvec] = pcg_co_ban(A, b, giaiM, x0, tol, maxit)
% PCG_CO_BAN  Gradient liên hợp có tiền điều kiện (Preconditioned CG).
%   [x, k, resvec] = pcg_co_ban(A, b, giaiM, x0, tol, maxit)
%   giaiM  : hàm @(r) trả về z = M \ r, với M xấp xỉ A, đối xứng xác định dương
%            và DỄ GIẢI. Ví dụ:
%              Jacobi           : d = diag(A);  giaiM = @(r) r ./ d;
%              Cholesky không đủ: L = ichol(A); giaiM = @(r) L' \ (L \ r);
%   Khác CG thường đúng 2 chỗ: z = giaiM(r) và dùng r'z thay cho r'r.
%   resvec(j+1) = ||b - A*x_j|| / ||b|| (phần dư THẬT, không phải phần dư đã tiền điều kiện).
  n = length(b);
  if nargin < 3 || isempty(giaiM), giaiM = @(r) r;     end
  if nargin < 4 || isempty(x0),    x0 = zeros(n, 1);   end
  if nargin < 5 || isempty(tol),   tol = 1e-8;         end
  if nargin < 6 || isempty(maxit), maxit = n;          end
  x = x0;
  r = b - A*x;
  z = giaiM(r);                      % "phần dư đã được M sửa"
  p = z;
  rz = r'*z;
  nb = norm(b);
  resvec = zeros(maxit + 1, 1);  resvec(1) = norm(r) / nb;
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    Ap = A*p;
    alpha = rz / (p'*Ap);
    x = x + alpha*p;
    r = r - alpha*Ap;
    z = giaiM(r);
    rz_moi = r'*z;
    p = z + (rz_moi / rz)*p;
    rz = rz_moi;
    k = k + 1;
    resvec(k + 1) = norm(r) / nb;
  end
  resvec = resvec(1:k + 1);
end
