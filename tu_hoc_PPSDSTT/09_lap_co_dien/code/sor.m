function [x, k, resvec] = sor(A, b, omega, x0, tol, maxit)
% SOR  Giải A*x = b bằng phương pháp giảm dư liên tiếp (Successive Over-Relaxation).
%   [x, k, resvec] = sor(A, b, omega, x0, tol, maxit)
%   omega  : hệ số nới lỏng, 0 < omega < 2  (omega = 1 chính là Gauss-Seidel)
%   Các tham số còn lại giống hàm jacobi.
%   Từng ẩn: x_i = (1-omega)*x_i_cu + omega * (giá trị Gauss-Seidel đề xuất).
%   Dạng ma trận: (D + omega*L) * x_moi = omega*b - (omega*U + (omega-1)*D) * x_cu.
  n = length(b);
  if nargin < 4 || isempty(x0),    x0 = zeros(n, 1); end
  if nargin < 5 || isempty(tol),   tol = 1e-8;       end
  if nargin < 6 || isempty(maxit), maxit = 1000;     end
  D = diag(diag(A));                 % ma trận đường chéo (giữ kiểu thưa nếu A thưa)
  L = tril(A, -1);
  U = triu(A, 1);
  M = D + omega*L;                   % tam giác dưới
  N = (1 - omega)*D - omega*U;
  x = x0;
  nb = norm(b);
  resvec = zeros(maxit + 1, 1);
  resvec(1) = norm(b - A*x) / nb;
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    x = M \ (N*x + omega*b);         % thế xuôi
    k = k + 1;
    resvec(k + 1) = norm(b - A*x) / nb;
  end
  resvec = resvec(1:k + 1);
end
