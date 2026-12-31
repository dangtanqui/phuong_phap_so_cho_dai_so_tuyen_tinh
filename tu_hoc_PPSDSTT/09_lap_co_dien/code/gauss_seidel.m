function [x, k, resvec] = gauss_seidel(A, b, x0, tol, maxit)
% GAUSS_SEIDEL  Giải A*x = b bằng phương pháp lặp Gauss-Seidel.
%   [x, k, resvec] = gauss_seidel(A, b, x0, tol, maxit)
%   Tham số và kết quả giống hàm jacobi.
%   Tách A = (D + L) + U, với L = phần dưới đường chéo (ngặt), U = phần trên.
%   Mỗi vòng giải hệ TAM GIÁC DƯỚI:  (D + L) * x_moi = b - U * x_cu,
%   tức là ẩn x_i dùng ngay các giá trị x_1..x_{i-1} vừa cập nhật.
  n = length(b);
  if nargin < 3 || isempty(x0),    x0 = zeros(n, 1); end
  if nargin < 4 || isempty(tol),   tol = 1e-8;       end
  if nargin < 5 || isempty(maxit), maxit = 1000;     end
  M = tril(A);                       % D + L  (tam giác dưới, giữ nguyên tính thưa)
  U = triu(A, 1);                    % U      (phần trên đường chéo)
  x = x0;
  nb = norm(b);
  resvec = zeros(maxit + 1, 1);
  resvec(1) = norm(b - A*x) / nb;
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    x = M \ (b - U*x);               % thế xuôi (bài 04): chi phí ~ số phần tử khác 0
    k = k + 1;
    resvec(k + 1) = norm(b - A*x) / nb;
  end
  resvec = resvec(1:k + 1);
end
