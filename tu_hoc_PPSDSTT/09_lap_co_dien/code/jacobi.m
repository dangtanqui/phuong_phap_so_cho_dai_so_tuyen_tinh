function [x, k, resvec] = jacobi(A, b, x0, tol, maxit)
% JACOBI  Giải A*x = b bằng phương pháp lặp Jacobi.
%   [x, k, resvec] = jacobi(A, b, x0, tol, maxit)
%   A      : ma trận vuông (đầy hoặc thưa), đường chéo khác 0
%   b      : vế phải (vector cột)
%   x0     : nghiệm đoán ban đầu (mặc định: vector 0)
%   tol    : dừng khi ||b - A*x|| / ||b|| < tol   (mặc định 1e-8)
%   maxit  : số vòng lặp tối đa                     (mặc định 1000)
%   Trả về : x (nghiệm xấp xỉ), k (số vòng đã lặp),
%            resvec(j+1) = phần dư tương đối sau j vòng (resvec(1) ứng với x0).
%   Mỗi vòng: x_moi = x + D^{-1} * (b - A*x), với D = đường chéo của A.
  n = length(b);
  if nargin < 3 || isempty(x0),    x0 = zeros(n, 1); end
  if nargin < 4 || isempty(tol),   tol = 1e-8;       end
  if nargin < 5 || isempty(maxit), maxit = 1000;     end
  d = full(diag(A));                 % các phần tử đường chéo a_ii
  x = x0;
  nb = norm(b);
  r = b - A*x;                       % phần dư của nghiệm đoán
  resvec = zeros(maxit + 1, 1);
  resvec(1) = norm(r) / nb;
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    x = x + r ./ d;                  % mọi ẩn cập nhật CÙNG LÚC từ x cũ
    r = b - A*x;
    k = k + 1;
    resvec(k + 1) = norm(r) / nb;
  end
  resvec = resvec(1:k + 1);
end
