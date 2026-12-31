function [x, k, resvec, X] = steepest_descent(A, b, x0, tol, maxit)
% STEEPEST_DESCENT  Giải A*x = b (A đối xứng xác định dương) bằng phương pháp
% giảm nhanh nhất (gradient descent với bước tối ưu chính xác).
%   [x, k, resvec, X] = steepest_descent(A, b, x0, tol, maxit)
%   Mỗi vòng: r = b - A*x  (= -gradient của f(x) = 1/2 x'Ax - b'x)
%             alpha = (r'r) / (r'Ar)   (bước làm f nhỏ nhất dọc hướng r)
%             x = x + alpha*r
%   resvec(j+1) = ||b - A*x_j|| / ||b||;  X(:, j+1) = x_j (lưu đường đi, để vẽ).
  n = length(b);
  if nargin < 3 || isempty(x0),    x0 = zeros(n, 1); end
  if nargin < 4 || isempty(tol),   tol = 1e-8;       end
  if nargin < 5 || isempty(maxit), maxit = 10000;    end
  x = x0;
  r = b - A*x;
  nb = norm(b);
  resvec = zeros(maxit + 1, 1);  resvec(1) = norm(r) / nb;
  luu = (nargout > 3);
  if luu, X = zeros(n, maxit + 1); X(:, 1) = x; end
  k = 0;
  while resvec(k + 1) >= tol && k < maxit
    Ar = A*r;
    alpha = (r'*r) / (r'*Ar);        % bước tối ưu dọc hướng r
    x = x + alpha*r;
    r = r - alpha*Ar;                % cập nhật phần dư, không cần nhân A thêm lần nữa
    k = k + 1;
    resvec(k + 1) = norm(r) / nb;
    if luu, X(:, k + 1) = x; end
  end
  resvec = resvec(1:k + 1);
  if luu, X = X(:, 1:k + 1); end
end
