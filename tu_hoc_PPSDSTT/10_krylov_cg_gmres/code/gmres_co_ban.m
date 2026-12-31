function [x, k, resvec] = gmres_co_ban(A, b, tol, maxit)
% GMRES_CO_BAN  GMRES không khởi động lại, bản dễ đọc (x0 = 0).
%   [x, k, resvec] = gmres_co_ban(A, b, tol, maxit)
%   A : ma trận vuông bất kỳ (không cần đối xứng), khả nghịch.
%   Ở vòng k, x_k là vector trong không gian Krylov
%        K_k = span{b, A b, A^2 b, ..., A^(k-1) b}
%   làm phần dư ||b - A x|| NHỎ NHẤT.
%   Cách làm: Arnoldi = Gram-Schmidt (bài 06) trên các vector A*q, tạo cơ sở trực
%   chuẩn Q của K_k và ma trận Hessenberg H ((k+1) x k) với A*Q_k = Q_{k+1}*H;
%   rồi giải bài toán bình phương tối thiểu NHỎ  min || beta*e1 - H*y ||.
%   Chi phí vòng k: 1 phép nhân A*q + k tích vô hướng; bộ nhớ: k vector độ dài n.
  n = length(b);
  if nargin < 3 || isempty(tol),   tol = 1e-8;        end
  if nargin < 4 || isempty(maxit), maxit = min(n, 200); end
  beta = norm(b);
  Q = zeros(n, maxit + 1);
  H = zeros(maxit + 1, maxit);
  Q(:, 1) = b / beta;
  resvec = zeros(maxit + 1, 1);  resvec(1) = 1;
  k = 0;  y = [];
  while resvec(k + 1) >= tol && k < maxit
    k = k + 1;
    w = A * Q(:, k);                       % vector Krylov mới
    for j = 1:k                            % trực giao hoá (Gram-Schmidt cải biên)
      H(j, k) = Q(:, j)' * w;
      w = w - H(j, k) * Q(:, j);
    end
    H(k + 1, k) = norm(w);
    if H(k + 1, k) > 0, Q(:, k + 1) = w / H(k + 1, k); end
    e1 = zeros(k + 1, 1);  e1(1) = beta;
    y = H(1:k + 1, 1:k) \ e1;              % bình phương tối thiểu cỡ (k+1) x k
    resvec(k + 1) = norm(e1 - H(1:k + 1, 1:k) * y) / beta;
    if H(k + 1, k) == 0, break; end        % đã gặp nghiệm đúng
  end
  x = Q(:, 1:k) * y;
  resvec = resvec(1:k + 1);
end
