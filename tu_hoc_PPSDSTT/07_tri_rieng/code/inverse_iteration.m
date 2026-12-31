function [lambda, v, k] = inverse_iteration(A, mu, x0, tol, maxit)
% INVERSE_ITERATION  Luỹ thừa nghịch đảo có dịch chuyển: tìm trị riêng của A
%                    GẦN số mu nhất và vector riêng tương ứng.
%   [lambda, v, k] = inverse_iteration(A, mu, x0, tol, maxit)
%   Ý tưởng: trị riêng của (A - mu*I)^(-1) là 1/(lambda_i - mu); trị riêng
%   lambda_i gần mu nhất trở thành trị riêng TRỘI của ma trận nghịch đảo đó.
%   Ta không tính nghịch đảo: phân rã LU một lần (bài 04), mỗi vòng chỉ giải
%   hai hệ tam giác.
  n = size(A, 1);
  if nargin < 3 || isempty(x0), x0 = ones(n, 1); end
  if nargin < 4, tol = 1e-10; end
  if nargin < 5, maxit = 500; end
  [L, U, P] = lu(A - mu * eye(n));   % phân rã một lần, chi phí 2n^3/3
  v = x0 / norm(x0);
  for k = 1:maxit
    w = U \ (L \ (P * v));           % w = (A - mu I)^(-1) v, chi phí 2n^2
    v = w / norm(w);
    lambda = v' * A * v;             % thương Rayleigh
    if norm(A*v - lambda*v) <= tol
      break;
    end
  end
end
