function [r, A] = pagerank_truc_tiep(W, alpha)
% PAGERANK_TRUC_TIEP  PageRank bằng cách giải MỘT hệ tuyến tính thưa.
%   [r, A] = pagerank_truc_tiep(W, alpha)
%   W : ma trận kề thưa n x n, W(i,j) = 1 nếu trang i có link tới trang j
%   H(i,j) = 1/bac_ra(j) nếu j -> i; cột của trang cụt để toàn 0 (KHÔNG sửa).
%   Vì r = alpha*H*r + c*1 với c là một SỐ (bài 07, mục PageRank), ta giải
%        (I - alpha*H) x = 1      rồi chuẩn hoá  r = x / sum(x).
%   A = I - alpha*H: thưa, không đối xứng, chéo trội theo cột -> \ dùng LU thưa.
  n = size(W, 1);
  bac_ra = full(sum(W, 2));
  d = zeros(n, 1);
  d(bac_ra > 0) = 1 ./ bac_ra(bac_ra > 0);
  H = W' * spdiags(d, 0, n, n);          % giữ thưa (không dùng diag đầy)
  A = speye(n) - alpha * H;
  x = A \ ones(n, 1);                    % LU thưa (UMFPACK) bên trong
  r = x / sum(x);
end
