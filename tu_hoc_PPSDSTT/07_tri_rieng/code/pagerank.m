function [r, k] = pagerank(W, alpha, tol, maxit)
% PAGERANK  Xếp hạng trang web bằng phương pháp luỹ thừa trên ma trận Google.
%   [r, k] = pagerank(W, alpha, tol, maxit)
%   W     : ma trận kề n x n, W(i,j) = 1 nếu trang i có liên kết tới trang j
%   alpha : hệ số giảm chấn (damping), thường 0.85            (mặc định 0.85)
%   tol   : dừng khi ||r_moi - r_cu||_1 <= tol                 (mặc định 1e-12)
%   r     : vector PageRank (r >= 0, sum(r) = 1)
%   k     : số vòng lặp đã dùng
%   Ma trận Google  G = alpha*(H + phần sửa trang cụt) + (1-alpha)/n * ones(n)
%   KHÔNG được lập ra (nó dày đặc); ta chỉ nhân với H (thưa).
  if nargin < 2, alpha = 0.85; end
  if nargin < 3, tol = 1e-12; end
  if nargin < 4, maxit = 1000; end
  n = size(W, 1);
  bac_ra = sum(W, 2);                     % số liên kết đi ra của mỗi trang
  cut = (bac_ra == 0);                    % trang cụt: không link đi đâu
  d = zeros(n, 1);
  d(~cut) = 1 ./ bac_ra(~cut);
  H = W' * diag(d);                       % H(i,j) = 1/bac_ra(j) nếu j -> i
  r = ones(n, 1) / n;                     % bắt đầu: mọi trang như nhau
  for k = 1:maxit
    % người lướt web: với xác suất alpha bấm một link ngẫu nhiên (trang cụt
    % thì nhảy đều tới mọi trang), với xác suất 1-alpha gõ địa chỉ ngẫu nhiên
    r_moi = alpha * (H * r) + (alpha * sum(r(cut)) + 1 - alpha) / n;
    if norm(r_moi - r, 1) <= tol
      r = r_moi;
      break;
    end
    r = r_moi;
  end
end
