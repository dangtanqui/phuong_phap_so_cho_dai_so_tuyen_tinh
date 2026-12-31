% DU_AN_1_RIDGE  Dự án 1: hồi quy Ridge giải bằng 4 cách trên dữ liệu thật.
% Chạy trong thư mục bài 11:   octave-cli code/du_an_1_ridge.m
% (cần code/ridge_ref.csv do code/du_an_1_ridge.py tạo ra)
addpath('code');                                 % ridge_svd, ridge_cg (bài 11)
addpath('../05_cholesky_thua/code');             % ridge_cholesky
addpath('../06_qr_binh_phuong_toi_thieu/code');  % ridge_bptt, bptt_qr, householder_qr
addpath('../10_krylov_cg_gmres/code');           % cg_co_ban

%% Bước 1: dữ liệu và đặc trưng bậc hai
D = csvread('code/diabetes.csv');
X = D(:, 1:10);  y = D(:, 11);
F = X;                                   % 10 cột gốc ...
for i = 1:10
  for j = i:10
    F = [F, X(:,i) .* X(:,j)];           % ... + 55 cột tích (thứ tự như PolynomialFeatures)
  end
end
[m, p] = size(F)
s = svd(F - mean(F));
printf('sigma_max = %.3e  sigma_min = %.3e  cond = %.1e\n', s(1), s(end), s(1)/s(end));
c = [ones(m, 1) F(:, 2)] \ F(:, 21);     % cột 21 = sex^2; cột 2 = sex (chỉ 2 giá trị)
printf('||sex^2 - (c1 + c2*sex)|| = %.1e\n', norm(F(:, 21) - [ones(m, 1) F(:, 2)] * c));

%% Bước 2: bốn cách giải, so với nghiệm tham chiếu
REF = csvread('code/ridge_ref.csv');     % 65 x 6, nghiệm "chính xác" (Python)
alphas = [1 1e-2 1e-4 1e-6 1e-8 1e-10];
sai = @(w, wr) norm(w - wr) / norm(wr);
printf('  alpha    kappa   Cholesky     QR       SVD       CG    vong\n');
for t = 1:numel(alphas)
  a = alphas(t);  wr = REF(:, t);
  w1 = ridge_cholesky(F, y, a);          % bài 05
  w2 = ridge_bptt(F, y, a);              % bài 06 (QR Householder tự viết)
  w3 = ridge_svd(F, y, a);               % bài 11 (SVD, bài 08)
  [w4, ~, k] = ridge_cg(F, y, a, 1e-10, 5000);   % bài 11 (CG, bài 10)
  printf('%7.0e %8.1e %9.1e %9.1e %9.1e %9.1e %5d\n', a, (s(1)^2+a)/(s(end)^2+a), ...
         sai(w1, wr), sai(w2, wr), sai(w3, wr), sai(w4, wr), k);
end

%% Bước 3: thời gian trên bài toán lớn hơn (dữ liệu tổng hợp, seed cố định)
randn('seed', 1);
m = 20000;  p = 400;  a = 1;
Xb = randn(m, p) * diag(linspace(1, 10, p));
yb = Xb * randn(p, 1) + randn(m, 1);
T = inf(1, 4);                           % lấy thời gian nhỏ nhất của 3 lần chạy
for lan = 1:3
  tic; R = chol(Xb'*Xb + a*eye(p)); wc = R \ (R' \ (Xb'*yb));   T(1) = min(T(1), toc);
  tic; [Q, R] = qr([Xb; sqrt(a)*eye(p)], 0);
       wq = R \ (Q' * [yb; zeros(p, 1)]);                        T(2) = min(T(2), toc);
  tic; [U, S, V] = svd(Xb, 'econ');  sv = diag(S);
       ws = V * ((sv ./ (sv.^2 + a)) .* (U' * yb));              T(3) = min(T(3), toc);
  tic; [wg, k] = cg_co_ban(@(v) Xb'*(Xb*v) + a*v, Xb'*yb, [], 1e-10, 1000);
                                                                 T(4) = min(T(4), toc);
end
printf('chol %.2f s | qr %.2f s | svd %.2f s | cg %.2f s (%d vong)\n', T, k);
printf('lech lon nhat so voi chol: %.1e\n', max(abs([wq ws wg] - wc)(:)));
