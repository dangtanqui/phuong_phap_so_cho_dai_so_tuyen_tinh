% DU_AN_2_PCA_NEN_ANH  Dự án 2: nén ảnh bằng SVD và PCA từ đầu.
% Chạy trong thư mục bài 11:   octave-cli code/du_an_2_pca_nen_anh.m
addpath('../08_svd_pca/code');           % xap_xi_hang_k, pca_svd (bài 08)

%% Bước 1: nén ảnh xám bằng xấp xỉ hạng k
A = double(imread('code/anh_hoa.png'));  % 427 x 640, giá trị 0..255
[m, n] = size(A)
s = svd(A);
printf('sigma_1 = %.0f, sigma_10 = %.0f, sigma_50 = %.0f, sigma_100 = %.0f\n', ...
       s(1), s(10), s(50), s(100));
for k = [10 25 50 100]
  [Ak, nl, ss] = xap_xi_hang_k(A, k);
  Ak = min(max(Ak, 0), 255);             % ảnh phải nằm trong 0..255
  psnr = 10 * log10(255^2 / mean((A(:) - Ak(:)).^2));
  printf('k = %3d: nang luong %.4f  sai so %.4f  PSNR %.1f dB  luu %4.1f%%\n', ...
         k, nl, ss, psnr, 100 * k * (m + n + 1) / (m * n));
end
mse = (sum(s.^2) - cumsum(s.^2)) / (m * n);       % MSE của A_k chỉ từ sigma (Eckart-Young)
k30 = find(10 * log10(255^2 ./ mse) >= 30, 1);
printf('k nho nhat cho PSNR >= 30 dB: %d (luu %.1f%%)\n', k30, 100*k30*(m+n+1)/(m*n));

%% Bước 2: chỉ cần k lớp đầu -> svds (Lanczos) thay vì svd đầy đủ
tic; [U, S, V] = svd(A, 'econ'); t_svd = toc;
tic; [Uk, Sk, Vk] = svds(A, 25);  t_svds = toc;
printf('svd day du %.3f s, svds(A,25) %.3f s, lech sigma lon nhat %.1e\n', ...
       t_svd, t_svds, max(abs(diag(Sk) - s(1:25))));

%% Bước 3: PCA trên chữ số viết tay: fit trên tập huấn luyện
Dg = csvread('../08_svd_pca/code/digits.csv');   % 1797 x (64 điểm ảnh + nhãn)
X = Dg(:, 1:64);  y = Dg(:, 65);
Xtr = X(1:1500, :);   ytr = y(1:1500);           % 1500 ảnh huấn luyện
Xte = X(1501:end, :); yte = y(1501:end);         % 297 ảnh kiểm tra
[W, ~, ti_le, mu] = pca_svd(Xtr, 64);
tl = cumsum(ti_le);
printf('so thanh phan cho 80/90/95%% phuong sai: %d %d %d\n', ...
       find(tl >= 0.8, 1), find(tl >= 0.9, 1), find(tl >= 0.95, 1));

%% Bước 4: nén, tái tạo và phân loại tâm gần nhất trên tập kiểm tra
printf('  k   sai so tai tao   do chinh xac   luu/anh\n');
for k = [2 5 10 20 30 40 64]
  Wk  = W(:, 1:k);
  Ztr = (Xtr - mu) * Wk;   Zte = (Xte - mu) * Wk;     % toạ độ k chiều
  Xhat = mu + Zte * Wk';                              % giải nén
  ss = norm(Xte - Xhat, 'fro') / norm(Xte - mu, 'fro');
  C = zeros(10, k);
  for c = 0:9
    C(c+1, :) = mean(Ztr(ytr == c, :), 1);            % tâm của mỗi chữ số
  end
  kc = sum(Zte.^2, 2) - 2 * Zte * C' + sum(C.^2, 2)'; % bình phương khoảng cách tới tâm
  [~, du_doan] = min(kc, [], 2);
  printf('%3d   %10.4f     %10.4f     %2d/64\n', k, ss, mean(du_doan - 1 == yte), k);
end

%% Bước 5: ba con đường tính PCA cho cùng một kết quả
Xc = Xtr - mu;  k = 10;
tic; [~, ~, V1] = svd(Xc, 'econ'); V1 = V1(:, 1:k);          t1 = toc;
tic; [V2, L2] = eig(Xc' * Xc / 1499);
     [~, id] = sort(diag(L2), 'descend'); V2 = V2(:, id(1:k)); t2 = toc;
tic; [~, ~, V3] = svds(Xc, k);                               t3 = toc;
printf('svd %.4f s | eig(hiep phuong sai) %.4f s | svds %.4f s\n', t1, t2, t3);
printf('lech |cos| giua cac huong: eig %.1e, svds %.1e\n', ...
       max(abs(abs(diag(V1' * V2)) - 1)), max(abs(abs(diag(V1' * V3)) - 1)));
