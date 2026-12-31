% DU_AN_3_PAGERANK  Dự án 3: PageRank trên đồ thị thưa 5000 nút.
% Chạy trong thư mục bài 11:   octave-cli code/du_an_3_pagerank.m
addpath('code');                         % pagerank_truc_tiep (bài 11)
addpath('../07_tri_rieng/code');         % pagerank (phương pháp luỹ thừa)
addpath('../09_lap_co_dien/code');       % jacobi, gauss_seidel
addpath('../10_krylov_cg_gmres/code');   % gmres_co_ban

%% Bước 1: đọc đồ thị, lập ma trận kề thưa
E = csvread('code/do_thi_web.csv');      % mỗi dòng: nguồn, đích
n = 5000;
W = sparse(E(:, 1), E(:, 2), 1, n, n);
bac_ra = full(sum(W, 2));  bac_vao = full(sum(W, 1))';
printf('n = %d, so link = %d, mat do = %.2f%%, trang cut = %d, bac vao lon nhat = %d\n', ...
       n, nnz(W), 100 * nnz(W) / n^2, sum(bac_ra == 0), max(bac_vao));

%% Bước 2: phương pháp luỹ thừa (bài 07)
tic; [r1, k1] = pagerank(W, 0.85, 1e-10); t1 = toc;
printf('luy thua : %3d vong, %.3f s\n', k1, t1);

%% Bước 3: giải trực tiếp hệ thưa (I - alpha*H) x = 1
tic; [r2, A] = pagerank_truc_tiep(W, 0.85); t2 = toc;
printf('truc tiep: %.3f s, ||r_luythua - r_tructiep||_1 = %.1e\n', t2, norm(r1 - r2, 1));
[L, U, P, Q] = lu(A);
printf('nnz(A) = %d, nnz(L)+nnz(U) = %d\n', nnz(A), nnz(L) + nnz(U));

%% Bước 4: phương pháp lặp trên cùng hệ (bài 09, bài 10)
b = ones(n, 1);
tic; [xj, kj] = jacobi(A, b, [], 1e-10);          tj = toc;
tic; [xg, kg] = gauss_seidel(A, b, [], 1e-10);    tg = toc;
tic; [xm, km] = gmres_co_ban(A, b, 1e-10, 200);   tm = toc;
chuan = @(x) x / sum(x);
printf('Jacobi      : %3d vong, %.3f s, lech %.1e\n', kj, tj, norm(chuan(xj) - r2, 1));
printf('Gauss-Seidel: %3d vong, %.3f s, lech %.1e\n', kg, tg, norm(chuan(xg) - r2, 1));
printf('GMRES       : %3d vong, %.3f s, lech %.1e\n', km, tm, norm(chuan(xm) - r2, 1));

%% Bước 5: 8 trang đứng đầu
[~, id] = sort(r2, 'descend');
disp([id(1:8)'; round(1e4 * r2(id(1:8))'); bac_vao(id(1:8))'])
[~, id_vao] = sort(bac_vao, 'descend');
printf('so trang chung giua top 20 PageRank va top 20 bac vao: %d\n', ...
       numel(intersect(id(1:20), id_vao(1:20))));

%% Bước 6: hệ số giảm chấn alpha ảnh hưởng thế nào?
printf(' alpha  luy thua  G-S  GMRES  truc tiep(s)\n');
for alpha = [0.85 0.9 0.95 0.99]
  [~, kp] = pagerank(W, alpha, 1e-10);
  tic; [~, Aa] = pagerank_truc_tiep(W, alpha); ta = toc;
  [~, kgs] = gauss_seidel(Aa, b, [], 1e-10, 5000);
  [~, kgm] = gmres_co_ban(Aa, b, 1e-10, 300);
  printf('%5.2f  %6d  %6d  %4d   %8.3f\n', alpha, kp, kgs, kgm, ta);
end
