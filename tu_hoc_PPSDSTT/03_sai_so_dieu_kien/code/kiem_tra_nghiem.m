function [sai_so, phan_du, kappa] = kiem_tra_nghiem(A, x_dung)
% KIEM_TRA_NGHIEM  Thí nghiệm "biết trước đáp án":
%   tạo b = A*x_dung, giải lại bằng A\b, rồi đo
%   sai_so  = ||x_tinh - x_dung|| / ||x_dung||     (sai số tương đối của NGHIỆM)
%   phan_du = ||b - A*x_tinh|| / (||A||*||x_tinh||) (phần dư tương đối = sai số lùi)
%   kappa   = cond(A)                                (số điều kiện, chuẩn 2)
  b = A * x_dung;
  x_tinh = A \ b;
  sai_so  = norm(x_tinh - x_dung) / norm(x_dung);
  phan_du = norm(b - A*x_tinh) / (norm(A) * norm(x_tinh));
  kappa   = cond(A);
end
