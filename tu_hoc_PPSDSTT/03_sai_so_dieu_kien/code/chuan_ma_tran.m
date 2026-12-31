function [n1, ninf, nfro] = chuan_ma_tran(A)
% CHUAN_MA_TRAN  Tính ba chuẩn ma trận bằng công thức "tay":
%   n1   = ||A||_1   = tổng trị tuyệt đối theo CỘT, lấy cột lớn nhất
%   ninf = ||A||_inf = tổng trị tuyệt đối theo HÀNG, lấy hàng lớn nhất
%   nfro = ||A||_F   = căn của tổng bình phương mọi phần tử
% So sánh với norm(A,1), norm(A,inf), norm(A,'fro') của Octave.
  [m, n] = size(A);
  tong_cot = zeros(1, n);
  tong_hang = zeros(m, 1);
  s = 0;
  for i = 1:m
    for j = 1:n
      tong_cot(j)  = tong_cot(j)  + abs(A(i,j));
      tong_hang(i) = tong_hang(i) + abs(A(i,j));
      s = s + A(i,j)^2;
    end
  end
  n1   = max(tong_cot);
  ninf = max(tong_hang);
  nfro = sqrt(s);
end
