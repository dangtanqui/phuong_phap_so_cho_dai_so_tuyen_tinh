function v = phuong_sai_mot_luot(x)
% PHUONG_SAI_MOT_LUOT  Phương sai mẫu theo công thức "trung bình bình phương
% trừ bình phương trung bình" -- chỉ đọc dữ liệu MỘT lượt.
%   v = (sum(x.^2) - n*m^2) / (n-1),  m = trung bình.
% Cảnh báo: KHÔNG ỔN ĐỊNH khi trung bình lớn so với độ lệch (triệt tiêu).
  n  = numel(x);
  s  = 0;  s2 = 0;
  for i = 1:n
    s  = s  + x(i);        % tổng
    s2 = s2 + x(i)^2;      % tổng bình phương
  end
  m = s / n;
  v = (s2 - n*m^2) / (n - 1);
end
