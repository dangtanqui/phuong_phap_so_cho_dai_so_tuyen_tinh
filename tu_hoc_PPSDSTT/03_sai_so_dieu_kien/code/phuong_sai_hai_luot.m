function v = phuong_sai_hai_luot(x)
% PHUONG_SAI_HAI_LUOT  Phương sai mẫu theo định nghĩa: lượt 1 tính trung bình,
% lượt 2 cộng bình phương độ lệch. Ổn định (các độ lệch đã nhỏ, không triệt tiêu).
  n = numel(x);
  m = sum(x) / n;          % lượt 1
  d = x - m;               % độ lệch so với trung bình
  v = sum(d.^2) / (n - 1); % lượt 2
end
