function v = phuong_sai_welford(x)
% PHUONG_SAI_WELFORD  Phương sai mẫu MỘT lượt nhưng ổn định (thuật toán Welford).
% Cập nhật dần trung bình m và tổng bình phương độ lệch M2 khi đọc từng số --
% dùng được cho dữ liệu luồng (streaming) không lưu hết trong bộ nhớ.
  m = 0;  M2 = 0;
  for k = 1:numel(x)
    delta = x(k) - m;          % độ lệch so với trung bình CŨ
    m  = m + delta / k;        % trung bình mới
    M2 = M2 + delta * (x(k) - m);  % dùng cả trung bình cũ và mới
  end
  v = M2 / (numel(x) - 1);
end
