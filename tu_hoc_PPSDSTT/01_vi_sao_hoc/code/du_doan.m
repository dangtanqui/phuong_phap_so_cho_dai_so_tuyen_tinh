function y_hat = du_doan(X, w)
  % DU_DOAN  "predict" của mô hình tuyến tính: y_hat = [1 X] * w
  %   X : ma trận m x p các quan sát mới (mỗi hàng một quan sát)
  %   w : vector (p+1) x 1 trả về từ khop_tuyen_tinh (w(1) là hệ số chặn)
  %   y_hat : vector cột m x 1 các giá trị dự đoán
  % Toàn bộ "predict" chỉ là MỘT phép nhân ma trận với vector.
  [m, p] = size(X);
  if numel(w) ~= p + 1
    error('du_doan: X có %d cột nên w phải có %d phần tử', p, p + 1);
  end
  y_hat = [ones(m, 1), X] * w(:);
end
