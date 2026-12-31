function w = khop_tuyen_tinh(X, y)
  % KHOP_TUYEN_TINH  "fit" mô hình tuyến tính y ~ w0 + w1*x1 + ... + wp*xp
  %   X : ma trận dữ liệu m x p (mỗi hàng một quan sát, mỗi cột một đặc trưng)
  %   y : vector cột m x 1 (giá trị cần dự đoán)
  %   w : vector cột (p+1) x 1, phần tử đầu là hệ số chặn w0
  % Ý tưởng: thêm cột toàn số 1 vào trước X rồi giải hệ  [1 X] * w = y.
  %   - Nếu m = p+1 và các cột độc lập: hệ vuông, nghiệm đúng.
  %   - Nếu m > p+1: hệ "thừa phương trình", toán tử \ trả về nghiệm
  %     bình phương tối thiểu (bài 06 giải thích bên trong).
  [m, p] = size(X);
  if numel(y) ~= m
    error('khop_tuyen_tinh: X có %d hàng nhưng y có %d phần tử', m, numel(y));
  end
  A = [ones(m, 1), X];   % cột 1 ứng với hệ số chặn
  w = A \ y(:);          % KHÔNG dùng inv(A)*y (bài 02, bài 04 giải thích)
end
