function x = thomas(a, b, c, d)
% THOMAS  Giải hệ ba đường chéo trong O(n) phép tính.
%   Hệ:  a(i)*x(i-1) + b(i)*x(i) + c(i)*x(i+1) = d(i),   i = 1..n
%   a : đường chéo dưới (a(1) không dùng),  b : đường chéo chính,
%   c : đường chéo trên (c(n) không dùng),  d : vế phải.
%   Không chọn trụ: an toàn khi ma trận chéo trội hoặc xác định dương.
%   Chi phí: khoảng 8n flop, bộ nhớ 4 vector (không bao giờ lưu ma trận n x n).
  n  = length(b);
  cp = zeros(n,1);  dp = zeros(n,1);    % c', d' sau khi khử
  % --- khử xuôi: biến mỗi hàng thành  x(i) + cp(i)*x(i+1) = dp(i)
  cp(1) = c(1) / b(1);
  dp(1) = d(1) / b(1);
  for i = 2:n
    m = b(i) - a(i) * cp(i-1);          % trụ mới của hàng i
    if i < n
      cp(i) = c(i) / m;
    end
    dp(i) = (d(i) - a(i) * dp(i-1)) / m;
  end
  % --- thế ngược
  x = zeros(n,1);
  x(n) = dp(n);
  for i = n-1:-1:1
    x(i) = dp(i) - cp(i) * x(i+1);
  end
end
