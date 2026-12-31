function [Q, R] = gram_schmidt_cb(A)
% GRAM_SCHMIDT_CB  Gram–Schmidt CẢI BIÊN (modified): A = Q*R (dạng rút gọn).
%   Cùng kết quả với bản cổ điển nếu tính đúng tuyệt đối, nhưng thứ tự khác:
%   ngay khi có q_k, ta trừ thành phần theo q_k khỏi TẤT CẢ các cột còn lại.
%   Hệ số r_kj = q_k' * v_j được tính từ v_j ĐÃ được làm sạch một phần,
%   nên sai số làm tròn không tích luỹ mạnh như bản cổ điển.
%   Chi phí ~ 2mn^2 flop (bằng bản cổ điển).
  [m, n] = size(A);
  Q = zeros(m, n);  R = zeros(n, n);
  V = A;                                     % các cột đang được "làm sạch"
  for k = 1:n
    R(k, k) = norm(V(:, k));
    Q(:, k) = V(:, k) / R(k, k);
    for j = k+1:n
      R(k, j) = Q(:, k)' * V(:, j);          % dùng v_j hiện tại, không dùng a_j
      V(:, j) = V(:, j) - R(k, j) * Q(:, k);
    end
  end
end
