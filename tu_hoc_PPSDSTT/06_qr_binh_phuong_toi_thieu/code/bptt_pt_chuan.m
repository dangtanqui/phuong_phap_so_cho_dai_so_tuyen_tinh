function x = bptt_pt_chuan(A, b)
% BPTT_PT_CHUAN  Bình phương tối thiểu qua PHƯƠNG TRÌNH CHUẨN (A'A) x = A'b.
%   Dùng Cholesky (bài 05) vì A'A đối xứng xác định dương khi cột A độc lập.
%   Rẻ (~ mn^2 + n^3/3 flop) nhưng số điều kiện bị BÌNH PHƯƠNG:
%   kappa(A'A) = kappa(A)^2  ->  mất gấp đôi số chữ số đúng.
  G = A' * A;
  R = chol(G);                 % G = R'*R; báo lỗi nếu G không xđd trên máy
  x = R \ (R' \ (A' * b));
end
