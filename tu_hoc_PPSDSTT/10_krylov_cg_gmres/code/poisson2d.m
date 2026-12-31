function A = poisson2d(N)
% POISSON2D  Ma trận thưa của bài toán truyền nhiệt / Poisson 2D trên lưới N x N.
%   A = poisson2d(N) trả về ma trận thưa cỡ N^2 x N^2:
%   mỗi hàng có 4 trên đường chéo và -1 tại (tối đa) 4 điểm hàng xóm
%   (trên, dưới, trái, phải) theo khuôn 5 điểm. Các điểm được đánh số theo từng
%   hàng của lưới. Hệ A*u = h^2 * f, với h = 1/(N+1), là rời rạc hoá của
%   -(u_xx + u_yy) = f trên hình vuông đơn vị, u = 0 trên biên.
  e = ones(N, 1);
  T = spdiags([-e 2*e -e], -1:1, N, N);   % ma trận ba đường chéo 1D (bài 05)
  I = speye(N);
  A = kron(I, T) + kron(T, I);            % 2D = "1D theo x" + "1D theo y"
end
