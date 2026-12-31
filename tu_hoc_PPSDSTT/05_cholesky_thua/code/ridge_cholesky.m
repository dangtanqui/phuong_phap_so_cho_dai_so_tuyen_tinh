function [w, w0] = ridge_cholesky(X, y, alpha)
% RIDGE_CHOLESKY  Hồi quy Ridge giống sklearn Ridge(solver='cholesky').
%   Cực tiểu  ||y - w0 - X*w||^2 + alpha*||w||^2   (không phạt hệ số chặn w0).
%   Bước 1: trung tâm hoá X và y (để tách hệ số chặn ra).
%   Bước 2: giải (Xc'*Xc + alpha*I) w = Xc'*yc bằng Cholesky.
%   Bước 3: w0 = mean(y) - mean(X)*w.
  mx = mean(X, 1);   my = mean(y);
  Xc = X - mx;       yc = y - my;
  p  = size(X, 2);
  A  = Xc' * Xc + alpha * eye(p);      % đối xứng xác định dương khi alpha > 0
  R  = chol(A);                        % Octave trả về R tam giác trên, A = R'*R
  w  = R \ (R' \ (Xc' * yc));          % hai lần thế (Octave nhận ra tam giác)
  w0 = my - mx * w;
end
