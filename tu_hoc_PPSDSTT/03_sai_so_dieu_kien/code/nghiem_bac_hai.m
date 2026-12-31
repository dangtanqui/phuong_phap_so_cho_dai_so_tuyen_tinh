function [x1, x2] = nghiem_bac_hai(a, b, c, cach)
% NGHIEM_BAC_HAI  Hai nghiệm thực của a*x^2 + b*x + c = 0 (giả sử b^2 - 4ac > 0).
%   cach = 'ngay_tho' : dùng thẳng công thức (-b +- sqrt(delta)) / (2a)
%   cach = 'on_dinh'  : tính nghiệm lớn (về trị tuyệt đối) bằng phép CỘNG cùng dấu,
%                       rồi suy nghiệm nhỏ từ Vi-ét: x1*x2 = c/a  (tránh triệt tiêu)
%   x1 là nghiệm có trị tuyệt đối lớn, x2 là nghiệm có trị tuyệt đối nhỏ.
  if nargin < 4
    cach = 'on_dinh';
  end
  sd = sqrt(b^2 - 4*a*c);
  if strcmp(cach, 'ngay_tho')
    r1 = (-b + sd) / (2*a);
    r2 = (-b - sd) / (2*a);
    if abs(r1) >= abs(r2)
      x1 = r1;  x2 = r2;
    else
      x1 = r2;  x2 = r1;
    end
  else
    % -b và -sign(b)*sd cùng dấu -> phép cộng, không mất chữ số
    if b >= 0
      x1 = (-b - sd) / (2*a);
    else
      x1 = (-b + sd) / (2*a);
    end
    x2 = c / (a * x1);          % Vi-ét
  end
end
