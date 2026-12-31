function S = tuong_dong_cosine(X)
  % TUONG_DONG_COSINE  Ma trận độ tương đồng cosine giữa các HÀNG của X
  %   X : m x n (mỗi hàng một đối tượng: người dùng, văn bản, ...)
  %   S : m x m, S(i,j) = cos góc giữa hàng i và hàng j
  %       = (x_i . x_j) / (||x_i|| * ||x_j||)
  % Cách làm: chia mỗi hàng cho độ dài của nó (chuẩn hoá về độ dài 1),
  % rồi nhân Xn * Xn'  -> mọi tích vô hướng cùng lúc (một phép nhân ma trận).
  do_dai = sqrt(sum(X .^ 2, 2));          % độ dài từng hàng (vector cột m x 1)
  if any(do_dai == 0)
    error('tuong_dong_cosine: có hàng toàn số 0, cosine không xác định');
  end
  Xn = X ./ do_dai;                       % chia hàng i cho do_dai(i)
  S = Xn * Xn';
end
