# Tự học: Phương pháp số cho Đại số tuyến tính (lớp KHDL29B)

Bộ tài liệu LaTeX **viết cho người mới học, hướng Khoa học dữ liệu**. Không bám slide của thầy: mỗi bài bắt đầu từ một câu hỏi thực tế (thường là chuyện xảy ra bên trong scikit-learn), đi qua ví dụ số nhỏ làm tay, hình vẽ, rồi mới tới định nghĩa, chứng minh và thuật toán. Code chạy được bằng **Octave** (công cụ của lớp) kèm bản **Python/NumPy**. Mọi kết quả số in trong tài liệu đều là kết quả chạy thật.

**Bắt đầu từ:** `00_lo_trinh_hoc/lo_trinh.pdf` (môn này để làm gì, bản đồ các bài, cách học), sau đó `01_vi_sao_hoc`.

## Các bài

| Thư mục | Câu hỏi của bài | Dùng được gì trong KHDL |
|---|---|---|
| `00_lo_trinh_hoc` | Môn học để làm gì, học thế nào? | Bản đồ môn, cài đặt, sách |
| `01_vi_sao_hoc` | Học môn này làm gì khi đã có scikit-learn? | 4 thí nghiệm: đa thức bậc cao, solver của Ridge, ma trận thưa 1 triệu dòng, PCA = SVD; làm quen Octave |
| `02_ma_tran_vector` | Ax thực sự làm gì? Khi nào Ax = b có nghiệm? | Ma trận dữ liệu, cosine similarity, đa cộng tuyến, chi phí tính toán |
| `03_sai_so_dieu_kien` | Vì sao máy tính đôi khi sai be bét? | Số điều kiện, chuẩn hoá dữ liệu, vì sao Ridge ổn định |
| `04_khu_gauss_lu` | `A\b` bên trong làm gì? | Khử Gauss, LU, chọn trụ; không dùng `inv(A)*b` |
| `05_cholesky_thua` | Ma trận có cấu trúc thì nhanh hơn bao nhiêu? | Cholesky (Ridge, lấy mẫu Gauss nhiều chiều), ba đường chéo, ma trận thưa |
| `06_qr_binh_phuong_toi_thieu` | `LinearRegression.fit` giải bài toán gì? | Bình phương tối thiểu, Gram–Schmidt, Householder, QR |
| `07_tri_rieng` | Hướng nào ma trận không xoay? | PageRank, chuỗi Markov, hiệp phương sai, phương pháp luỹ thừa |
| `08_svd_pca` | Đâu là "hướng quan trọng nhất" của dữ liệu? | SVD, PCA tự viết, nén ảnh, hệ gợi ý, giả nghịch đảo |
| `09_lap_co_dien` | n = 10⁶ ẩn thì giải thế nào? | Jacobi, Gauss–Seidel, SOR; coordinate descent, label spreading |
| `10_krylov_cg_gmres` | `sparse_cg`, `lsqr` hoạt động ra sao? | Gradient descent → CG, GMRES, tiền điều kiện |
| `11_tong_ket_du_an` | Gặp bài toán mới thì chọn thuật toán nào? | Sơ đồ quyết định, 3 dự án, 2 đề ôn + câu hỏi vấn đáp |
| `phu_luc_slide_buoi_1` | (Tham khảo) chép sát slide buổi 1 của thầy | Bảng "trang slide → học kỹ ở bài nào" để đối chiếu khi lên lớp |

Mỗi bài có `ly_thuyet.pdf`, `bai_tap.pdf` (phần A hiểu khái niệm, B tính tay, C Octave/Python, lời giải đầy đủ ở cuối), `code/` (hàm Octave `.m` cài thuật toán của bài), `hinh/` (hình từ dữ liệu, nếu có). Riêng bài 11 gồm `tong_ket.pdf` (sơ đồ chọn thuật toán, bảng tổng hợp, 3 dự án có lời giải) và `de_on_tap.pdf` (2 đề ôn + 36 câu hỏi vấn đáp, có đáp án).

Một số bài dùng dữ liệu của bài trước: bài 06 đọc `05_cholesky_thua/code/diabetes.csv`; bài 11 đọc `08_svd_pca/code/digits.csv` và gọi hàm `.m` của các bài 05–10 qua `addpath`.

## Cách học một bài (≈ 1 tuần, 6–8 giờ)
1. Đọc "Cần nhớ từ bài trước"; quên chỗ nào thì quay lại đúng mục được chỉ.
2. Đọc lý thuyết **với giấy bút**: tự làm lại ví dụ tay trước khi xem lời giải trong bài.
3. Gõ lại code trong Octave (Start Menu → **GNU Octave 11.3.0**; đặt Current Directory vào `code/` của bài), đổi số liệu và quan sát.
4. Làm bài tập A → B → C; bí quá 15 phút mới đọc gợi ý.
5. Trả lời "Câu hỏi tự kiểm tra" bằng lời, như đang giảng cho bạn cùng lớp.

## So với bài giảng trên lớp
- Đã lược bỏ: phương trình tích phân/Galerkin, định lý chia để trị tổng quát (chỉ còn trong phụ lục).
- Nội suy (slide tr. 6–10) chuyển vào bài 03 làm ví dụ số điều kiện; bài toán truyền nhiệt (tr. 11–17) chuyển vào bài 05 và 09.
- Hiện chỉ có slide buổi 1. Khi có slide các buổi sau, có thể bổ sung bảng đối chiếu vào phụ lục.

## Sách tham khảo (ký hiệu trích dẫn)
- **GVL** – Golub & Van Loan, *Matrix Computations* 4th ed. (có trong thư mục môn). `[GVL 2.4, tr. 100]` = mục 2.4, trang PDF 100.
- **HJ** – Horn & Johnson, *Matrix Analysis* 2nd ed. (có trong thư mục môn). Sách lý thuyết, tra chứng minh.
- **Wendland**, *Numerical Linear Algebra: An Introduction* (Cambridge 2017, ISBN 978-1-316-60117-4): sách thầy dùng soạn slide; chưa có file, chỉ trích theo chương.
- **Ford**, *Numerical Linear Algebra with Applications: Using MATLAB* (ISBN 978-0-12-394435-1; bản 2 *…Using MATLAB and Octave*, 2025, ISBN 978-0-443-13476-0): chưa có file.

## Kỹ thuật
- Biên dịch: pdfLaTeX (MiKTeX), chạy **2 lần** trong thư mục bài: `pdflatex ly_thuyet.tex`. Hoặc upload cả thư mục `tu_hoc_PPSDSTT` lên Overleaf.
- `_template/`: preamble chung (các hộp, khối code Octave/Python có chữ Việt, ký hiệu toán), trang bìa, lời nói đầu. Không di chuyển thư mục này.
- Octave 11.3.0 bản portable: `%LOCALAPPDATA%\Programs\octave-11.3.0-w64`. Bản này dùng BLAS tham chiếu nên các phép tính lớn chậm hơn NumPy; số đo thời gian trong tài liệu phụ thuộc máy.
- Python dùng: numpy, scipy, pandas, scikit-learn, matplotlib (không cần mạng; dữ liệu lấy từ `sklearn.datasets` có sẵn hoặc tự sinh có seed).
