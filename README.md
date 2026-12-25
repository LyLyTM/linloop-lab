# linloop-lab

Tính dừng của vòng lặp ràng buộc tuyến tính trên số nguyên
`A x + B x' >= c`: census exact các vòng lặp nhỏ (`d = 1, 2`,
`k <= 2` hàng, hệ số nhỏ) phân loại bằng chứng chỉ kiểm chứng được —
hàm xếp hạng tuyến tính (Farkas), chu trình tường minh, tia
`x0 + t v`, rỗng (vacuous) hữu tỉ/nguyên, và unroll hữu hạn — phần
còn lại ghi trung thực là `unknown`.

**English summary.** Exact census of small integer linear constraint
loops `A x + B x' >= c` (`d = 1`: 7,875 loops with coefficients in
`[-2, 2]`, `k <= 2`; `d = 2`: 29,403 loops with entries in
`{-1, 0, 1}`, `k = 2`), each classified by a checkable certificate:
explicit cycle, linear ray `x0 + t v`, rational/integer vacuity,
linear ranking function proved by exact rational Farkas combinations
(a proved decrease `> 0` suffices, since the ranking is
integer-valued), or finite unrolling infeasibility after gcd
rounding. Only 254/7,875 (3.2%) at `d = 1` and 120/29,403 (0.41%) at
`d = 2` stay unknown, and rechecking with bigger boxes/rays/deeper
unrolling resolves none of them. A single row (`k = 1`, `d = 2`, all
243 rows) terminates only when vacuous: 234 cycle, 8 ray, 1 vacuous.
Box truncation is misleading: of the 2,381 box-acyclic `d = 1`
loops, 512 (21.5%) have a ray and do not terminate, and 84 have a
box run of length 20 (the full box diameter). Perturbing one `c`
entry by `+-1` flips the classification in 9.67% of 31,250 cases.
The unknown class is genuinely mixed: `x >= 0, x' >= 2x + 1` and the
guarded Fibonacci loop do not terminate but have no cycle, no linear
ray and no ranking, while `x + x' <= 1, 2x' >= 1` terminates (every
successor is a dead end) with no linear ranking at all. Standard
library only.

## Nguồn và phạm vi

- Bài báo: Toghrul Karimov, Joël Ouaknine, James Worrell,
  *Termination is Undecidable for Linear Constraint Loops over the
  Integers*, arXiv:2612.41275 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.41275.
- Lab này **chỉ đọc abstract**: không tái lập chứng minh không quyết
  định được của bài báo (cần toàn văn). Abstract khẳng định: không
  quyết định được việc mọi run từ mọi trạng thái đầu có hữu hạn hay
  không, ngay cả khi `d, k` cố định và mỗi trạng thái đầu chỉ tới
  được hữu hạn trạng thái. Lab tự hình thức hoá các chứng chỉ
  dừng/không dừng ở quy mô nhỏ và đo độ bao phủ của chúng — các họ
  và census dưới đây là của lab, không phải của bài báo.

## Mô hình của lab

Một vòng lặp là các hàng `(a, b, c)` nghĩa là `a.x + b.x' >= c` mọi
hàng, `x, x'` là trạng thái nguyên trước/sau một chuyển đổi. Vòng
lặp **dừng** nếu mọi run từ mọi trạng thái đầu đều hữu hạn. Chứng
chỉ (`linloop/core.py`, số học hữu tỉ exact, simplex Bland tự viết
đối chiếu oracle liệt kê đỉnh trong test):

- `cycle`: chu trình trạng thái tường minh (tìm trong hộp hữu hạn
  nhưng chuyển đổi đúng toàn cục) — run vô hạn.
- `ray`: `x0 + t v`, `v != 0`, là run vô hạn; điều kiện đúng là
  `x0 -> x0 + v` là chuyển đổi và `(a + b).v >= 0` mọi hàng.
- `vacuous` / `vacuous-int`: hàng không khả thi trên hữu tỉ (Farkas),
  hoặc sau khi làm tròn gcd `a.x + b.x' >= g*ceil(c/g)` (đúng trên
  nguyên) — không có chuyển đổi nào.
- `ranking`: `w.x` giảm dọc mọi chuyển đổi và bị chặn dưới trên các
  trạng thái có trạng thái kế, cả hai chứng minh bằng tổ hợp Farkas
  exact; `w` duyệt hướng nguyên thủy trong `{-2,...,2}^d`. Giảm
  chứng minh được `> 0` là đủ (không cần `>= 1`) vì `w.x` nguyên
  trên trạng thái nguyên.
- `unrollL`: unroll `L` bước (biến `x0..xL`, sau làm tròn gcd) không
  khả thi hữu tỉ — không run nào có `L` chuyển đổi.
- `unknown`: không chứng chỉ nào quyết định được; lab không đoán.

Thứ tự kiểm tra chu trình/tia trước rỗng/ranking là an toàn vì các
chứng chỉ loại trừ lẫn nhau (ranking loại trừ chu trình và tia;
rỗng loại trừ mọi chuyển đổi) — test kiểm chứng trên census `d = 1`.

## Phát hiện chính

- **Census `d = 1`** (7.875 vòng, hệ số `[-2, 2]`, `k <= 2`, hộp bán
  kính 10): cycle 5.494, ranking 1.106, ray 512, vacuous 457,
  unroll2 44, vacuous-int 8, **unknown 254 (3,2%)**. Kiểm lại unknown
  bằng hộp bán kính 6→lớn hơn, tia `|v| <= 8`, unroll tới 6 bước:
  không vòng nào được giải quyết thêm.
- **Census `d = 2`** (29.403 vòng `k = 2`, hệ số `{-1,0,1}`, hộp bán
  kính 2): cycle 26.329, ray 2.432, vacuous 362, ranking 160,
  **unknown 120 (0,41%)**; kiểm lại hộp bán kính 4/tia lớn/unroll 6
  cũng không giải quyết thêm vòng nào. Chứng chỉ đơn giản bao phủ
  gần hết ở hệ số nhỏ — phần khó của bài toán không quyết định được
  nằm ngoài quy mô này.
- **Một hàng không bao giờ dừng trừ khi rỗng**: `k = 1`, `d = 2`, đủ
  243 hàng: 234 cycle, 8 ray, 1 vacuous, 0 ranking. (Lý do: nếu
  `(a+b).x >= c` có nghiệm nguyên thì có điểm cố định; ngược lại
  hoặc rỗng hoặc có tia theo hướng `b`.)
- **Hộp cắt cụt gây hiểu lầm**: vòng không chu trình trong hộp chưa
  chắc dừng. Ở `d = 1`, 2.381 vòng không chu trình trong hộp bán
  kính 10 thì 512 (21,5%) có tia (không dừng) và 254 unknown; 84
  vòng có run trong hộp dài 20 (toàn bộ đường kính hộp). Tăng bán
  kính hộp `d = 2` 1→2→3 chỉ nâng tỉ lệ tìm thấy chu trình
  87,64% → 89,55% → 90,09% — chu trình ngoài hộp và tia vẫn còn.
- **Unknown là hỗn hợp thật, hai phía đều có ví dụ tường minh**:
  `x >= 0, x' >= 2x + 1` không dừng (run `x -> 2x + 1`) nhưng không
  chu trình, không tia tuyến tính, không ranking; Fibonacci có guard
  `x' = x + y, y' = x, x >= 1, y >= 0` cũng vậy. Ngược lại
  `x + x' <= 1, 2x' >= 1` **dừng** — mọi trạng thái kế đều là ngõ
  cụt, độ rộng phân nhánh `1 - x0` tăng không chặn khi `x0 -> -inf`
  — nhưng không có ranking tuyến tính nào; chỉ unroll 2 bước +
  làm tròn gcd mới chứng minh được. `2x >= 1, 2x <= 1` rỗng trên
  nguyên nhưng khả thi hữu tỉ tại `x = 1/2`.
- **Nhạy với hằng số**: đổi một `c` đi `+-1` lật nhãn phân loại ở
  3.023/31.250 (9,67%) trường hợp census `d = 1`; riêng
  ranking → cycle 586 và cycle → ranking 604 — biên dừng/không dừng
  dày đặc ngay ở hệ số nhỏ.
- **Affine xác định `x' = M x`**, `M in {-1,0,1}^{2x2}`: không guard
  thì 81/81 có chu trình vì `0` luôn là điểm cố định. Thêm guard
  `x + y >= 1`: cycle 24, ranking 14, unroll3 24, unroll4 4,
  unknown 15 — họ lũy linh dừng nhờ unroll, không nhờ ranking.
- **Tới được hữu hạn không có nghĩa đơn giản**: countdown phân nhánh
  `x >= 0, 0 <= x' <= x - 1` từ `n` tới đúng `n + 1` trạng thái
  nhưng có `2^(n-1)` run; countdown thường mất guard là thành tia
  xuống, giảm `x - x' >= 1` thành `>= 0` là thành chu trình, còn
  guard yếu đi `x >= -5` hay chuyển guard sang `x'` vẫn ranking.
- **Giới hạn lưới `w`**: vòng kiểu từ điển
  `x' <= x, M(x - x') + (y - y') >= 1, x, y >= 0` có ranking
  `w = (M, 1)`; lab tìm thấy với `M = 2` và ghi `unknown` với
  `M = 3` chỉ vì `w` nằm ngoài lưới duyệt — unknown của lab là giới
  hạn chứng chỉ, không phải khẳng định toán học.

## Chạy

```bash
python3 -m unittest discover -s tests   # 17 test
python3 -m benchmarks.bench             # 10 bảng, ~68 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## Việc tiếp theo (v0.2)

Đọc toàn văn đối chiếu cấu trúc rút gọn không quyết định được của
bài báo (d, k cố định nhỏ nhất, tới được hữu hạn); quyết định exact
cho `d = 1` bằng phân tích khoảng trạng thái kế; ranking phi tuyến
(max của tuyến tính, từ điển) và cắt Chvátal–Gomory tổng quát cho
unknown; chứng chỉ không dừng dạng tăng trưởng mũ/tựa tia bậc hai;
census `d = 2, k = 3` phá đối xứng.
