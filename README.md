# entmono-lab — Entropy đơn điệu & mật độ hyperbolic của |x|^ℓ+c

Phòng thí nghiệm chính xác/số cho *Monotonicity of entropy and density
of hyperbolicity for |x|^ℓ+c* (Daniel Smania, arXiv:2612.28929, nộp
17/12/2026). Chỉ đọc abstract; lab này kiểm chứng độc lập hai khẳng
định chính — entropy tôpô của `f_c(x)=|x|^ℓ+c` không tăng theo `c`,
tham số hyperbolic mở và trù mật — cùng transversality dương tại điểm
tới hạn tuần hoàn, bằng số học hữu tỉ chính xác ở chỗ làm được. Chưa
đọc toàn văn/Lean formalization của tác giả.

**English summary.** Exact/numeric laboratory for entropy monotonicity
and density of hyperbolicity for `f_c(x)=|x|^ell+c` (arXiv:2612.28929,
abstract only). Exact `Fraction` critical orbits/kneading sequences and
superstable centres by exact-sign bisection; integer Markov transition
matrices at postcritically finite centres with entropy from the exact
characteristic polynomial (Faddeev–LeVerrier); admissible-word counts
from the preimage partition of 0; attracting-cycle multiplier scans;
inverse-derivative (transfer) sums; general `ell>1`. Standard library
only.

## Phạm vi & phương pháp

- **Lớp chính xác (ℓ=2, `Fraction`)**: quỹ đạo điểm tới hạn, dãy
  kneading, dấu của đa thức `c ↦ f_c^p(0)`, tâm superstable chu kỳ
  3–6 bằng chia đôi dấu chính xác (bề rộng khoảng < 10⁻¹² sau 40 vòng).
- **Lớp Markov**: tại tâm superstable, phân hoạch hậu tới hạn +
  `±β` cho ma trận chuyển nguyên; entropy = log nghiệm Perron, lấy từ
  đa thức đặc trưng chính xác.
- **Lớp float**: đếm từ itinerary chấp nhận được độ dài n qua phân
  hoạch tiền ảnh của 0 (ước lượng tăng trưởng lap), quét multiplier
  chu trình hút, tổng đạo hàm nghịch `S_n(x)=Σ 1/|(f^n)'(y)|` trên mọi
  tiền ảnh, và ℓ tổng quát ∈ {1,5; 2; 3; 4}.
- Ước lượng word-ratio ở n hữu hạn có **sàn giả tạo**: khi entropy
  thật = 0, tỉ số n=12 vẫn cho 0,087 (chu kỳ 2) tới 0,179 (cửa sổ
  nhân đôi chu kỳ) vì số từ tăng tuyến tính/đa thức chứ không hằng.
  Mọi kết luận đơn điệu dưới đây đọc kèm sàn này; giá trị Markov mới
  là entropy chính xác tại các tâm.

## Phát hiện chính (benchmark 15 bảng, ~11 giây; 29 test pass ~1,3 giây)

- **Đơn điệu không vi phạm**: lưới c từ −2 tới 0,225 bước 0,025,
  ước lượng h giảm từ log 2 = 0,6931 xuống 0, không một bước tăng nào
  vượt dung sai 0,02. Bậc thang phẳng đúng kiểu entropy: cao nguyên
  trong cửa sổ hyperbolic, rơi ở vùng hỗn loạn.
- **Entropy tại tâm superstable (Markov chính xác)**: p=1 (c=0),
  p=2 (c=−1), p=4 (c≈−1,3107, cascade nhân đôi) đều h=0; p=3
  (c≈−1,754877666247) h=log φ=0,481212 (φ tỉ lệ vàng, khớp 9 chữ số);
  p=5 (c≈−1,6254) h=0,414013; p=6 (c≈−1,4760) h=0,240606. Word-ratio
  n=12 bám sát khi h lớn (0,4829/0,4155) nhưng chậm khi h nhỏ
  (p=6: 0,2942 so 0,2406).
- **Cao nguyên cửa sổ chu kỳ 3**: h ước lượng không đổi 0,4829 suốt
  c∈[−1,76; −1,74] kể cả ngoài cửa sổ hút — entropy hằng trên cửa sổ
  và lân cận, chỉ đổi khi kneading đổi. Quét chu trình hút thấy
  chu kỳ 3 trên [−1,7683; −1,7500] và chu kỳ 6 (nhân đôi của 3) trên
  [−1,7771; −1,7683]; gần khủng hoảng nội tại −1,7903 phát hiện hút
  thất bại (hội tụ quá chậm) dù entropy vẫn ~0,50.
- **Mật độ hyperbolic trên lưới**: 75,1% điểm lưới c∈[−2; 0,25]
  (1000 điểm; 74,4–75,7% khi đổi độ phân giải 250–2000) có chu trình
  hút |multiplier|<0,999 — chủ yếu chu kỳ 1 (44,1%) và 2 (22,1%).
  Ngay khoảng Feigenbaum [−1,45; −1,35] vẫn 53,3% hyperbolic (chu kỳ
  4/8/16… của cascade), khoảng hỗn loạn [−1,8; −1,7] còn 31,0%, và
  lõi cửa sổ chu kỳ 3 [−1,76; −1,75] đạt 99,9%. Lưới hữu hạn không
  chứng minh trù mật, nhưng không thấy khoảng nào "trống" hyperbolic.
- **Transversality**: `d/dc f_c^p(0)` tại tâm p=1..6 là
  +1, −1, −5,65, +1,73, −12,35, +9,56 — không bao giờ gần 0, độ lớn
  tăng theo chu kỳ; dấu không đơn giản luân phiên (−,− ở p=2,3).
- **Tổng đạo hàm nghịch** `S_n(0,3)`: tại c=−2 giảm đơn điệu hội tụ
  0,64391; tại tâm chu kỳ 2 (c=−1) tắt hình học tỉ số ~0,31 xuống
  0,00027 ở n=8; tại tâm chu kỳ 3 tắt chậm 0,698→0,439; nhưng c=−1,5
  dao động vượt 1 (đỉnh 1,158) — cận tổng nghịch của bài báo cần
  "tới lần quay đầu đầu tiên", tổng thô toàn cục không bị chặn bởi 1.
- **ℓ tổng quát**: c nhỏ nhất còn quỹ đạo tới hạn bị chặn là
  `c_min=−2^{1/(ℓ−1)}` (−4; −2; −1,414; −1,260 cho ℓ=1,5;2;3;4) và
  tại đó h=log 2 với mọi ℓ (phân hoạch tiền ảnh đầy đủ 2ⁿ từ); lưới
  đơn điệu theo c không vi phạm ở cả bốn ℓ.
- **Đếm từ**: c=−2 nhân đôi tuyệt đối 4,8,…,4096; c=−1 tăng tuyến
  tính đúng +2 mỗi bước; c=0 hằng 2; điểm Feigenbaum tăng dưới hàm
  mũ (300 từ ở n=12, tỉ số vẫn 0,283 — sàn giả tạo lớn nhất).

## Chạy

```bash
python3 -m unittest discover -s tests   # 29 test
python3 benchmarks/bench_entmono.py     # 15 bảng
```

Thư viện chuẩn thuần, Python ≥ 3.10.

## Việc tiếp (v0.2)

Đọc toàn văn đối chiếu cận tổng đạo hàm nghịch "first return" và
hình thức hoá Lean; entropy chính xác qua kneading determinant cho
tham số hậu tới hạn tổng quát (không chỉ superstable); quét mật độ
hyperbolic thích ứng quanh điểm Feigenbaum/cửa sổ nhỏ; ℓ<2 gần 1
(đạo hàm kỳ dị tại 0) và transversality ℓ tổng quát; word count
n=16–18 bằng đệ quy tỉa để hạ sàn giả tạo.
