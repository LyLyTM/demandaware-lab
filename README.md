# demandaware-lab — Throughput mạng demand-aware: census exact quy mô nhỏ

Mô phỏng exact (số hữu tỉ `Fraction`, thư viện chuẩn thuần) cơ chế trong
*Computing the Demand-Aware Network Throughput is NP-hard* (Gonzalez,
Kharma, Bentert, Schintke, Schmid; arXiv:2612.39041, nộp 23/12/2026).
Lab chỉ đọc abstract của bài báo: **không** tái lập chứng minh NP-hard
(doubly stochastic, hay quyết định throughput = 1 cho doubly
substochastic thưa ≤3 phần tử khác 0 mỗi hàng/cột) của tác giả. Mọi
định nghĩa dưới đây là hình thức hoá của lab; số liệu là của lab.

## Hình thức hoá

- `n` nút, ma trận nhu cầu `D` (phần tử `Fraction`, đường chéo 0).
  Topology là đồ thị vô hướng đơn có bậc tối đa `≤ d` (ngân sách cổng
  mỗi nút); mỗi cạnh cho một cung có hướng dung lượng 1 mỗi chiều.
- Throughput `θ(G, D)` là hệ số lớn nhất sao cho nhu cầu `θ·D` định
  tuyến đồng thời được (đa luồng phân số, chia nhỏ được, nhiều chặng).
  Tính exact bằng LP simplex hai pha quy tắc Bland tự viết, kiểm chứng
  đối chiếu liệt kê đỉnh brute-force trên LP ngẫu nhiên nhỏ.
- **Demand-aware**: `θ*(D, d) = max_G θ(G, D)` — census toàn bộ topology
  bậc `≤ d` (cắt tỉa bằng cận bậc nút). **Demand-oblivious**: `G` cố
  định trước khi biết `D`. **Nới lỏng phân số**: dung lượng `c_ij ≥ 0`
  với ngân sách vào/ra `d` mỗi nút, chọn chung với định tuyến — một LP
  duy nhất, phía đa thức của khoảng cách rời rạc.

## Phát hiện chính (số liệu lab, benchmark 10 bảng ~84 giây)

1. **Nới lỏng phân số có dạng đóng và luôn đạt trần**: `θ_frac =
   d / max(tổng hàng, tổng cột lớn nhất)` exact (định tuyến trực tiếp
   `c = θ·D` đạt được, ngân sách nguồn/đích cấm hơn). Với `D` doubly
   stochastic, `θ_frac = d` đúng tuyệt đối — nên **toàn bộ** khoảng
   cách aware/phân số là giá của tính rời rạc topology: tại `n=4, d=2`,
   `θ*/d` trung bình chỉ 0,6675 (min 0,5000, max 0,8571 trên họ 18 ma
   trận DS).
2. **Permutation demand: loại chu trình quyết định tất cả**. Nhu cầu
   chu trình dài `n` cho `θ* = n/(n−1)` exact (`3/2, 4/3, 5/4, 6/5`
   tại `n=3..6, d=2`) với **topology tối ưu duy nhất** là chính chu
   trình hỗ trợ: mỗi luồng chia `(n−1)/n` đi thẳng, `1/n` đi vòng
   ngược chiều, hai chiều cung tách dung lượng nên cân bằng tại
   `θ(n−1)/n = 1`. Ngược lại nhu cầu chu trình ngắn (3+2 tại `n=5`,
   ba swap tại `n=6`, hai swap tại `n=4`) bị **chặn đúng `θ* = 1`**
   dù có 8–54 topology tối ưu — không khai thác được chiều ngược.
3. **Giá của obliviousness đo được exact**: họ DS `n=4, d=2` (9
   permutation + 9 tổ hợp lồi hai derangement): aware trung bình
   1,3349; topology oblivious tốt nhất (chu trình C4) đạt trung bình
   1,1934, xấu nhất 1,0000 — giá **1,1186×** theo trung bình. Nhưng ở
   nhu cầu permutation xấu nhất, aware và oblivious **bằng nhau đúng
   1,0000**: nhu cầu swap chặn cả hai, biết trước nhu cầu không cứu
   được ca tệ nhất, chỉ nâng trung bình. Oblivious C5 tại `n=5` trên
   44 derangement: trung bình 1,0038, min 0,8333 — có nhu cầu mà
   topology cố định không phục vụ nổi dù aware luôn ≥ 1.
4. **Định tuyến nhiều chặng là bắt buộc, không phải tối ưu thêm**:
   aware chỉ-đi-thẳng trung bình 0,7222 so nhiều chặng 1,3349 (`n=4`),
   và bằng **0** trong 6/18 ca `n=4` cùng cả 3/3 ca DS `n=5` — hỗ trợ
   của nhu cầu tổ hợp lồi vượt ngân sách bậc 2 nên một số cặp nhu cầu
   không có cạnh trực tiếp trong bất kỳ topology khả thi nào.
5. **Ngân sách bậc có ngưỡng nhảy**: `n=4` họ DS, `θ*` trung bình
   0,1667 (`d=1`, phần lớn bằng 0 vì topology matching ngắt kết nối
   nhu cầu) → 1,3349 (`d=2`) → 2,1000 (`d=3`, min đúng 2,0000 khi đồ
   thị đầy đủ khả thi). Thêm một cổng mỗi nút từ 1 lên 2 nhân
   throughput aware lên 8 lần; từ 2 lên 3 chỉ 1,57 lần.
6. **Quyết định `θ* ≥ 1` cho nhu cầu thưa substochastic** (≤3 phần tử
   khác 0 mỗi hàng/cột, chuẩn hoá tổng lớn nhất = 1 — dạng bài toán
   quyết định abstract nêu là NP-hard): tại `d=1`, `θ* ∈ {0, 1}` đúng
   tuyệt đối và chỉ 1/40 (`n=5`), 1/30 (`n=6`) ca đạt 1 — topology
   matching hoặc khớp đúng hỗ trợ nhu cầu, hoặc một cặp nhu cầu bị
   ngắt kết nối và throughput sụp về 0. Tại `d=2` (`n=5`) cả 12/12 ca
   đạt `θ* ≥ 1`, tỉ lệ so nới lỏng phân số trung bình 0,7339.
7. **Heuristic tìm topology không đáng tin ở quy mô census được**:
   local search đổi cạnh (4 lần khởi động lại) tại `n=5, d=2` DS chạm
   tối ưu exact chỉ 1/3 ca, khoảng cách trung bình 0,0746, tệ nhất
   0,1667 (hụt 14% throughput) — bề mặt tối ưu đủ gồ ghề để hill
   climbing kẹt, đúng tinh thần NP-hard của abstract dù lab không
   chứng minh độ khó.
8. **Nhu cầu càng mịn càng dễ vượt 1**: DS là tổ hợp lồi của `k`
   derangement (`n=4, d=2`): `θ*` trung bình 1,2500 (`k=1`,
   permutation thuần) → 1,3696 (`k=2`) → 1,3419 (`k=3`) → 1,5039
   (`k=6`). Nhu cầu tập trung vào ít cặp là ca khó; trải nhu cầu ra
   nhiều cặp cho topology nhiều đường vòng khai thác hơn.
9. **Census topology phình nhanh**: số đồ thị bậc `≤2` là 41 / 253 /
   1.858 tại `n=4/5/6`; bậc `≤3` là 64 / 768 / 12.068. Cận bậc nút
   cắt tỉa mạnh cho nhu cầu thưa nhưng gần như vô dụng cho DS (mọi
   topology 2-regular đều có cận 2), nên census exact DS `n=6` đã ở
   mức ~53 giây một ca — brute force chết rất sớm, trước cả khi
   NP-hard kịp cắn.

## Giới hạn

Chỉ abstract được đọc; mô hình cổng/bậc, dung lượng cung tách chiều
và họ nhu cầu là của lab, có thể khác mô hình gốc của Bentert–Avin–
Schmid mà abstract nhắc. Census exact giới hạn `n ≤ 6, d ≤ 3`; họ nhu
cầu DS `n=4` gồm 18 ma trận, các ca `n=5` là mẫu seed cố định — số
liệu là minh chứng cơ chế, không phải định lý. Không khẳng định nào
về độ khó tính toán được chứng minh ở đây.

## Chạy

```bash
PYTHONPATH=. python3 -m unittest discover -s tests   # 19 test
PYTHONPATH=. python3 -m benchmarks.bench             # 10 bảng, ~84 giây
```

## English summary

Exact rational-arithmetic lab for demand-aware network throughput
(abstract of arXiv:2612.39041 only; no reproduction of the NP-hardness
proofs). A topology is a simple graph of maximum degree at most d
(per-node port budget), each edge giving a unit-capacity directed arc
in each direction; throughput theta(G, D) is the largest scaling of the
demand matrix routable by fractional multi-commodity flow, computed
exactly with a hand-written two-phase Bland simplex over Fractions and
checked against brute-force vertex enumeration. The demand-aware
optimum is found by census over all degree-bounded topologies. The
fractional capacity relaxation has the closed form d / max(row, column
sum), hence equals d exactly for doubly stochastic demands: the entire
aware/fractional gap (mean theta*/d = 0.6675 at n=4, d=2) is the price
of topology discreteness. Permutation demands split by cycle type: an
n-cycle demand achieves theta* = n/(n-1) with the support cycle as the
unique optimal topology (counter-directional arcs carry the long way
round), while short-cycle demands (3+2, swaps) are capped at exactly
1. The price of obliviousness on an 18-matrix doubly stochastic family
at n=4 is 1.1186x on average, yet aware and oblivious coincide at
exactly 1 on the worst permutation demand. Direct-only routing scores
0 whenever the demand support exceeds the port budget (all sampled
n=5 doubly stochastic instances); multi-hop is mandatory. For sparse
substochastic demands scaled to the boundary, d=1 gives theta* in
{0, 1} with only 1/40 (n=5) and 1/30 (n=6) of instances reaching 1,
while d=2 reaches it in 12/12. Edge-swap local search hits the exact
optimum in only 1 of 3 n=5 instances, and smoother demands (convex
combos of more derangements) are systematically easier to serve above
theta = 1.
