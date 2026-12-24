# qrngwindow-lab

Mô hình đồ chơi **chính xác tuyệt đối** (`fractions.Fraction`, thư viện
chuẩn thuần) của **cửa sổ trích xuất thích ứng cho QRNG khi min-entropy
không dừng**: *khi nguồn entropy xấu đi giữa chừng, chuyển kích thước cửa
sổ và số hạng hiệu chỉnh mua được gì, và chúng sụp đổ ở đâu?* Lấy cảm
hứng từ abstract của arXiv:2612.38484 — *Adaptive Extraction Window Length
for Quantum Random Number Generators under Non-Stationary Min-Entropy*
(Ki-soon Yu, Chang Nyoung Song, Minseop Choi, nộp 23/12/2026).

> Chỉ đọc abstract. Repo này **không** tái lập hệ thống hay bất kỳ số liệu
> nào của tác giả (tổng bit chấp nhận cao hơn cửa sổ cố định 7,2–12,1%,
> cửa sổ gắn cờ 282→130 là khẳng định của tác giả). Nó tự định nghĩa một
> mô hình rời rạc nhỏ mà mọi kỳ vọng đều tính exact, để soi cơ chế.

## Mô hình

- Nguồn phát bit iid với `P(bit=1) = p ≥ 1/2`; min-entropy mỗi bit
  `H = −log2(p)`. Không bao giờ tính log: độ dài đầu ra `m` trích từ `n`
  bit là *an toàn* iff `2^m · p^n ≤ 1` — bất đẳng thức hữu tỉ exact.
- Mỗi bước: cửa sổ quan sát `W_o` bit ở chế độ `p_obs`, ước lượng
  `p_hat = max(k, W_o−k)/W_o`; độ dài chọn cho cửa sổ trích xuất `W_e` bit
  kế tiếp (ở chế độ `p_ext`, có thể đã đổi) là `m` lớn nhất thỏa
  `2^m · p_hat^W_e ≤ 1`, trừ correction nền `c0` (biên tin cậy) và
  correction phụ khi dị biệt cao.
- Cửa sổ bị *gắn cờ* (over-extraction) khi `m` vượt độ dài an toàn thật
  của `p_ext`. Thước đo theo abstract: tổng bit trên cửa sổ được chấp
  nhận, tỉ lệ cửa sổ gắn cờ; thêm bit thừa kỳ vọng và tỉ lệ chấp nhận
  trên mỗi bit thô tiêu thụ (để so công bằng các cỡ cửa sổ).
- Chính sách: cửa sổ cố định; chuyển cửa sổ theo chỉ số dị biệt
  `D = |p_hat − p_hat_trước|` so ngưỡng `tau` (thang 16/32/64); correction
  phụ `+8` bit khi `D > tau` (kể cả biến thể loại bỏ cửa sổ); kết hợp cả
  hai; oracle biết `p_ext`. Kỳ vọng exact qua pmf nhị thức + DP trạng
  thái chính sách. Lịch chế độ: hằng, bước nhảy (kèm độ trễ quan sát),
  trôi tuyến tính, dao động.

## Phát hiện chính (benchmark 9 bảng, ~17 giây)

- **Không correction, cửa sổ càng lớn càng bị gắn cờ nhiều** (dừng,
  `p=3/4`): `P(flag)` tăng 31,72% → 36,98% → 40,65% → 43,34% → 45,27% →
  46,65% khi `W = 8…256`, tiến về 1/2 — trung vị `m_hat` nằm trên sàn
  `floor(W·H)` an toàn, nên ước lượng điểm không biên là đồng xu lật.
  Correction nền tối ưu theo bit chấp nhận tăng cỡ `√W` (`c* = 0, 0, 2,
  6, 12, 17`), và ngay tại `c*` vẫn gắn cờ 8,67–31,72%: tối ưu thông
  lượng chấp nhận và tối ưu an toàn là hai điểm khác nhau.
- **Correction không cứu được ước lượng cũ** (quan sát ở `p=1/2`, trích
  xuất ở `p=3/4`, `W=64`): `P(flag) = 99,99%` tại `c=0`, vẫn 94,01% tại
  `c=18` — khoảng entropy `64·(1−H(3/4)) ≈ 37` bit nuốt mọi biên hợp lý;
  bit thừa kỳ vọng 29,12 tại `c=0`. Chỉ phát hiện rồi chuyển/loại cửa sổ
  mới cắt được, và chỉ sau khi đã có block hậu thay đổi.
- **Chỉ số dị biệt là bài toán ROC thật** (`W=64`): `tau=1/16` báo động
  giả 35,77% khi dừng, phát hiện bước `1/2→3/4` 96,91% nhưng bước nhỏ
  `5/8→3/4` chỉ 75,84%; `tau=1/8` báo giả 8,22%, phát hiện 84,68% /
  46,25%; `tau=1/4` gần như không bao giờ kích hoạt (phát hiện 19,42%).
- **Thích ứng thắng theo tỉ lệ khi có bước nhảy, thua khi dừng**: bước
  `1/2→3/4` (trễ quan sát 1, 12 bước, `c0=6`) tỉ lệ chấp nhận cố định
  0,4837 / gắn cờ 1,779 so chuyển+hiệu chỉnh 0,4887 / 1,165; nhưng dừng
  `p=3/4` thì 0,2398 / 1,873 so 0,2002 / 1,146 — báo động giả thu hẹp
  cửa sổ và đốt thông lượng. `tau=1/8` gần như miễn phí khi dừng
  (0,2321) mà giữ nguyên tỉ lệ khi nhảy (0,4882); `tau=1/64` sụp về cửa
  sổ nhỏ nhất (tỉ lệ dừng 0,1384, gắn cờ chỉ 0,510 — mua an toàn bằng
  thông lượng).
- **Chuyển cửa sổ và correction mua hai thứ khác nhau**: chỉ chuyển cho
  tỉ lệ cao nhất khi nhảy (0,5072) nhưng tổng bit thấp vì tiêu thụ ít
  bit thô hơn (602,9 so 768); chỉ correction giữ tổng bit (356,59) nhưng
  tỉ lệ thấp nhất (0,4643). Loại bỏ hẳn cửa sổ dị biệt gần như không hơn
  `+8` (gắn cờ 1,111 so 1,165, tổng bit thấp hơn) vì cửa sổ gắn cờ vốn
  đã mất trắng — correction vượt quá phần thừa là lãng phí.
- **Độ trễ quan sát là chi phí không chính sách nào tránh được**: mỗi
  bước trễ thêm ~0,84 cửa sổ gắn cờ và ~22 bit thừa cho cửa sổ cố định
  (trễ 0→3: gắn cờ 0,936→3,463, thừa 4,84→71,78); thích ứng cắt khoảng
  một phần ba nhưng khoảng cách tuyệt đối giãn theo trễ.
- **Dao động nhanh giết thích ứng**: chế độ luân phiên `1/2↔3/4` mỗi 2
  bước, cố định đạt tỉ lệ 0,5036 còn thích ứng 0,4078 — nó đuổi theo chế
  độ vừa rời đi. Trôi tuyến tính thì thích ứng giảm gắn cờ gần nửa
  (1,971→1,098) với tỉ lệ gần như nguyên (0,4531→0,4466).
- **Khoảng cách tới oracle chủ yếu là lỗi ước lượng, không phải thích
  ứng**: dừng `p=3/4`, oracle tỉ lệ 0,4062 so cố định tốt nhất 0,2398 —
  sàn `floor` + phương sai `p_hat` + mất trắng cửa sổ gắn cờ ăn hơn 40%
  thông lượng trước khi tính đến không dừng.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test
python3 -m benchmarks.bench             # 9 bảng, ~17 giây
```

## English summary

Exact rational toy model of adaptive extraction-window length for a QRNG
with non-stationary min-entropy (inspired by the abstract of
arXiv:2612.38484; no author system or numbers reproduced). Output length
`m` from `n` bits at bias `p` is safe iff `2^m · p^n ≤ 1`, so no logs are
ever computed; expectations over observation counts and policy state are
exact `Fraction` DPs. Findings: without a correction margin the flag
probability *rises* toward 1/2 as the window grows (31.7%→46.7% for
W=8…256 at p=3/4) and the throughput-optimal margin scales like √W while
still flagging 9–32%; no feasible correction rescues a stale estimate
(94% flagged even at c=18 after a 1/2→3/4 step); the heterogeneity index
is a genuine ROC tradeoff (tau=1/16: 35.8% false alarms, 96.9% step
detection); switching+correction wins on accepted rate under a step
change but loses when stationary, tiny tau collapses to the smallest
window, fast oscillation makes adaptation chase the regime it just left,
and each step of observation lag adds ~0.84 flagged windows no policy
can avoid.

## Giấy phép

MIT — xem `LICENSE`.
