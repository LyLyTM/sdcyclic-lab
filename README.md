# sdcyclic-lab

Phòng thí nghiệm exact cho **mã cyclic tự đối ngẫu nhị phân**: mã cyclic
độ dài `N` sinh bởi đa thức `g | x^N - 1` trên `F2`, tự đối ngẫu khi
`deg g = N/2` và `g` bằng đa thức nghịch đảo (reciprocal) của đa thức
kiểm tra `h = (x^N - 1)/g`.

Nguồn cảm hứng: Guodong Tang, *Binary Self-Dual Cyclic Codes Beyond the
Square-Root Bound with Various Lengths*, arXiv:2612.40443 (nộp
24/12/2026). Lab chỉ đọc **abstract** của bài báo: bốn họ vô hạn mã cyclic
tự đối ngẫu ngoài dạng độ dài `2(2^m - 1)` (hai họ độ dài hai lần số lẻ,
hai họ bốn lần số lẻ), khoảng cách tối thiểu `d` chính xác từng họ, và
điều kiện để `d > ceil(sqrt(N))`. Lab **không** tái lập bốn họ hay chứng
minh của tác giả; thay vào đó lab census **toàn bộ** mã cyclic tự đối
ngẫu nhị phân ở mọi độ dài chẵn `N <= 62` (cộng một số độ dài chọn lọc
tới 114), tính `d` exact cho từng mã, và đối chiếu với ngưỡng
`ceil(sqrt(N))`.

Toàn bộ tính toán là số nguyên/bitmask exact, chỉ thư viện chuẩn Python.

## Cách đếm và cách tính khoảng cách

Trên `F2`, `x^N - 1 = (x^{odd} - 1)^{2^a}` với `N = 2^a * odd`, nên mọi
nhân tử bất khả quy có cùng bội `2^a`. Tự đối ngẫu ép số mũ của nhân tử
tự nghịch đảo bằng đúng một nửa bội, và số mũ của cặp nghịch đảo
`{f, f*}` là `(e, 2^a - e)`. Do đó số mã là `(2^a + 1)^{số cặp nghịch
đảo}` — công thức này khớp census liệt kê mọi ước của `x^N - 1` tại cả
31 độ dài `N <= 62`, và cho số đếm ở độ dài lớn hơn (N=124: 125 mã,
N=126: 243 mã) mà không cần liệt kê ước.

Khoảng cách tối thiểu tính exact bằng meet-in-the-middle trên syndrome:
syndrome của `e` là `e(x)h(x) mod (x^N - 1)`, syndrome đơn vị là các phép
quay vòng của `h`. Mọi trọng lượng của mã tự đối ngẫu đều chẵn; với
`t = 1, 2, ...` ta tìm hai tập con cỡ `t`, một ở mỗi nửa tọa độ, có
syndrome bằng nhau — hợp của chúng là từ mã trọng lượng `2t`. Ngược lại,
mọi từ mã trọng lượng `2t` đều quay vòng được để đúng `t` điểm của giá
đỡ nằm ở nửa đầu (số điểm trong cửa sổ trượt thay đổi tối đa 1 mỗi bước
quay và nhận cả giá trị `<= t` lẫn `>= t`), và phép quay giữ nguyên mã
cyclic. Vậy `t` đầu tiên có va chạm cho `d = 2t` chính xác. Test đối
chiếu khoảng cách MITM với weight enumerator liệt kê Gray-code toàn bộ
từ mã tại mọi `N <= 42`: khớp tuyệt đối.

## Phát hiện chính

- **Vượt ngưỡng căn bậc hai lần đầu ở N=42 và N=46 — ngoài dạng
  `2(2^m-1)`.** Census đầy đủ `N <= 62`: chỉ ba độ dài có mã với
  `d > ceil(sqrt(N))`, là `N=42` (`d=8 > 7`, `d^2/N = 32/21`), `N=46`
  (`d=8 > 7`, `32/23`) và `N=62` (`d=10 > 8`, `50/31`, độ dài dạng
  `2(2^5-1)`). Thêm các độ dài chọn lọc tới 114 chỉ có thêm `N=94`
  (`d=12 > 10`, `72/47`). Cả bốn độ dài vượt ngưỡng đều có dạng hai lần
  số lẻ; không độ dài dạng bốn lần số lẻ nào trong census/vùng chọn lọc
  vượt ngưỡng (tốt nhất: N=84, 90, 92 đều `d=8 < 10`), dù abstract cho
  biết hai họ bốn lần số lẻ của tác giả cuối cùng vượt ngưỡng khi tham
  số phụ cố định và độ dài lớn.
- **Phần lớn độ dài chỉ có một mã, và mã đó có d=2.** Tại `N = 2*odd`,
  mã duy nhất khi và chỉ khi `-1` là lũy thừa của 2 modulo `odd`
  (kiểm chứng mọi `odd < 128`; các phần lẻ duy nhất gồm 1, 3, 5, 9, 11,
  13, 17, 19, 25, 27, 29, ...). Mã tầm thường `g = 1 + x^{N/2}` luôn tồn
  tại, và census cho thấy nó là mã `d=2` **duy nhất** tại mọi `N <= 62`
  và mọi độ dài chọn lọc tới 114: mọi mã còn lại có `d >= 4`. Các mã còn
  lại ghép cặp nghịch đảo `g <-> g* = h` với cùng khoảng cách; điểm cố
  định duy nhất của phép ghép cặp là chính mã tầm thường.
- **Không mã nào doubly even.** Mọi đa thức sinh trong census đều có
  `wt(g) ≡ 2 (mod 4)` — kiểm chứng cả 87 mã tại `N <= 62` và 488 mã tại
  `64 <= N < 128` — nên `g` tự nó là từ mã trọng lượng `2 mod 4` và mọi
  mã cyclic tự đối ngẫu trong vùng đều singly even (Type I), kể cả tại
  `N` chia hết cho 8 nơi mã tự đối ngẫu doubly even phi cyclic tồn tại.
  Ngược lại, mọi mã trong census đều chứa từ toàn 1.
- **Phân phối khoảng cách rất rời rạc.** N=62 có 27 mã với `d` là
  `{2:1, 6:6, 8:8, 10:12}`; N=42 có 9 mã `{2:1, 4:4, 6:2, 8:2}`; N=94
  chỉ 3 mã `{2:1, 12:2}` — hai mã tốt nhảy thẳng lên `d=12`, không có mã
  trung gian. N=110 có `d=10` nhưng vẫn dưới `ceil(sqrt(110)) = 11`
  (`d^2/N = 10/11`): gần ngưỡng không có nghĩa là vượt ngưỡng.
- **Tự đối ngẫu không phải thứ mua khoảng cách.** Bỏ điều kiện tự đối
  ngẫu, các mã cyclic `[42,21]` phi tự đối ngẫu cũng đạt `d=8` (6 trong
  24 mã; tại N=30, mã phi tự đối ngẫu đạt `d=6` như mã tự đối ngẫu).
  Ngược lại tại N=14, 28, 46, ràng buộc bậc một mình đã ép mọi mã cyclic
  nửa bậc phải tự đối ngẫu — không tồn tại mã phi tự đối ngẫu để so.
- **Bỏ tính cyclic thì khoảng cách nhảy vọt.** Mã BCH nguyên thủy mở
  rộng `[32,16,8]` (dựng từ đa thức tối tiểu của `alpha^1, alpha^3,
  alpha^5` trên GF(32), cộng bit parity) là tự đối ngẫu, doubly even,
  enumerator `{0:1, 8:620, 12:13888, 16:36518, 20:13888, 24:620, 32:1}`
  — trong khi mã cyclic tự đối ngẫu duy nhất độ dài 32 có `d=2`. Tính
  cyclic là ràng buộc chịu lực, không phải tính tự đối ngẫu.

## Chạy thử

```bash
python3 -m unittest discover -s tests   # 18 test
python3 -m benchmarks.bench             # 10 bảng, ~41 giây
```

Benchmark in census đầy đủ `N <= 62`, đối chiếu công thức đếm, tiêu
chuẩn duy nhất `-1 ∈ <2> mod odd`, các độ dài chọn lọc tới 114, kiểm tra
Type I/toàn 1, đa thức sinh tốt nhất tại N=42/46/62/94, hai ablation
(bỏ tự đối ngẫu, bỏ cyclic), weight enumerator tại N=14/30/42, và bảng
độ dài vượt ngưỡng căn bậc hai.

## Giới hạn

Chỉ đọc abstract của arXiv:2612.40443: công thức độ dài/`d` của bốn họ
vô hạn, điều kiện vượt ngưỡng theo tham số phụ, và chứng minh của tác
giả cần toàn văn để tái lập — lab không khẳng định gì về chúng ngoài
việc census hữu hạn ở trên nhất quán với bức tranh abstract mô tả (độ
dài hai lần số lẻ vượt ngưỡng trước, ngoài dạng `2(2^m-1)`). Census
khoảng cách đầy đủ tới N=62; N=124/126 chỉ đếm số mã bằng công thức,
chưa tính `d` (meet-in-the-middle tại N=126 cần tập con cỡ 6 của 63 tọa
độ, ngoài ngân sách của lab).

## English summary

Exact census of binary self-dual cyclic codes: all lengths `N <= 62`
plus selected lengths to 114, with exact minimum distances by a
syndrome meet-in-the-middle that uses cyclic rotation to balance the
support. The count is `(2^a+1)^{#reciprocal pairs}`; uniqueness at
`N = 2*odd` holds iff `-1` is a power of 2 mod `odd`. Only N=42, 46, 62
(and 94 among selected lengths) beat `ceil(sqrt(N))`, all twice an odd
integer; every generator has weight `2 mod 4`, so no code in range is
doubly even. Inspired by arXiv:2612.40443 (abstract only; the four
infinite families are not reproduced).

## Giấy phép

MIT — xem `LICENSE`.
