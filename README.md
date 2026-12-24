# weightehrhart-lab

Phòng thí nghiệm exact cho **weighted Ehrhart h\*** với trọng số là bình
phương của một dạng tuyến tính: khi nào hệ số h\* âm, và chiều 3 khác
chiều 4 ở đâu?

Lấy cảm hứng từ bài báo *Weighted Ehrhart h\* nonnegativity for squared
linear forms* của Robert Adams (arXiv:2612.38198, nộp 23/12/2026). Abstract
khẳng định: với dạng tuyến tính bình phương, h\* có trọng số không âm cho
mọi đa diện lồi nguyên 3 chiều, nhưng có phản ví dụ là một simplex 4 chiều
(khẳng định của tác giả). Lab này **chỉ đọc abstract**, không tái lập chứng
minh của tác giả; mô hình dưới đây do lab tự định nghĩa tường minh.

## Mô hình của lab

Với simplex nguyên `P` trong `R^d` và dạng tuyến tính `l`:

```
L(t) = sum_{x in tP cap Z^d} (l.x)^2
sum_{t>=0} L(t) z^t = h*(z) / (1-z)^(d+3)
```

`L(t)` là đa thức bậc `<= d+2`; `h*_k` là dạng toàn phương theo `l` với ma
trận nguyên `H_k`. Tính không âm với mọi `l` tương đương `H_k` nửa xác
định dương (PSD), kiểm tra exact bằng mọi principal minor (số nguyên).

Tính exact bằng **fundamental parallelepiped** của nón trên `P`: điểm
nguyên của nón phân rã duy nhất thành điểm parallelepiped cộng tổ hợp
nguyên không âm của các đỉnh `(v_i, 1)`; cộng trọng số toàn phương theo
các hệ số cho công thức đóng theo từng điểm parallelepiped. Điểm
parallelepiped được liệt kê qua đại diện coset từ Hermite normal form.
Chiều cao của chúng chính là h\* cổ điển của simplex. Mọi thứ đều là số
nguyên exact, chỉ dùng thư viện chuẩn Python.

## Phát hiện chính (số liệu exact, seed cố định)

- **Phản ví dụ 4 chiều tường minh**: simplex đỉnh
  `(1,10,12,9), (5,6,4,6), (1,8,11,11), (4,2,5,9), (3,9,6,12)`
  (thể tích chuẩn hoá 11, h\* cổ điển `[1,5,5,0,0]`) với `l = (-3,-3,5,-1)`
  cho h\* có trọng số `[0, 1997, 9586, -55, 2970, 0, 0]` — hệ số âm ở
  `k=3`, đúng giữa phổ; hai hệ số cuối bằng 0 vì chiều cao parallelepiped
  tối đa chỉ là 2. Kiểm chứng độc lập bằng liệt kê trực tiếp `L(t)`,
  `t=0..6`: `0, 1997, 23565, 122963, 438741, 1243844, 3014214`.
- **Census PSD ngẫu nhiên**: chiều 2 (1.351 simplex) và chiều 3
  (1.904 simplex, tọa độ `<=6`) không có simplex nào hỏng PSD, khớp
  khẳng định 3 chiều của abstract. Chiều 4 hỏng rất hiếm: 0/2.455
  (seed 23) và 1/1.971 (seed 7, simplex thể tích chuẩn hoá chỉ 6, hỏng ở
  `k=3`). Chiều 5 hỏng rõ hơn: 5/783 (tọa độ `<=4`), ở `k=4` và `k=5`.
- **Vị trí so với gốc tọa độ quyết định**: tịnh tiến phản ví dụ sao cho gốc
  thành một đỉnh thì PSD được khôi phục; census 1.960 simplex 4 chiều có
  gốc là đỉnh không hỏng cái nào. Họ Reeve `conv(0,e1,...,e_{d-1},v)`
  (140 simplex, `r` tới 60) cũng không hỏng. Giãn phản ví dụ thành `2P`
  hoặc `3P` cũng khôi phục PSD.
- **Tính thuần nhất chịu lực**: trọng số affine `(l.x + c)^2` với `c<0`
  phá tính không âm ngay ở simplex chuẩn 3 chiều
  (`c=-1`: h\* `= [1,-5,16,0,0,0]`), trong khi `c>=0` vẫn không âm ở các
  mẫu đã kiểm — đây là mặt kia của hiệu ứng tịnh tiến.
- **Simplex chuẩn có công thức đóng**: h\* `= [0, sum l_i^2, (sum l_i)^2,
  0, ...]` mọi chiều. Hộp (cube/box) kiểm bằng liệt kê trực tiếp:
  381 dạng trên ba hộp mẫu không dạng nào cho hệ số âm, kể cả hộp 4 chiều
  `[0,80,952,1592,480,16,0]` với `l=(1,1,1,1)`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test
python3 -m benchmarks.bench                # 10 bảng census, ~40 giây
```

## Giới hạn

Chỉ simplex (cộng hộp qua liệt kê trực tiếp); đa diện tổng quát cần tam
giác phân nón. Census là mẫu ngẫu nhiên seed cố định, không phải chứng
minh. Định nghĩa weighted h\* của bài báo gốc chưa được đối chiếu toàn văn
— nếu định nghĩa gốc khác chuẩn hoá, phản ví dụ ở đây thuộc về mô hình
của lab.

## English summary

Exact laboratory for weighted Ehrhart h\* with squared linear form
weights, inspired by arXiv:2612.38198 (abstract only; the model here is
defined explicitly by the lab). Weighted h\* of lattice simplices is
computed exactly via fundamental-parallelepiped points (coset
representatives from Hermite normal form), and nonnegativity for all
linear forms is tested exactly as positive semidefiniteness of integer
matrices H_k via principal minors. Findings: an explicit 4-dimensional
simplex with h\* = [0, 1997, 9586, -55, 2970, 0, 0] for l = (-3,-3,5,-1);
no PSD failures in dimension <= 3 censuses (1,351 + 1,904 simplices),
rare failures in dimension 4 (1/1,971, normalized volume 6), more in
dimension 5 (5/783); origin-as-vertex and Reeve families never fail in
the census; translating or dilating the counterexample restores PSD;
affine shifts c<0 break nonnegativity already in dimension 3.

## License

MIT
