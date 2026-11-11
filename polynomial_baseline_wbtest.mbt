///|
test "selected backgrounds exclude an interfering broad peak" {
  let x = Array::makei(11, fn(i) { i.to_double() })
  let y = x.map(fn(v) {
    1.0 + 2.0 * v + (if v >= 4.0 && v <= 6.0 { 20.0 } else { 0.0 })
  })
  let s = spectrum(x, y)
  let mask = interval_mask(s, [(0.0, 3.0), (7.0, 10.0)])
  let result = masked_polynomial_baseline(s, mask, degree=1)
  assert_true((result.corrected[5] - 20.0).abs() < 1.0e-12)
  assert_true(result.corrected[0].abs() < 1.0e-12)
  assert_eq(result.weights[5], 0.0)
}
