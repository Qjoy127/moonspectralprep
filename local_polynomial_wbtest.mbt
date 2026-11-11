///|
test "physical derivatives and complete edge windows reproduce a quadratic" {
  let x = [0.0, 0.3, 0.9, 1.7, 3.0, 4.5, 6.0]
  let y = x.map(fn(v) { 2.0 + 3.0 * v + v * v })
  let s = spectrum(x, y)
  let smoothed = local_polynomial(s, window=5)
  let derivative = local_polynomial(s, window=5, derivative=1)
  for i in 0..<x.length() {
    assert_true((smoothed.values()[i] - y[i]).abs() < 1.0e-12)
    assert_true((derivative.values()[i] - (3.0 + 2.0 * x[i])).abs() < 1.0e-12)
  }
  let spike = spectrum(x, [1.0, 1.0, 9.0, 1.0, 1.0, 1.0, 1.0])
  assert_eq(median_filter(spike, window=3).values()[2], 1.0)
}
