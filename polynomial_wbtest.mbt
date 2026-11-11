///|
test "scaled polynomial recovers physical derivatives on irregular large axis" {
  let x = [1000000.0, 1000000.5, 1000001.5, 1000003.0, 1000004.0]
  let y = x.map(fn(v) {
    let t = v - 1000000.0
    2.0 + 3.0 * t + 0.5 * t * t
  })
  let fit = fit_polynomial(x, y, 2)
  assert_true((fit.evaluate(1000002.0) - 10.0).abs() < 1.0e-12)
  assert_true((fit.evaluate(1000002.0, derivative=1) - 5.0).abs() < 1.0e-12)
  assert_true((fit.evaluate(1000002.0, derivative=2) - 1.0).abs() < 1.0e-12)
  assert_eq(fit.evaluate(1000002.0, derivative=3), 0.0)
  let copy = fit.coefficients()
  copy[0] = 999.0
  assert_true((fit.evaluate(1000002.0) - 10.0).abs() < 1.0e-12)
}
