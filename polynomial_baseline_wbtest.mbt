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

///|
test "masked baseline rounds fitted values and residuals separately" {
  let x = [0.0, 1.0, 2.0]
  let mask = [true, false, true]
  for sign in [1.0, -1.0] {
    let a = sign * 10000000000000002.0
    let b = sign * 10000000000000004.0
    let s = spectrum(x, [a, b, b])
    let line = masked_polynomial_baseline(s, mask, degree=1)
    assert_eq(line.baseline, [a, b, b])
    assert_eq(line.corrected, [0.0, sign, 0.0])
    assert_eq(masked_polynomial_baseline(s, mask, degree=0).corrected, [
      -sign,
      sign,
      sign,
    ])
    let all = masked_polynomial_baseline(s, [true, true, true], degree=1)
    assert_eq(all.corrected, [-sign / 3.0, 2.0 * sign / 3.0, -sign / 3.0])
  }
  let p = pipeline([PolynomialBaseline(mask, 1), RangeNormalize])
  let s = spectrum(x, [
    1.0000000000000002, 1.0000000000000004, 1.0000000000000004,
  ])
  assert_eq(pipeline_from_json(p.to_json()).run(s).spectrum.values(), [
    0.0, 1.0, 0.0,
  ])
}

///|
test "quadratic background keeps the off-grid residual of a noisy fit" {
  let x = [0.0, 1.0, 2.0, 2.5, 3.0, 4.0]
  let a = 1.0e16
  let b = a + 2.0
  let s = spectrum(x, [a, a, b, b, a, a])
  // On the five integer knots, p(x) - a = (34 - 10*(x-2)^2)/35.
  let fit = masked_polynomial_baseline(s, [true, true, true, false, true, true])
  assert_eq(fit.corrected, [
    6.0 / 35.0,
    -24.0 / 35.0,
    36.0 / 35.0,
    1.1,
    -24.0 / 35.0,
    6.0 / 35.0,
  ])
}
