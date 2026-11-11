///|
test "asls separates positive peak from affine background" {
  let x = Array::makei(41, fn(i) { i.to_double() })
  let y = Array::makei(41, fn(i) {
    2.0 + 0.1 * i.to_double() + (if i == 20 { 10.0 } else { 0.0 })
  })
  let s = spectrum(x, y)
  let result = asls(s, options=iteration_options(lambda=10000.0))
  assert_true(result.converged)
  assert_true((result.corrected[20] - 10.0).abs() < 0.02)
  let refit = whittaker(y, result.weights, 10000.0)
  assert_true(relative_rms(refit, result.baseline) < 1.0e-14)
  assert_true(
    (s.subtract_baseline(result.baseline).values()[20] - result.corrected[20]).abs() <
    1.0e-12,
  )
  let limited = asls(s, options=iteration_options(max_iterations=1))
  assert_eq(limited.iterations, 1)
  assert_false(limited.converged)
}
