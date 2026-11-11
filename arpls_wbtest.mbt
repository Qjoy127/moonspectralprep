///|
test "arpls handles affine signal and bounded iterations" {
  let x = Array::makei(31, fn(i) { i.to_double() })
  let affine = x.map(fn(v) { 2.0 + 0.3 * v })
  let exact = arpls(
    spectrum(x, affine),
    options=iteration_options(lambda=100.0),
  )
  assert_true(exact.converged)
  assert_true(root_mean_square(exact.corrected) < 1.0e-9)
  let y = Array::makei(31, fn(i) {
    let t = i.to_double() - 15.0
    3.0 +
    0.05 * i.to_double() +
    8.0 * @math.exp(-t * t / 4.0) +
    0.03 * @math.sin(i.to_double())
  })
  let result = arpls(
    spectrum(x, y),
    options=iteration_options(lambda=100.0, max_iterations=100),
  )
  assert_true(result.corrected[15] > 7.0)
  assert_true(result.iterations <= 100)
  for w in result.weights {
    assert_true(w >= 1.0e-8 && w <= 1.0)
  }
  assert_true(
    relative_rms(whittaker(y, result.weights, 100.0), result.baseline) < 1.0e-14,
  )
}
