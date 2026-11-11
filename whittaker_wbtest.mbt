///|
test "penalty preserves affine signals including n three boundary" {
  for n in [3, 4, 17] {
    let y = Array::makei(n, fn(i) { 3.0 + i.to_double() * 2.0 })
    let z = whittaker(y, Array::make(n, 1.0), 100.0)
    assert_true(relative_rms(z, y) < 1.0e-12)
  }
}

///|
test "solver minimizes weighted objective and normal equation residual" {
  let y = [1.0, 2.0, 8.0, 2.0, 1.0]
  let w = [1.0, 0.1, 0.3, 0.7, 1.0]
  let z = whittaker(y, w, 4.0)
  let gradient = Array::makei(5, fn(i) { w[i] * (z[i] - y[i]) })
  for i in 0..<3 {
    let d = 4.0 * (z[i] - 2.0 * z[i + 1] + z[i + 2])
    gradient[i] = gradient[i] + d
    gradient[i + 1] = gradient[i + 1] - 2.0 * d
    gradient[i + 2] = gradient[i + 2] + d
  }
  assert_true(root_mean_square(gradient) < 1.0e-12)
  assert_true(
    whittaker_objective(y, z, w, 4.0) < whittaker_objective(y, y, w, 4.0),
  )
  assert_true(
    try {
      ignore(whittaker(y, [1.0, 1.0, 0.0, 1.0, 1.0], 1.0))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}
