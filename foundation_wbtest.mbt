///|
test "spectrum owns arrays and rejects invalid axes" {
  let x = [0.0, 1.0, 2.0]
  let y = [2.0, 3.0, 4.0]
  let s = spectrum(x, y)
  x[0] = -9.0
  y[0] = 99.0
  let copied = s.values()
  copied[0] = 50.0
  assert_eq(s.axis()[0], 0.0)
  assert_eq(s.values()[0], 2.0)
  assert_true(
    try {
      ignore(spectrum([0.0, 0.0, 1.0], y))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "budgets and nonfinite input are explicit" {
  assert_true(
    try {
      validate_values([1.0 / 0.0, 1.0, 2.0], 3)
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      validate_iteration_options(iteration_options(max_iterations=201))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
}
