///|
test "pipeline owns configuration and records reproducible step trace" {
  let x = [0.0, 1.0, 2.0, 3.0, 4.0]
  let s = spectrum(x, [1.0, 2.0, 4.0, 2.0, 1.0])
  let target = [0.0, 2.0, 4.0]
  let flow = pipeline([Resample(target), Snv])
  target[1] = 3.0
  let a = flow.run(s)
  let b = flow.run(s)
  assert_eq(a.spectrum.axis()[1], 2.0)
  assert_eq(a.trace.length(), 2)
  assert_eq(a.trace[0].name, "resample")
  assert_eq(a.trace[0].input_samples, 5)
  assert_eq(a.trace[0].output_samples, 3)
  assert_eq(relative_rms(a.spectrum.values(), b.spectrum.values()), 0.0)
  assert_eq(s.values()[2], 4.0)
  assert_true(
    try {
      ignore(pipeline([Snv], maximum_work=1.0).run(s))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
  let limited = pipeline([Asls(0.01, iteration_options(max_iterations=1))])
  assert_true(
    try {
      ignore(limited.run(s))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
}
