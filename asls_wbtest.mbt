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

///|
// Integrate a prescribed fourth difference four times. Its zero total and
// first moment close the free ends, so D2' D2 z equals the chosen vector.
test "AsLS settles weights on the same residual that the caller receives" {
  let n = 2081
  let x = regular_axis(400.0, 2480.0, n)
  let r = Array::makei(n, fn(i) {
    if i < 420 || i >= 1661 {
      1.0
    } else if i < 840 || i >= 1241 {
      -1.0
    } else {
      0.0
    }
  })
  let c = r.copy()
  for _pass in 0..<4 {
    for i in 1..<n {
      c[i] += c[i - 1]
    }
  }
  let z = Array::makei(n, fn(i) { if i < 2 { 0.0 } else { c[i - 2] } })
  let check = Array::make(n, 0.0)
  for i in 0..<(n - 2) {
    let d = z[i] - 2.0 * z[i + 1] + z[i + 2]
    check[i] += d
    check[i + 1] -= 2.0 * d
    check[i + 2] += d
  }
  assert_eq(check, r)
  let lambda = 1000000.0
  let s = spectrum(
    x,
    Array::makei(n, fn(i) { (z[i] + lambda * r[i]) / 4194304.0 }),
  )
  let options = iteration_options(lambda~, max_iterations=1, tolerance=0.65)
  let a = asls(s, asymmetry=0.99, options~)
  assert_eq(a.corrected, r.map(fn(v) { lambda * v / 4194304.0 }))
  let expected = ((840.0 * 0.01 * 0.01 + 1241.0 * 0.99 * 0.99) / 2081.0).sqrt()
  assert_true((a.relative_change - expected).abs() < 1.0e-13)
  assert_false(a.converged)
  let flow = pipeline([Asls(0.99, options)])
  for p in [flow, pipeline_from_json(flow.to_json())] {
    assert_true(
      try {
        ignore(p.run(s))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
  }
  let b = asls(s, options=iteration_options(lambda~, max_iterations=2))
  for i in 0..<n {
    assert_eq(b.weights[i], if r[i] > 0.0 { 0.01 } else { 0.99 })
  }
}

///|
// The last fit has W = lambda I. On [9, 12] its exact residual is
// [4, 3, 2, 1] / 3, which is linear but not a binary64 progression.
test "long AsLS preserves rational residuals through derivatives and band ratios" {
  let x = regular_axis(0.0, 519.0, 520)
  let motif = [
    101.0, 101.0, 102.0, 76.0, 180.0, 46.0, 117.0, 102.0, 96.0, 101.0,
  ]
  let y = Array::makei(520, fn(i) { motif[i % 10] })
  let step = Asls(0.5, iteration_options(lambda=0.5))
  let p = pipeline([step])
  expect_degenerate(spectrum(x, y), [
    step,
    Crop(9.0, 12.0),
    LocalPolynomial(3, 2, 2),
    RangeNormalize,
  ])
  let scaled = spectrum(x, y.map(fn(v) { v * 65536.0 }))
  for path in [p, pipeline_from_json(p.to_json())] {
    let fit = path.run(scaled).spectrum
    let a = integrate_band(fit, 9.0, 12.0, remove_chord=true)
    let b = integrate_band(fit, 20.0, 22.0, remove_chord=true)
    assert_eq(a.area, 0.0)
    assert_eq(b.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(a, b))
        false
      } catch {
        Numerical(_) => true
        err => raise err
      },
    )
  }
  y[10] = 101.00000000000001
  let perturbed = p.run(spectrum(x, y)).spectrum
  assert_true(
    integrate_band(perturbed, 9.0, 12.0, remove_chord=true).area > 0.0,
  )
}
