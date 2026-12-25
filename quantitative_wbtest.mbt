///|
test "MSC zero covariance stays rejected under reversal and JSON replay" {
  let x = [0.0, 1.0, 2.0, 3.0]
  for gap in [0.125, 1.0, 0.00000095367431640625] {
    let calibration = spectrum(x, [1.0, 1.0 + gap, 1.0 + gap, 1.0])
    let model = fit_scatter([calibration])
    let a = spectrum(x, [50000.0, 10000.0, 60000.0, 20000.0])
    let b = spectrum(x, [20000.0, 60000.0, 10000.0, 50000.0])
    let control = spectrum(x, [50000.0, 10000.0, 60001.0, 20000.0])
    let batch = scatter_batch(model, [control, a, b, calibration])
    for i in [1, 2] {
      match batch[i] {
        Rejected(index, _) => assert_eq(index, i)
        _ => fail("zero covariance is not a calibration")
      }
    }
    assert_true((model.transform(control).slope * gap - 0.5).abs() < 1.0e-9)
    let replay = pipeline_from_json(pipeline([Scatter(model)]).to_json())
    assert_true(
      try {
        ignore(replay.run(a))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "fractional endpoints remove an affine blank without losing peaks" {
  let x = regular_axis(400.0, 1200.0, 801)
  for dc in [0.0, 60000.0, -1.0e12] {
    let y = x.map(fn(t) { dc + t })
    let blank = spectrum(x, y)
    let a = integrate_band(blank, 400.2, 800.7, remove_chord=true)
    let b = integrate_band(blank, 810.2, 1040.7, remove_chord=true)
    assert_eq(a.area, 0.0)
    assert_eq(b.positive_centroid, None)
    assert_true(
      try {
        ignore(band_ratio(a, b))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
    y[100] = y[100] + 0.000244140625
    let peak = integrate_band(spectrum(x, y), 400.2, 800.7, remove_chord=true)
    assert_eq(peak.area, 0.000244140625)
    assert_eq(peak.positive_centroid, Some(500.0))
  }
}

///|
test "masked line subtraction does not feed rounding noise to SNV or area ratios" {
  let x = regular_axis(200.0, 1800.0, 401)
  let y = Array::makei(401, fn(i) { 100.0 * i.to_double() })
  let line = spectrum(x, y)
  for degree in [1, 2, 5] {
    let mask = Array::make(401, true)
    let bg = PolynomialBaseline(mask, degree)
    let r = pipeline([bg]).run(line).spectrum
    assert_eq(r.values(), Array::make(401, 0.0))
    for step in [RangeNormalize, Snv] {
      assert_true(
        try {
          ignore(pipeline([bg, step]).run(line))
          false
        } catch {
          Numerical(_) => true
          e => raise e
        },
      )
    }
    mask[200] = false
    let peak = y.copy()
    peak[200] = peak[200] + 0.000000000007275957614183426
    let fit = masked_polynomial_baseline(spectrum(x, peak), mask, degree~)
    assert_eq(fit.corrected[200], peak[200] - y[200])
  }
}

///|
test "zero degree fit uses compensated mean across severe cancellation" {
  let x = [0.0, 1.0, 2.0]
  for y in [[1.0e16, 1.0, -1.0e16], [1.0, -1.0e16, 1.0e16]] {
    assert_eq(fit_polynomial(x, y, 0).evaluate(1.0), 1.0 / 3.0)
    assert_eq(
      local_polynomial(spectrum(x, y), window=3, degree=0).values(),
      Array::make(3, 1.0 / 3.0),
    )
  }
}

///|
test "relative RMS distinguishes sparse subnormal from an all-zero reference" {
  let zero = Array::make(9, 0.0)
  let prev = zero.copy()
  prev[0] = 1.0e-323 / 2.0
  assert_true(prev[0] > 0.0)
  assert_eq(relative_rms(zero, prev), 1.0)
  assert_eq(relative_rms(prev, prev), 0.0)
  assert_eq(relative_rms(Array::make(9, 3.0), zero), 3.0)
}

///|
test "percent conversions defer underflow until the requested output unit" {
  let x = [0.0, 1.0, 2.0]
  let percent = transmittance(spectrum(x, [324.0, 325.0, 0.0]), percent=true)
  assert_eq(percent.values(), [1.0e-322, 1.0e-323, 100.0])
  let a = absorbance(percent, percent=true).values()
  assert_true((a[1] - 325.0051853474518).abs() < 1.0e-10)
  assert_eq(a[2], 0.0)
  assert_true(
    try {
      ignore(transmittance(spectrum(x, [326.0, 1.0, 2.0]), percent=true))
      false
    } catch {
      Numerical(_) => true
      e => raise e
    },
  )
}

///|
test "exact curved backgrounds cannot seed a normalized spectrum" {
  let x = regular_axis(0.0, 50.0, 51)
  let mask = Array::make(51, true)
  mask[25] = false
  for degree in [2, 3] {
    let y = x.map(fn(t) {
      60000.0 + 3.0 * t + t * t * (if degree == 2 { 1.0 } else { t })
    })
    let blank = spectrum(x, y)
    let bg = masked_polynomial_baseline(blank, mask, degree~)
    assert_eq(bg.corrected, Array::make(51, 0.0))
    y[25] = y[25] + 0.000000000014551915228366852
    let r = masked_polynomial_baseline(spectrum(x, y), mask, degree~)
    assert_eq(r.corrected[25], 0.000000000014551915228366852)
    y[25] = y[25] + 1.0
    mask[25] = true
    let noisy = masked_polynomial_baseline(spectrum(x, y), mask, degree~)
    assert_true(noisy.corrected[25] > 0.9 && noisy.corrected[25] < 1.0)
    mask[25] = false
  }
}

///|
test "masked fits validate measured values and return the fitted baseline" {
  let x = [0.0, 1.0, 2.0]
  let mask = [true, true, true]
  let peak = spectrum(x, [1.0e100, -1.0e100, 1.0e100])
  let bg = masked_polynomial_baseline(peak, mask, degree=1)
  assert_true((bg.baseline[1] / 1.0e100 - 1.0 / 3.0).abs() < 1.0e-14)
  let bg0 = masked_polynomial_baseline(
    spectrum(x, [1.0e16, 1.0, -1.0e16]),
    mask,
    degree=0,
  )
  assert_eq(bg0.baseline, Array::make(3, 1.0 / 3.0))
}

///|
test "partial bands within one segment and across a triangular peak" {
  let s = spectrum([0.0, 2.0, 4.0], [120000.0, 120006.0, 120004.0])
  let empty = integrate_band(s, 0.75, 1.75, remove_chord=true)
  assert_eq(empty.area, 0.0)
  assert_eq(empty.sampled_points, 2)
  let triangle = integrate_band(s, 0.5, 3.5, remove_chord=true)
  assert_eq(triangle.area, 4.5)
  assert_eq(triangle.positive_centroid, Some(2.0))
  assert_eq(triangle.height, 3.0)
}

///|
test "masked subtraction preserves exact peaks after changing coordinate units" {
  let ids = Array::makei(29, fn(i) { (i + i / 5).to_double() })
  let mask = Array::makei(29, fn(i) { i % 5 != 2 })
  for unit in [0.25, 3.0, 7.0, 49.0] {
    let x = ids.map(fn(t) { 10000.0 + unit * t })
    let y = ids.map(fn(t) { 500.0 - t * t * t })
    y[7] = y[7] + 0.000000000003637978807091713
    let r = masked_polynomial_baseline(spectrum(x, y), mask, degree=3)
    let expected = Array::make(29, 0.0)
    expected[7] = 0.000000000003637978807091713
    assert_eq(r.corrected, expected)
  }
}
