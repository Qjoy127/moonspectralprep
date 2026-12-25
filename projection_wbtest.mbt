///|
fn expect_degenerate(input : Spectrum, steps : Array[Step]) -> Unit raise {
  let p = pipeline(steps)
  for path in [p, pipeline_from_json(p.to_json())] {
    assert_true(
      try {
        ignore(path.run(input))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "sparse mask interpolation on an exact line cannot synthesize a peak" {
  let x = [0.0, 11.0, 15.0, 22.0]
  let input = spectrum(x, x)
  let mask = [true, true, false, true]
  assert_eq(masked_polynomial_baseline(input, mask, degree=1).baseline, x)
  expect_degenerate(input, [PolynomialBaseline(mask, 1), RangeNormalize])
  for gap in 2..<50 {
    let n = 3 * gap + 1
    let axis = Array::makei(n, fn(i) { 400.0 + i.to_double() })
    let vals = Array::makei(n, fn(i) { i.to_double() })
    let m = Array::makei(n, fn(i) { i % gap == 0 })
    let s = spectrum(axis, vals)
    let step = PolynomialBaseline(m, 1)
    expect_degenerate(s, [step, RangeNormalize])
    vals[1] = vals[1] + 0.03125
    let pos = pipeline([step, RangeNormalize]).run(s.with_values(vals))
    assert_eq(pos.spectrum.values()[1], 1.0)
  }
}

///|
test "one representable level outside the mask survives at a non-knot" {
  let x = [0.0, 11.0, 22.0, 25.0, 33.0]
  let y = x.copy()
  y[3] = 25.000000000000004
  let mask = [true, true, true, false, true]
  let bg = masked_polynomial_baseline(spectrum(x, y), mask, degree=1)
  assert_eq(bg.corrected[3], y[3] - x[3])
}

///|
test "signed trapezoids retain cancellation before taking ratios" {
  let x = regular_axis(0.0, 4.0, 5)
  let unit = spectrum(x, Array::make(5, 1.0))
  let num = integrate_band(unit, 0.0, 4.0)
  for k in 0..<5 {
    let e = k.to_double() / 137438953472.0
    let y = [65536.0, 32768.0 + e, -65536.0, -32768.0, 65536.0 - 2.0 * e]
    let den = integrate_band(unit.with_values(y), 0.0, 4.0)
    assert_eq(den.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(num, den))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
  }
}

///|
test "cancellation and real tiny areas under reversal and scaling" {
  let x = regular_axis(0.0, 4.0, 5)
  let mut h = 1.0
  for _ in 0..<61 {
    let e = h / 18014398509481984.0
    for scale in [1.0, 16.0] {
      let t = e * scale
      for z in [h, h - 2.0 * t] {
        let expected = if z == h { t } else { 0.0 }
        for y in [[h, t, -h, 0.0, z], [z, 0.0, -h, t, h]] {
          assert_eq(integrate_band(spectrum(x, y), 0.0, 4.0).area, expected)
        }
      }
    }
    h = h * 2.0
  }
}

///|
test "mean is idempotent on constant spectra before unit normalization" {
  for n in 3..<66 {
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    let flags = Array::make(n, true)
    let vals = Array::make(n, 0.1)
    assert_eq(mean(vals), 0.1)
    let blank = spectrum(x, vals)
    expect_degenerate(blank, [PolynomialBaseline(flags, 0), UnitVector])
    flags[1] = false
    vals[1] = 0.6
    let flow = pipeline([PolynomialBaseline(flags, 0), UnitVector])
    assert_eq(flow.run(blank.with_values(vals)).spectrum.values()[1], 1.0)
  }
}

///|
test "irregular windows agree on a constant physical derivative" {
  let axis = [0.0, 1.0, 2.0, 4.0, 7.0, 8.0, 11.0]
  for j in 1..<33 {
    let k = j.to_double()
    let s = spectrum(axis, axis.map(fn(t) { k * t * t }))
    expect_degenerate(s, [LocalPolynomial(5, 2, 2), RangeNormalize])
    for degree in [2, 3, 4] {
      let d = local_polynomial(s, window=5, degree~, derivative=2)
      assert_eq(d.values(), Array::make(7, 2.0 * k))
    }
    let ctrl = s.with_values(axis.map(fn(t) { t * t * (k + t) }))
    let pos = pipeline([LocalPolynomial(5, 3, 2), RangeNormalize]).run(ctrl)
    for i in 0..<axis.length() {
      assert_true((pos.spectrum.values()[i] - axis[i] / 11.0).abs() < 1.0e-11)
    }
  }
}

///|
test "irregular polynomial smoothing preserves all representable input values" {
  let t = Array::makei(17, fn(i) { (i + i * i / 7 - 8).to_double() })
  for d in 1..<7 {
    let y = t.map(fn(x) {
      let mut z = 1.0
      for _ in 0..<d {
        z = z * x
      }
      z + 65536.0
    })
    let s = spectrum(t.map(fn(z) { 813.0 + 3.0 * z }), y)
    assert_eq(local_polynomial(s, window=9, degree=d).values(), y)
  }
}

///|
test "adjacent derivative windows do not invent contrast through rounding" {
  let t = Array::makei(17, fn(i) { (i + i * i / 7 - 8).to_double() })
  for k in [1.0, 3.0, 7.0, 11.0] {
    let s = spectrum(
      t.map(fn(z) { 813.0 + k * z }),
      t.map(fn(z) { 65536.0 + z * z }),
    )
    let first = LocalPolynomial(9, 2, 1)
    let last = LocalPolynomial(9, 1, 1)
    expect_degenerate(s, [first, last, RangeNormalize])
    let out = pipeline([first, last]).run(s).spectrum.values()
    assert_eq(out, Array::make(17, 2.0 / (k * k)))
    let d1 = local_polynomial(s, window=9, degree=2, derivative=1)
    let d2 = local_polynomial(d1, window=9, degree=1, derivative=1)
    assert_eq(d2.values(), out)
    let changed = d1.with_values(s.axis())
    assert_eq(
      local_polynomial(changed, window=9, degree=1, derivative=1).values(),
      Array::make(17, 1.0),
    )
    let reset = pipeline([first, Affine(0.0, 3.0), last]).run(s)
    assert_eq(reset.spectrum.values(), Array::make(17, 0.0))
  }
}

///|
test "positive weight and centroid survive subnormal segments and zero crossings" {
  for n in 3..<41 {
    let x = regular_axis(0.0, 1.0, n)
    let s = spectrum(x, Array::make(n, 1.0e-323))
    let b = integrate_band(s, 0.0, 1.0)
    assert_eq(b.positive_area, b.area)
    assert_eq(b.positive_centroid, Some(0.5))
  }
  let tri = spectrum([-1.0, 0.0, 1.0], [-1.0e-323, 1.0e-323, -1.0e-323])
  let m = integrate_band(tri, -1.0, 1.0)
  assert_eq(m.positive_area, 5.0e-324)
  assert_eq(m.positive_centroid, Some(0.0))
}

///|
test "interpolation across the origin retains small coordinates and values" {
  for h in [9007199254740992.0, 1.0e30, 1.0e95] {
    let x = [-h, h, 2.0 * h]
    let s = spectrum(x, x)
    let inner = [-1.0, 0.0, 0.25, 1.5]
    assert_eq(interpolate(s, 0.25), 0.25)
    assert_eq(resample(s, inner).values(), inner)
    assert_eq(crop(s, 0.25, 2.0 * h).values(), [0.25, h, 2.0 * h])
  }
}

///|
test "regular grids do not displace the origin by rounding the step" {
  let axis = regular_axis(-1.0e30, 1.0e30, 79)
  assert_eq(axis[39], 0.0)
  for i in 0..<39 {
    assert_eq(axis[i], -axis[78 - i])
  }
}

///|
test "zero derivative on a tiny physical axis has no intermediate overflow" {
  let x = [0.0, 1.0e-200, 2.0e-200]
  let s = spectrum(x, x)
  assert_eq(local_polynomial(s, window=3, degree=2, derivative=2).values(), [
    0.0, 0.0, 0.0,
  ])
  assert_eq(fit_polynomial(x, x, 2).evaluate(0.0, derivative=2), 0.0)
}

///|
test "nested cancellations survive batch and constant fits in either order" {
  let x = [0.0, 1.0, 2.0, 3.0, 4.0]
  for
    y in [
      [1.0e100, 1.0e60, 1.0, -1.0e60, -1.0e100],
      [-1.0e100, -1.0e60, 1.0, 1.0e60, 1.0e100],
    ] {
    assert_eq(stable_sum(y), 1.0)
    assert_eq(mean(y), 0.2)
    assert_eq(fit_polynomial(x, y, 0).evaluate(0.0), 0.2)
    let batch = y.map(v => spectrum(x, Array::make(5, v)))
    assert_eq(
      summarize_batch(batch).mean_spectrum.values(),
      Array::make(5, 0.2),
    )
  }
}

///|
test "subnormal midpoint ties and deviation use unrounded intermediates" {
  let t = 5.0e-324
  assert_eq(quantile([t, 2.0 * t], 0.5), 2.0 * t)
  assert_eq(quantile([-2.0 * t, -t], 0.5), -2.0 * t)
  assert_eq(sample_deviation([0.0, 0.0, 0.0, 0.0, t]), 0.0)
}

///|
test "frozen regression remains affine at the smallest intensity unit" {
  let t = 5.0e-324
  for k in 1..<9 {
    let r = spectrum([0.0, 1.0, 2.0], [0.0, t, k.to_double() * t])
    let m = scatter_model_from_json(scatter_reference(r).to_json())
    let sample = affine_intensity(r, 2.0, t)
    let fit = m.transform(sample)
    assert_eq(fit.slope, 2.0)
    assert_eq(fit.intercept, t)
    assert_eq(fit.residual_rms, 0.0)
    assert_eq(fit.spectrum.values(), r.values())
    assert_eq(pipeline([Scatter(m)]).run(sample).spectrum.values(), r.values())
  }
}

///|
test "spacing tolerance compares against the unrounded average interval" {
  let t = 5.0e-324
  let s = spectrum([0.0, t, 2.0 * t, 4.0 * t], [1.0, 2.0, 3.0, 4.0])
  assert_true(is_uniform_axis(s, tolerance=0.5))
  assert_false(is_uniform_axis(s, tolerance=0.49999999999999994))
  assert_false(
    is_uniform_axis(
      spectrum([-1.0e20, 1.0, 1.0e20], [0.0, 0.0, 0.0]),
      tolerance=0.0,
    ),
  )
}

///|
test "curvature and objective do not change when reading the detector backwards" {
  for y in [[1.0, 5.0e15, 1.0e16], [1.0e16, 5.0e15, 1.0]] {
    assert_eq(quality(spectrum([0.0, 1.0, 2.0], y)).curvature_rms, 1.0)
    assert_eq(whittaker_objective(y, y, [1.0, 1.0, 1.0], 1.0), 1.0)
  }
}

///|
test "penalty residuals preserve half-unit departures from a strong trend" {
  for y in [[1.0, 5.0e15, 1.0e16], [1.0e16, 5.0e15, 1.0]] {
    let s = spectrum([0.0, 1.0, 2.0], y)
    let options = iteration_options(lambda=1.0, max_iterations=1)
    // For D=[1,-2,1], (I + D'D)^-1 D'D y = D' / 7.
    for fit in [asls(s, options~), arpls(s, options~)] {
      assert_true(
        relative_rms(fit.corrected, [1.0 / 7.0, -2.0 / 7.0, 1.0 / 7.0]) <
        1.0e-14,
      )
    }
  }
}

///|
test "small penalties retain residuals below a fitted sample ulp" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 1.0, 0.0])
  for l in [1.0e-24, 1.0e-16, 1.0e-10] {
    let options = iteration_options(lambda=l, max_iterations=1)
    let r = asls(s, options~).corrected
    let d = l / (1.0 + 6.0 * l)
    assert_true(relative_rms(r, [-2.0 * d, 4.0 * d, -2.0 * d]) < 1.0e-13)
  }
}

///|
test "public polynomial coefficients and derivative keep second differences" {
  for y in [[1.0, 5.0e15, 1.0e16], [1.0e16, 5.0e15, 1.0]] {
    let fit = fit_polynomial([0.0, 1.0, 2.0], y, 2)
    assert_eq(fit.evaluate(1.0, derivative=2), 1.0)
    assert_eq(fit.coefficients()[2], 0.5)
    for i in 0..<3 {
      assert_eq(fit.evaluate(i.to_double()), y[i])
    }
  }
}

///|
test "saturated local interpolation preserves arbitrary knots including zeros" {
  let x = [0.0, 1.0, 2.0, 3.0, 4.0]
  let y = [1.0, 0.0, 5.0, -9.0, 0.0]
  let s = spectrum(x, y)
  assert_eq(local_polynomial(s, window=3, degree=2).values(), y)
  assert_eq(local_polynomial(s, window=3, degree=2, derivative=2).values(), [
    6.0, 6.0, -19.0, 23.0, 23.0,
  ])
}

///|
test "a tiny calibration span cannot overflow a constant evaluation" {
  let x = [0.0, 1.0e-310, 2.0e-310]
  for d in 0..<=2 {
    assert_eq(fit_polynomial(x, [1.0, 1.0, 1.0], d).evaluate(1.0), 1.0)
  }
  let s = spectrum([..x, 1.0], [1.0, 1.0, 1.0, 4.0])
  assert_eq(
    masked_polynomial_baseline(s, [true, true, true, false], degree=2).corrected,
    [0.0, 0.0, 0.0, 3.0],
  )
}

///|
test "MAD keeps the half-unit median until the deviations are sorted" {
  let t = 5.0e-324
  assert_eq(
    median_absolute_deviation([
      -2.0 * t,
      14.0 * t,
      -t,
      10.0 * t,
      -10.0 * t,
      -4.0 * t,
    ]),
    6.0 * t,
  )
  let y = [8.0 * t, 9.0 * t, -21.0 * t, -25.0 * t, -3.0 * t]
  assert_eq(
    quality(spectrum([0.0, 1.0, 2.0, 3.0, 4.0], y)).first_difference_mad,
    13.0 * t,
  )
}

///|
test "irregular overdetermined regression preserves small coefficients" {
  let x = [-3.25, -2.25, -2.0, -1.0, 0.0]
  let t = 5.0e-324
  let y = [16.0 * t, 20.0 * t, -7.0 * t, -8.0 * t, 17.0 * t]
  // Normal equations in units of t give [99506,147116,50128]/7393.
  let f = fit_polynomial(x, y, 2)
  assert_eq(f.evaluate(0.0), 13.0 * t)
  assert_eq(f.evaluate(0.0, derivative=1), 20.0 * t)
  let d = local_polynomial(spectrum(x, y), window=5, degree=2, derivative=1)
  assert_eq(d.values(), [-24.0 * t, -11.0 * t, -7.0 * t, 6.0 * t, 20.0 * t])
}

///|
test "even data cannot seed a normalized first derivative on a symmetric window" {
  let x = regular_axis(-5.0, 5.0, 11)
  let y = [1.0, 12.0, 4.0, 15.0, 7.0, 10.0, 7.0, 15.0, 4.0, 12.0, 1.0]
  for degree in [1, 2, 3, 4, 5, 6, 7, 8] {
    let fit = fit_polynomial(x, y, degree)
    assert_eq(fit.evaluate(0.0, derivative=1), 0.0)
  }
  let flow = pipeline([LocalPolynomial(11, 1, 1), UnitVector])
  assert_true(
    try {
      ignore(flow.run(spectrum(x, y)))
      false
    } catch {
      Numerical(_) => true
      err => raise err
    },
  )
  y[10] = y[10] + 0.0000000000000002220446049250313
  assert_true(fit_polynomial(x, y, 1).evaluate(0.0, derivative=1) > 0.0)
}

///|
test "affine calibration preserves the low product bits against its offset" {
  let s = spectrum([0.0, 1.0, 2.0], [134217727.0, 134217728.0, 134217729.0])
  let c = affine_intensity(s, 134217727.0, -18014398509481984.0)
  assert_eq(c.values(), [-268435455.0, -134217728.0, -1.0])
}

///|
test "quality does not round away a real change in the first difference" {
  for y in [[1.0, 1.0e16, 2.0e16], [2.0e16, 1.0e16, 1.0]] {
    let q = quality(spectrum([0.0, 1.0, 2.0], y))
    assert_eq(q.first_difference_mad, 0.5)
    assert_eq(q.curvature_rms, 1.0)
  }
}

///|
test "count clipping preserves dynamic range across the transform" {
  let u = 5.0e-324
  let x = regular_axis(0.0, 4.0, 5)
  for v in [0.0, u, 3.0 * u] {
    let s = spectrum(x, [1.0, v, 5.0 * u, v, 1.0])
    let r = snip(s, half_window=1, count_transform=true)
    assert_eq(r.baseline[2], v)
    assert_eq(r.corrected[2], 5.0 * u - v)
  }
}

///|
test "percent absorbance resolves one step below full transmission" {
  let t = 99.99999999999999
  let s = spectrum([0.0, 1.0, 2.0], [100.0, t, 100.0])
  let a = absorbance(s, percent=true)
  let expected = (100.0 - t) / (100.0 * @math.ln(10.0))
  assert_true((a.values()[1] / expected - 1.0).abs() < 1.0e-14)
  assert_eq(transmittance(a, percent=true).values(), s.values())
}

///|
test "pipeline and config loaders reject intrinsically unusable steps" {
  for
    step in [
      PolynomialBaseline([true, false, false], 0),
      PolynomialBaseline([true, false, true], 2),
      Crop(-1.0e101, 1.0),
    ] {
    assert_true(
      try {
        ignore(pipeline([step]))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
    let config = Json::object({
      "schema": Json::number(1.0),
      "maximum_work": Json::number(10000.0),
      "require_convergence": Json::boolean(true),
      "steps": Json::array([step_json(step)]),
    })
    assert_true(
      try {
        ignore(pipeline_from_json(config))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
  }
  let valid = pipeline([PolynomialBaseline([true, false, true], 1)])
  let input = spectrum([0.0, 1.0, 2.0], [0.0, 1.0, 0.0])
  assert_eq(valid.run(input).spectrum.values(), input.values())
}

///|
test "equal count neighbors define an exact clipping floor even a step apart" {
  for v in [1.0, 16.0, 1024.0, 1048576.0] {
    let y = v * 1.0000000000000002
    let s = spectrum([0.0, 1.0, 2.0], [v, y, v])
    let r = snip(s, half_window=1, count_transform=true)
    assert_eq(r.baseline[1], v)
    assert_eq(r.corrected[1], y - v)
  }
}
