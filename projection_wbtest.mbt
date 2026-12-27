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
      Crop(1.0, 1.0000000000000002),
      Crop(-1.0000000000000002, -1.0),
      Crop(-5.0e-324, 0.0),
      Crop(-0.0, 5.0e-324),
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

///|
test "crop accepts exactly one possible interior coordinate" {
  let t = 5.0e-324
  for
    x in [
      [-t, 0.0, t],
      [0.0, t, 2.0 * t],
      [-2.0 * t, -t, -0.0],
      [1.0, 1.0000000000000002, 1.0000000000000004],
    ] {
    let input = spectrum(x, [3.0, 2.0, 1.0])
    let p = pipeline([Crop(x[0], x[2])])
    assert_eq(pipeline_from_json(p.to_json()).run(input).spectrum.axis(), x)
  }
}

///|
test "constant projections of non-polynomial data stay flat across shifted windows" {
  let x = regular_axis(0.0, 8.0, 9)
  let y = [0.0, 10.0, 0.0, 0.0, 10.0, 0.0, 0.0, 10.0, 0.0]
  let s = spectrum(x, y)
  let smooth = LocalPolynomial(3, 1, 0)
  assert_eq(
    local_polynomial(s, window=3, degree=1).values(),
    Array::make(9, 10.0 / 3.0),
  )
  expect_degenerate(s, [smooth, RangeNormalize])
  // A real single-step change is not a numerical tolerance to be discarded.
  y[4] = 10.000000000000002
  let peak = pipeline([smooth, RangeNormalize]).run(s.with_values(y))
  assert_eq(peak.spectrum.values(), [
    0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0,
  ])
}

///|
test "an alternating offset does not perturb the linear slope" {
  for w in [3, 7, 17, 51, 101] {
    let n = w + 4
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    let y = Array::makei(n, fn(i) {
      x[i] + (if i % 2 == 1 { 10.0 } else { 0.0 })
    })
    let s = spectrum(x, y)
    assert_eq(
      local_polynomial(s, window=w, degree=1, derivative=1).values(),
      Array::make(n, 1.0),
    )
    expect_degenerate(s, [LocalPolynomial(w, 1, 1), RangeNormalize])
  }
}

///|
test "a peak outside a flat subinterval cannot change its local projections" {
  let x = regular_axis(0.0, 9.0, 10)
  let s = spectrum(x, [0.0, 10.0, 0.0, 0.0, 10.0, 0.0, 0.0, 10.0, 0.0, 20.0])
  let smooth = LocalPolynomial(3, 1, 0)
  expect_degenerate(s, [smooth, Crop(0.0, 7.0), RangeNormalize])
  let peak = pipeline([smooth, RangeNormalize]).run(s)
  assert_eq(peak.spectrum.values()[9], 1.0)
}

///|
test "noisy full-window projections survive differentiation and replay" {
  let x = regular_axis(0.0, 4.0, 5)
  let s = spectrum(x, [1.0, 20.0, 0.0, 40.0, 40.0])
  for d in [1, 2] {
    let first = LocalPolynomial(5, d, d - 1)
    let last = LocalPolynomial(3, 1, 1)
    let expected = if d == 1 { 9.8 } else { 22.0 / 7.0 }
    let fitted = pipeline([first]).run(s).spectrum
    for
      q in [
        fitted,
        crop(fitted, 1.0, 4.0),
        resample(fitted, [0.0, 1.0, 3.0, 4.0]),
        affine_intensity(fitted, 1.0, 0.0),
      ] {
      let diff = local_polynomial(q, window=3, degree=1, derivative=1)
      assert_eq(diff.values(), Array::make(q.length(), expected))
    }
    let flow = pipeline([first, last, RangeNormalize])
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
    let y = fitted.values()
    y[2] = (y[2].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    ignore(pipeline([last, RangeNormalize]).run(fitted.with_values(y)))
  }
}

///|
test "ordinary least squares rounds only after evaluating near a cancellation" {
  let x = regular_axis(0.0, 4.0, 5)
  let y = [1.0, 2.0e16, 0.0, 4.0e16, 4.0e16]
  let model = fit_polynomial(x, y, 1)
  assert_eq(model.evaluate(0.0), 0.6)
  assert_eq(model.evaluate(0.0, derivative=1), 1.0e16)
}

///|
test "a fitted line stays linear across axis and intensity transformations" {
  let x = regular_axis(0.0, 4.0, 5)
  let s = spectrum(x, [1.0, 20.0, 0.0, 40.0, 40.0])
  let first = LocalPolynomial(5, 1, 0)
  let last = LocalPolynomial(3, 1, 1)
  let grid = regular_axis(0.0, 4.0, 9)
  let frozen = scatter_reference(spectrum(x, x))
  for
    step in [
      Affine(2.0, 0.0),
      Affine(-0.5, 3.0),
      Crop(0.5, 3.5),
      Resample(grid),
      Snv,
      UnitVector,
      RangeNormalize,
      Scatter(frozen),
    ] {
    let diff = pipeline([first, step, last]).run(s).spectrum.values()
    assert_true(diff.all(fn(v) { v == diff[0] }))
    match step {
      Affine(scale, _) => assert_eq(diff[0], 9.8 * scale)
      Crop(_, _) | Resample(_) => assert_eq(diff[0], 9.8)
      RangeNormalize => assert_eq(diff[0], 0.25)
      Scatter(_) => assert_eq(diff[0], 1.0)
      _ => assert_true(diff[0] > 0.0)
    }
    let flow = pipeline([first, step, last, RangeNormalize])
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
  }
  let q = pipeline([
    first,
    Resample(grid),
    Affine(2.0, 1.0),
    Crop(0.125, 3.875),
    last,
  ]).run(s)
  assert_true(q.spectrum.values().all(fn(v) { v == 19.6 }))
  let linear = spectrum(x, x)
  let scaled = pipeline([Affine(0.1, 0.0), last]).run(linear)
  assert_eq(scaled.spectrum.values(), Array::make(5, 0.1))
}

///|
test "off-knot samples on a quadratic are linear interpolants, not polynomial samples" {
  let x = regular_axis(0.0, 4.0, 5)
  let raw = spectrum(x, [0.0, 1.0, 4.0, 9.0, 16.0])
  let fitted = local_polynomial(raw, window=5, degree=2)
  let grid = regular_axis(0.0, 4.0, 9)
  let q = resample(fitted, grid)
  assert_eq(q.values()[1], 0.5)
  let second = local_polynomial(q, window=3, degree=2, derivative=2).values()
  assert_eq(second[1], 0.0)
  assert_eq(second[2], 4.0)
  let ctrl = affine_intensity(fitted, -0.25, 1.0)
  let d2 = local_polynomial(ctrl, window=3, degree=2, derivative=2)
  assert_eq(d2.values(), Array::make(5, -0.5))
}

///|
test "a calibrated or fitted line has no artificial baseline residual" {
  let x = regular_axis(0.0, 4.0, 5)
  let raw = spectrum(x, x)
  let noisy = spectrum(x, [1.0, 20.0, 0.0, 40.0, 40.0])
  let opts = iteration_options()
  let sparse = [true, false, false, false, true]
  for
    line in [
      affine_intensity(raw, 0.1, 1.0),
      local_polynomial(noisy, window=5, degree=1),
    ] {
    for
      step in [
        PolynomialBaseline(sparse, 1),
        Snip(1, true, false),
        Asls(0.01, opts),
        Arpls(opts),
      ] {
      let residual = pipeline([step]).run(line).spectrum.values()
      assert_eq(residual, Array::make(5, 0.0))
      expect_degenerate(line, [step, RangeNormalize])
    }
    assert_true(
      snip(line, half_window=1, count_transform=true).corrected[1] > 0.0,
    )
    let uneven = resample(line, [0.0, 2.0, 3.0, 3.5, 4.0])
    assert_true(snip(uneven, half_window=1).corrected[1] > 0.0)
    assert_true(asls(uneven).corrected[1] != 0.0)
    assert_eq(
      masked_polynomial_baseline(uneven, sparse, degree=1).corrected,
      Array::make(5, 0.0),
    )
  }
}

///|
test "chord removal cannot create an area ratio out of two blank bands" {
  let x = regular_axis(0.0, 8.0, 9)
  let s = affine_intensity(spectrum(x, x), 0.1, 10000.0)
  for q in [s, pipeline([Asls(0.01, iteration_options())]).run(s).spectrum] {
    let a = integrate_band(q, 0.0, 4.0, remove_chord=true)
    let b = integrate_band(q, 4.0, 8.0, remove_chord=true)
    assert_eq(a.area, 0.0)
    assert_eq(b.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(a, b))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
    let partial = integrate_band(q, 0.25, 7.75, remove_chord=true)
    assert_eq(partial.positive_area, 0.0)
    assert_true(partial.positive_centroid is None)
  }
  assert_eq(integrate_band(s, 0.0, 8.0).area, 80003.2)
  let y = s.values()
  y[5] = y[5] + 0.5
  assert_true(
    integrate_band(s.with_values(y), 4.0, 8.0, remove_chord=true).area > 0.49,
  )
}

///|
test "an out-of-band kink cannot change derivatives or chord areas of a straight sub-band" {
  let x = [400.0, 403.0, 406.0, 409.0, 412.0]
  let raw = spectrum(x, [10.0, 11.0, 12.0, 13.0, 15.0])
  let grid = regular_axis(400.0, 412.0, 13)
  let q = resample(raw, grid)
  let sub = crop(q, 400.0, 409.0)
  assert_eq(
    local_polynomial(sub, window=3, degree=2, derivative=2).values(),
    Array::make(10, 0.0),
  )
  let second = LocalPolynomial(3, 2, 2)
  expect_degenerate(raw, [
    Resample(grid),
    Crop(400.0, 409.0),
    second,
    RangeNormalize,
  ])
  expect_degenerate(raw, [
    Resample(grid),
    second,
    Crop(400.0, 408.0),
    RangeNormalize,
  ])
  assert_eq(integrate_band(q, 400.5, 408.5, remove_chord=true).area, 0.0)
  let d2 = local_polynomial(q, window=3, degree=2, derivative=2).values()
  assert_true(d2[9] > 0.33)
  assert_eq(d2[10], 0.0)
  assert_true(integrate_band(q, 400.0, 412.0, remove_chord=true).area < -4.0)
}

///|
test "a straight part survives scaling and local smoothing independently of a nearby peak" {
  let x = [400.0, 403.0, 406.0, 409.0, 412.0]
  let s = spectrum(x, [10.0, 11.0, 12.0, 13.0, 15.0])
  let grid = regular_axis(400.0, 412.0, 13)
  let rs = Resample(grid)
  let model = scatter_reference(spectrum(grid, grid))
  let c = Crop(400.0, 409.0)
  let d = LocalPolynomial(3, 2, 2)
  let norm = RangeNormalize
  for step in [Affine(0.1, 1.0), Snv, norm, UnitVector, Scatter(model)] {
    expect_degenerate(s, [rs, step, c, d, norm])
    let result = pipeline([rs, step, d, norm]).run(s).spectrum.values()
    assert_eq(result[9], 1.0)
  }
  expect_degenerate(s, [Affine(0.1, 10000.0), rs, c, d, norm])
  expect_degenerate(s, [
    rs,
    LocalPolynomial(3, 1, 0),
    Crop(400.0, 408.0),
    d,
    norm,
  ])
}

///|
test "a constant nonzero subset of a curved fit has a valid unit vector" {
  let x = regular_axis(0.0, 4.0, 5)
  let s = spectrum(x, [1.0, 4.0, 1.0, -2.0, 1.0])
  let q = local_polynomial(s, window=5, degree=3)
  let subset = resample(q, [0.0, 2.0, 4.0])
  assert_eq(subset.values(), Array::make(3, 1.0))
  // Round 1/sqrt(3) once, not the square root and then its reciprocal.
  assert_eq(unit_vector(subset).values(), Array::make(3, 0.5773502691896257))
  expect_degenerate(subset, [RangeNormalize])
  expect_degenerate(subset, [Snv])
  let grid = regular_axis(0.0, 4.0, 9)
  assert_eq(resample(subset, grid).values(), Array::make(9, 1.0))
}

///|
test "multiplying a zero-covariance sample does not produce an MSC slope" {
  let axis = [1000.0, 1010.0, 1020.0, 1030.0]
  let reference_model = scatter_reference(
    spectrum(axis, [1.0, 1.125, 1.125, 1.0]),
  )
  let y = [10000.0, 10001.0, 10001.0, 10002.0]
  let raw = spectrum(axis, y)
  for
    first in [
      Affine(1.7, 0.0),
      Affine(0.1, 100.0),
      RangeNormalize,
      UnitVector,
      Snv,
    ] {
    expect_degenerate(raw, [first, Scatter(reference_model)])
  }
  y[1] = y[1] + 0.00001
  let ctrl = reference_model.transform(
    affine_intensity(spectrum(axis, y), 1.7, 0.0),
  )
  assert_true(ctrl.slope > 0.00006 && ctrl.slope < 0.00007)
}

///|
test "an intensity map cannot turn an exact quadratic background into a signal" {
  for n in [7, 17] {
    let x = regular_axis(400.0, 399.0 + n.to_double(), n)
    let y = Array::makei(n, fn(i) { 1000.0 + (i * i).to_double() })
    let s = spectrum(x, y)
    let mask = Array::make(n, true)
    for op in [RangeNormalize, Snv, UnitVector, Affine(0.1, 0.3)] {
      expect_degenerate(s, [op, PolynomialBaseline(mask, 2), Snv])
      expect_degenerate(s, [op, LocalPolynomial(5, 2, 2), RangeNormalize])
    }
    y[3] = (y[3].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    mask[3] = false
    let ctrl = pipeline([
      RangeNormalize,
      PolynomialBaseline(mask, 2),
      RangeNormalize,
    ]).run(spectrum(x, y))
    assert_eq(ctrl.spectrum.values()[3], 1.0)
  }
}

///|
test "AsLS classifies a solved zero residual consistently in both directions" {
  let x = regular_axis(0.0, 3.0, 4)
  let opts = iteration_options(lambda=3.0, max_iterations=10)
  for y in [[1000.0, 1012.0, 992.0, 1013.0], [1013.0, 992.0, 1012.0, 1000.0]] {
    let s = spectrum(x, y)
    let result = asls(s, asymmetry=0.25, options=opts)
    assert_true(result.converged)
    assert_eq(result.iterations, 2)
    let i = if y[0] == 1000.0 { 0 } else { 3 }
    assert_eq(result.weights[i], 0.75)
    assert_eq(result.baseline[i], 1000.0)
    let p = pipeline([Asls(0.25, opts)])
    ignore(pipeline_from_json(p.to_json()).run(s))
  }
  // z = [1000,1001,1002,1013,1008,1016] gives D2' D2 z =
  // [0,10,-36,55,-42,13]. Construct y = z + 3 W^-1 D2' D2 z.
  let axis = regular_axis(0.0, 5.0, 6)
  let y = [1000.0, 1121.0, 858.0, 1673.0, 840.0, 1172.0]
  let solved = asls(spectrum(axis, y), asymmetry=0.25, options=opts)
  assert_true(solved.converged)
  assert_eq(solved.weights, [0.75, 0.25, 0.75, 0.25, 0.75, 0.25])
  y[0] = 1000.000000001
  let perturbed = asls(spectrum(axis, y), asymmetry=0.25, options=opts)
  assert_true(perturbed.converged)
  assert_eq(perturbed.weights[0], 0.25)
}

///|
test "range endpoints after calibration are exactly zero and one for physical conversions" {
  let s = spectrum([1.0, 2.0, 3.0], [1.0, 3.0, 2.0])
  for offset in [0.2, 0.4] {
    let a = Affine(0.1, offset)
    let q = pipeline([a, RangeNormalize]).run(s).spectrum
    assert_eq(q.values(), [0.0, 1.0, 0.5])
    assert_eq(transmittance(q).values()[0], 1.0)
    let p = pipeline([a, RangeNormalize, Absorbance(false)])
    assert_true(
      try {
        ignore(pipeline_from_json(p.to_json()).run(s))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
  }
}

///|
test "subtracting a line before cropping an interpolated triangle gives the same blank band" {
  let s = spectrum([0.0, 3.0, 6.0], [0.0, 1.0, 0.0])
  let grid = regular_axis(0.0, 6.0, 7)
  let mask = [true, false, false, true, false, false, false]
  let fit = PolynomialBaseline(mask, 1)
  let rs = Resample(grid)
  let cut = Crop(0.0, 3.0)
  expect_degenerate(s, [rs, fit, cut, RangeNormalize])
  expect_degenerate(s, [
    rs,
    cut,
    PolynomialBaseline([true, false, false, true], 1),
    RangeNormalize,
  ])
  let q = resample(s, grid)
  let baseline = masked_polynomial_baseline(q, mask, degree=1)
  assert_eq(baseline.corrected, [
    0.0,
    0.0,
    0.0,
    0.0,
    -2.0 / 3.0,
    -4.0 / 3.0,
    -2.0,
  ])
  let wide = spectrum([0.0, 5.0, 10.0], [0.0, 1.0, 0.0])
  let finer = Resample(regular_axis(0.0, 10.0, 11))
  expect_degenerate(wide, [
    finer,
    Snip(1, true, false),
    Crop(0.0, 4.0),
    RangeNormalize,
  ])
  let inverted = affine_intensity(
    resample(wide, regular_axis(0.0, 10.0, 11)),
    -1.0,
    -2.0,
  )
  assert_eq(snip(inverted, half_window=2).corrected, Array::make(11, 0.0))
  let clipped = snip(q, half_window=1)
  assert_eq(clipped.corrected, [0.0, 0.0, 0.0, 1.0 / 3.0, 0.0, 0.0, 0.0])
}

///|
test "MSC on a straight spectrum agrees with resampling, differentiation and integration" {
  let x = [401.0, 403.0, 405.0]
  let target = [1.0, 2.0, 3.0]
  let frozen = scatter_reference(spectrum(x, target))
  let s = spectrum(x, [3.0, 5.0, 7.0])
  for sample in [s, affine_intensity(s, 2.0, -1.0)] {
    let result = frozen.transform(sample)
    let q = result.spectrum
    assert_eq(result.intercept, 1.0)
    assert_eq(result.residual_rms, 0.0)
    assert_eq(q.values(), target)
    assert_eq(resample(q, x).values(), target)
    assert_eq(interpolate(q, 403.0), 2.0)
    assert_eq(integrate_band(q, 401.0, 405.0).area, 8.0)
    assert_eq(local_polynomial(q, window=3, degree=1, derivative=1).values(), [
      0.5, 0.5, 0.5,
    ])
    let p = pipeline([Scatter(frozen), Resample(x)])
    assert_eq(
      pipeline_from_json(p.to_json()).run(sample).spectrum.values(),
      target,
    )
  }
}

///|
test "SNV keeps exact mean channels zero without suppressing weak nonzero channels" {
  let x = regular_axis(400.0, 406.0, 7)
  let raw = spectrum(x, [1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 10.0])
  for s in [raw, affine_intensity(raw, 0.1, 100.0)] {
    let y = snv(s).values()
    assert_eq(y[3], 0.0)
    assert_eq(y[4], 0.0)
    assert_eq(y[5], 0.0)
    assert_eq(y.filter(fn(v) { v < 0.0 }).length(), 3)
    expect_degenerate(s, [Snv, Crop(403.0, 405.0), UnitVector])
  }
  let weak = raw.values()
  weak[4] = 4.000000000000001
  let ctrl = pipeline([Snv, Crop(403.0, 405.0), UnitVector]).run(
    spectrum(x, weak),
  ).spectrum.values()
  assert_true(ctrl[0] < 0.0 && ctrl[1] > 0.9 && ctrl[2] < 0.0)
}

///|
test "a median keeps the exact selected levels without extending a line into the edges" {
  let raw = spectrum([400.0, 406.0, 412.0], [10000.0, 20000.0, 30000.0])
  let grid = regular_axis(400.0, 412.0, 13)
  let p = pipeline([Resample(grid), Median(3)])
  for
    q in [
      median_filter(resample(raw, grid), window=3),
      pipeline_from_json(p.to_json()).run(raw).spectrum,
    ] {
    let a = integrate_band(q, 401.0, 405.0, remove_chord=true)
    let b = integrate_band(q, 406.0, 408.0, remove_chord=true)
    assert_eq(a.area, 0.0)
    assert_eq(b.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(a, b))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
    assert_eq(q.values()[0], q.values()[1])
    assert_true(
      integrate_band(q, 400.0, 402.0, remove_chord=true).area < -800.0,
    )
  }
}

///|
test "an unrounded masked residual survives a crop and a second background removal" {
  let x = regular_axis(400.0, 406.0, 7)
  let s = spectrum(x, [1000.0, 1002.0, 1004.0, 1006.0, 1008.0, 1006.0, 1004.0])
  let mask = [true, false, false, false, false, false, true]
  let fit = PolynomialBaseline(mask, 1)
  let cut = Crop(400.0, 404.0)
  let sn = Snip(1, true, false)
  expect_degenerate(s, [fit, cut, sn, RangeNormalize])
  expect_degenerate(s, [fit, cut, LocalPolynomial(3, 2, 2), UnitVector])
  let y = s.values()
  y[2] = 1004.0000000000001
  let q = pipeline([fit, cut, sn, RangeNormalize]).run(spectrum(x, y))
  assert_eq(q.spectrum.values(), [0.0, 0.0, 1.0, 0.0, 0.0])
}

///|
test "SNIP residuals on a calibrated cubic form an exact interior ramp" {
  let x = regular_axis(0.0, 8.0, 9)
  let s = spectrum(x, x.map(fn(v) { 1000.0 - v * v * v }))
  let p = pipeline([Affine(0.1, 0.0), Snip(1, true, false), Crop(1.0, 7.0)])
  let q = pipeline_from_json(p.to_json()).run(s).spectrum
  let band = integrate_band(q, 1.0, 7.0, remove_chord=true)
  assert_eq(band.area, 0.0)
  assert_eq(band.positive_area, 0.0)
  assert_true((q.values()[2] - 0.9).abs() < 1.0e-14)
}

///|
test "neighboring moving means preserve a linear sub-band between stepped plateaus" {
  let x = regular_axis(0.0, 8.0, 9)
  let s = spectrum(x, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
  for deg in [0, 1] {
    let q = local_polynomial(s, window=3, degree=deg)
    let band = integrate_band(q, 1.0, 7.0, remove_chord=true)
    assert_eq(band.area, 0.0)
    assert_eq(band.positive_area, 0.0)
    assert_eq(q.values()[3], 2.0 / 3.0)
    expect_degenerate(q, [Crop(1.0, 7.0), LocalPolynomial(3, 2, 2), UnitVector])
  }
}

///|
test "AsLS contacts are zero in the reported signal as well as in the weights" {
  let x = regular_axis(0.0, 6.0, 7)
  let raw = spectrum(x, [100.0, 100.0, 100.0, 112.0, 92.0, 113.0, 102.0])
  let options = iteration_options(lambda=3.0)
  let solve = Asls(0.25, options)
  let cut = Crop(0.0, 2.0)
  let result = asls(raw, asymmetry=0.25, options~)
  assert_eq(result.corrected, [0.0, 0.0, 0.0, 12.0, -8.0, 12.0, 0.0])
  assert_eq(result.baseline, [100.0, 100.0, 100.0, 100.0, 100.0, 101.0, 102.0])
  for last in [RangeNormalize, Snv, UnitVector] {
    expect_degenerate(raw, [solve, cut, last])
    expect_degenerate(raw, [Affine(0.001, 1000.0), solve, cut, last])
  }
  let y = raw.values()
  y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let positive = asls(raw.with_values(y), asymmetry=0.25, options~)
  assert_true(positive.corrected[1] > 0.0)
  assert_eq(positive.weights[1], 0.25)
}

///|
test "arPLS uses calibrated differences before rounding a large common offset" {
  let raw = spectrum(regular_axis(0.0, 5.0, 6), [
    0.0, 816.0, 1126.0, 826.0, 917.0, 2.0,
  ])
  let options = iteration_options(lambda=100.0)
  for gain in [0.001, 0.1, 1.7] {
    let scaled = affine_intensity(raw, gain, 1000.0)
    let fit = arpls(scaled, options~)
    assert_false(fit.converged)
    assert_eq(fit.iterations, 1)
    assert_eq(fit.corrected[0], fit.corrected[5])
    expect_degenerate(raw, [Affine(gain, 1000.0), Arpls(options)])
    let y = raw.values()
    y[2] += 1.0e-6
    let ctrl = arpls(
      affine_intensity(raw.with_values(y), gain, 1000.0),
      options~,
    )
    assert_true(ctrl.converged)
  }
}

///|
test "nonzero constant AsLS residuals cannot be stretched into a peak" {
  let x = regular_axis(0.0, 6.0, 7)
  let y = [76.0, 83.0, 89.0, 168.0, 89.0, 83.0, 76.0]
  let s = spectrum(x, y)
  let opts = iteration_options(lambda=3.0)
  let step = Asls(0.25, opts)
  let report = asls(s, asymmetry=0.25, options=opts)
  assert_eq(report.corrected, [-4.0, -4.0, -4.0, 72.0, -4.0, -4.0, -4.0])
  for cut in [Crop(0.0, 2.0), Crop(4.0, 6.0)] {
    expect_degenerate(s, [step, cut, RangeNormalize])
    expect_degenerate(s, [Affine(0.1, 1200.0), step, cut, RangeNormalize])
    let q = pipeline([step, cut, UnitVector]).run(s).spectrum
    assert_true(q.values().all(fn(v) { v < -0.57 }))
  }
  y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let ctrl = pipeline([step, Crop(0.0, 2.0), RangeNormalize]).run(
    spectrum(x, y),
  )
  assert_eq(ctrl.spectrum.values()[1], 1.0)
}

///|
test "batch means of aligned straight spectra have zero chord area and curvature" {
  let a = spectrum([400.0, 406.0, 412.0], [10000.0, 20000.0, 30000.0])
  let b = spectrum([400.0, 403.0, 409.0, 412.0], [
    10000.0, 15000.0, 25000.0, 30000.0,
  ])
  let grid = regular_axis(400.0, 412.0, 13)
  let aligned = align_batch([a, b], grid)
  let report = summarize_batch(aligned)
  assert_eq(report.sample_deviations, Array::make(13, 0.0))
  let diff = affine_intensity(aligned[1], 1.7, 0.3)
  for
    q in [
      report.mean_spectrum,
      summarize_batch([aligned[0], diff]).mean_spectrum,
      summarize_batch([diff, aligned[0]]).mean_spectrum,
    ] {
    let left = integrate_band(q, 401.0, 405.0, remove_chord=true)
    let right = integrate_band(q, 406.0, 408.0, remove_chord=true)
    assert_eq(left.area, 0.0)
    assert_eq(right.area, 0.0)
    assert_true(
      try {
        ignore(band_ratio(left, right))
        false
      } catch {
        Numerical(_) => true
        e => raise e
      },
    )
    expect_degenerate(q, [LocalPolynomial(5, 2, 2), RangeNormalize])
  }
  let x = regular_axis(0.0, 4.0, 5)
  let flat = spectrum(x, Array::make(5, 0.0))
  let thirds = summarize_batch([flat, flat, spectrum(x, x)]).mean_spectrum
  assert_eq(integrate_band(thirds, 0.0, 4.0, remove_chord=true).area, 0.0)
}

///|
test "long AsLS fits preserve a nonzero residual plateau and a real perturbation" {
  let opts = iteration_options(lambda=0.75)
  for n in [513, 1025] {
    let x = regular_axis(0.0, (n - 1).to_double(), n)
    let cycle = [89.0, 92.0, 177.0, 92.0]
    let y = Array::makei(n, fn(i) {
      if i == 0 || i == n - 1 {
        111.0
      } else if i == 1 || i == n - 2 {
        106.0
      } else {
        cycle[(i - 2) % 4]
      }
    })
    let s = spectrum(x, y)
    let fit = asls(s, asymmetry=0.25, options=opts)
    assert_true(fit.converged)
    for k in 5..<=7 {
      assert_eq(fit.corrected[k], -8.0)
    }
    let steps = [Asls(0.25, opts), Crop(5.0, 7.0), RangeNormalize]
    expect_degenerate(s, steps)
    expect_degenerate(affine_intensity(s, 0.1, 500.0), steps)
    y[6] = (y[6].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    assert_eq(pipeline(steps).run(spectrum(x, y)).spectrum.values()[1], 1.0)
  }
}

///|
test "frozen MSC cannot promote rounding of a training mean to a slope" {
  let x = [400.0, 401.0, 402.0]
  let a = spectrum(x, [1000.0, 1001.0, 1002.0])
  let b = spectrum(x, [1000.0, 1002.0, 1004.0])
  let model = fit_scatter([a, a, b])
  let peak = spectrum(x, [100.0, 500.0, 100.0])
  let weak = spectrum(x, [100.0, 500.0, 100.000001])
  for m in [model, scatter_model_from_json(model.to_json())] {
    expect_degenerate(peak, [Scatter(m)])
    let batch = scatter_batch(m, [a, peak, weak])
    match batch[1] {
      Rejected(1, _) => ()
      _ => fail("orthogonal sample passed MSC")
    }
    assert_true((m.transform(a).slope - 0.75).abs() < 1.0e-12)
    match batch[2] {
      Corrected(2, q) => assert_true((q.slope - 3.75e-7).abs() < 1.0e-11)
      _ => fail("weak positive covariance was lost")
    }
  }
}

///|
// D2' D2 on this quartic equals -2 in the interior and n-2 at the
// endpoints. All intermediate integers are exact for n = 4097.
fn quartic_plateau(n : Int32, penalty : Double) -> Spectrum raise SpectralError {
  let x = regular_axis(0.0, (n - 1).to_double(), n)
  let edge = (n - 2).to_double()
  spectrum(
    x,
    Array::makei(n, fn(i) {
      let t = i.to_double()
      let z = t * (t * t - 1.0) * (2.0 * (edge + 1.0) - t) / 12.0
      let r = if i == 0 || i == n - 1 { edge * penalty } else { -2.0 * penalty }
      (z + r) / 4294967296.0
    }),
  )
}

///|
test "strong quartic trend cannot generate false AsLS structure inside a plateau" {
  let s = quartic_plateau(4097, 10000.0)
  let opts = iteration_options(lambda=5000.0)
  let f = asls(s, asymmetry=0.5, options=opts)
  assert_true(f.converged)
  for i in 1..<4096 {
    assert_eq(f.corrected[i], -20000.0 / 4294967296.0)
  }
  expect_degenerate(s, [Asls(0.5, opts), Crop(1142.0, 1144.0), RangeNormalize])
  let y = s.values()
  y[1143] += 1.0e-9
  let p = pipeline([Asls(0.5, opts), Crop(1142.0, 1144.0), RangeNormalize])
  assert_eq(p.run(s.with_values(y)).spectrum.values()[1], 1.0)
}

///|
test "arPLS validates long negative plateaus before the convergence decision" {
  let s = quartic_plateau(4097, 10000.0)
  let opts = iteration_options(lambda=10000.0, tolerance=0.03)
  let f = arpls(s, options=opts)
  assert_false(f.converged)
  assert_eq(f.iterations, 1)
  assert_eq(f.relative_change, 1.0)
  expect_degenerate(s, [Arpls(opts)])
  let y = s.values()
  y[250] += 1.0e-9
  assert_true(arpls(s.with_values(y), options=opts).converged)
}

///|
fn irregular_tail() -> Spectrum raise SpectralError {
  let x = [0.0, 3.0, 6.0]
  let y = [0.0, 1.0, 2.0]
  for i in 7..<=200 {
    let k = i.to_double()
    x.push(k + 1.0 / k)
    y.push(if i % 2 == 0 { 4.0 } else { 5.0 })
  }
  spectrum(x, y)
}

///|
test "an irregular tail cannot turn an interpolated ramp into SNIP peaks" {
  let x = regular_axis(0.0, 200.0, 201)
  let s = irregular_tail()
  let input = resample(s, x)
  let fit = snip(input, half_window=1, decreasing=false)
  for i in 0..<=5 {
    assert_eq(fit.corrected[i], 0.0)
  }
  assert_true(fit.corrected.any(fn(v) { v > 0.05 }))
  for dec in [true, false] {
    expect_degenerate(s, [
      Resample(x),
      Snip(1, dec, false),
      Crop(0.0, 5.0),
      RangeNormalize,
    ])
    expect_degenerate(s, [
      Resample(x),
      Snip(2, dec, false),
      Crop(0.0, 3.0),
      RangeNormalize,
    ])
  }
  let y = s.values()
  y[1] = (y[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  assert_true(
    snip(resample(s.with_values(y), x), half_window=1).corrected[3] > 0.0,
  )
}

///|
test "range and derivatives preserve straight sections of large irregular resamples" {
  let x = regular_axis(0.0, 200.0, 201)
  let s = irregular_tail()
  for step in [RangeNormalize, Snv, UnitVector, Affine(1.7, 11.0)] {
    expect_degenerate(s, [
      Resample(x),
      step,
      Crop(0.0, 5.0),
      LocalPolynomial(3, 1, 1),
      RangeNormalize,
    ])
  }
  let normalized = range_normalize(resample(s, x)).values()
  assert_true(normalized.contains(0.0) && normalized.contains(1.0))
  assert_true(normalized.all(fn(v) { v >= 0.0 && v <= 1.0 }))
}

///|
test "median and a masked background keep local straightness despite a distant mesh" {
  let x = regular_axis(0.0, 200.0, 201)
  let s = irregular_tail()
  let mask = Array::makei(201, fn(i) { i == 0 || i == 6 })
  expect_degenerate(s, [
    Resample(x),
    PolynomialBaseline(mask, 1),
    Crop(0.0, 6.0),
    RangeNormalize,
  ])
  expect_degenerate(s, [
    Resample(x),
    Median(3),
    Crop(1.0, 5.0),
    LocalPolynomial(3, 1, 1),
    RangeNormalize,
  ])
}

///|
test "dense remote ramps leave the local straight section unchanged" {
  let s = irregular_tail()
  for size in [801, 1601] {
    let x = regular_axis(0.0, 200.0, size)
    let y = s.values()
    y[0] = 2.0
    y[1] = 2.0
    expect_degenerate(s.with_values(y), [
      Resample(x),
      RangeNormalize,
      Crop(0.0, 5.0),
      RangeNormalize,
    ])
    let sampled = resample(s, x)
    assert_eq(resample(sampled, x).values(), sampled.values())
    expect_degenerate(s, [
      Resample(x),
      Snip(1, false, false),
      Crop(0.0, 5.0),
      RangeNormalize,
    ])
    expect_degenerate(s, [
      Resample(x),
      RangeNormalize,
      Crop(0.0, 5.0),
      LocalPolynomial(5, 1, 1),
      RangeNormalize,
    ])
    let mask = Array::makei(size, fn(i) { x[i] == 0.0 || x[i] == 6.0 })
    expect_degenerate(s, [
      Resample(x),
      PolynomialBaseline(mask, 1),
      Crop(0.0, 5.0),
      RangeNormalize,
    ])
  }
}

///|
test "a distant irregular mesh cannot turn a quadratic into a derivative signal" {
  let x = Array::makei(25, fn(i) {
    let t = i.to_double()
    if i <= 10 {
      t
    } else {
      t + 1.0 / t
    }
  })
  let y = Array::makei(25, fn(i) {
    if i <= 10 {
      (i * i).to_double()
    } else {
      90.0
    }
  })
  let s = spectrum(x, y)
  let first = [RangeNormalize, LocalPolynomial(5, 2, 0), Crop(0.0, 8.0)]
  let steps = [..first, LocalPolynomial(5, 2, 2)]
  assert_eq(pipeline(steps).run(s).spectrum.values(), Array::make(9, 0.02))
  expect_degenerate(s, [..steps, RangeNormalize])
  expect_degenerate(
    s,
    [..first, PolynomialBaseline(Array::make(9, true), 2), RangeNormalize],
  )
  y[4] = (y[4].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let weak = pipeline([..steps, RangeNormalize]).run(s.with_values(y)).spectrum.values()
  assert_true(weak.contains(0.0) && weak.contains(1.0))
}

///|
test "local polynomial runs of every degree survive irregular coordinates on either side" {
  for degree in 1..<=8 {
    let x = Array::makei(33, fn(i) {
      let t = i.to_double()
      if i <= 15 {
        t
      } else {
        t + 1.0 / t
      }
    })
    let y = Array::makei(33, fn(i) {
      if i > 15 {
        return 90.0
      }
      let mut p = 1.0
      for _ in 0..<degree {
        p = p * i.to_double()
      }
      p
    })
    let sample = if degree % 2 == 0 {
      spectrum(x, y)
    } else {
      spectrum(
        Array::makei(33, fn(i) { -x[32 - i] }),
        Array::makei(33, fn(i) { y[32 - i] }),
      )
    }
    let crop_step = if degree % 2 == 0 {
      Crop(0.0, 10.0)
    } else {
      Crop(-10.0, 0.0)
    }
    let before = [RangeNormalize, LocalPolynomial(11, degree, 0), crop_step]
    let q = pipeline(before).run(sample).spectrum
    let derived = local_polynomial(q, window=11, degree~, derivative=degree).values()
    assert_true(derived.all(fn(v) { v == derived[0] }))
    let corrected = masked_polynomial_baseline(
        q,
        Array::make(11, true),
        degree~,
      ).corrected
    assert_true(corrected.all(fn(v) { v == 0.0 }))
  }
}

///|
test "independent irregular meshes cannot round a batch ramp into peaks" {
  let grid = regular_axis(0.0, 80.0, 81)
  for flat in [true, false] {
    let inputs : Array[Spectrum] = []
    for c in [1.0, 2.0] {
      let x = [0.0, 6.0]
      let y = [0.0, 2.0]
      for i in 7..<=80 {
        let k = i.to_double()
        x.push(k + c / k)
        y.push(if flat { 2.0 } else { 3.0 + (i % 2).to_double() })
      }
      inputs.push(spectrum(x, y))
    }
    let pair = align_batch(inputs, grid)
    let s = summarize_batch(pair).mean_spectrum
    let reverse = summarize_batch([pair[1], pair[0]]).mean_spectrum
    assert_eq(s.values(), reverse.values())
    for mean_spectrum in [s, reverse] {
      assert_eq(
        integrate_band(mean_spectrum, 0.125, 5.875, remove_chord=true).area,
        0.0,
      )
      expect_degenerate(mean_spectrum, [
        Crop(0.0, 6.0),
        LocalPolynomial(3, 1, 1),
        RangeNormalize,
      ])
    }
  }
  // Only the last channel has two individually valid denominators whose
  // joint LCM exceeds the cap. The ramp must still be averaged exactly.
  let samples : Array[Spectrum] = []
  for bits in [4091, 4092] {
    let m = (1N << bits) - 1N
    let divisor = 3N * m
    let values = Array::makei(8, fn(i) {
      if i == 7 {
        2N * divisor + 1N
      } else {
        BigInt::from_int(i) * m
      }
    })
    let base = spectrum(
      regular_axis(0.0, 7.0, 8),
      Array::makei(8, fn(i) { if i == 7 { 2.0 } else { i.to_double() / 3.0 } }),
    )
    samples.push({ ..base, precise: Some({ values, divisor, exponent: 0, }), })
  }
  let averaged = summarize_batch(samples).mean_spectrum
  assert_eq(averaged.values(), samples[0].values())
  expect_degenerate(averaged, [
    Crop(0.0, 6.0),
    LocalPolynomial(3, 1, 1),
    RangeNormalize,
  ])
}

///|
test "isolated knots retain a calibrated quadratic on a large irregular resample" {
  for flat in [true, false] {
    let x = Array::makei(141, fn(i) {
      let t = i.to_double()
      if i <= 10 {
        t
      } else {
        t + 1.0 / t
      }
    })
    let y = Array::makei(141, fn(i) {
      if i <= 10 {
        (i * i).to_double()
      } else if flat {
        100.0
      } else {
        99.0 + (i % 2).to_double()
      }
    })
    let s = spectrum(x, y)
    let first = [
      RangeNormalize,
      Resample(regular_axis(0.0, 140.0, 141)),
      Crop(0.0, 8.0),
    ]
    let d = [..first, LocalPolynomial(5, 2, 2)]
    assert_eq(pipeline(d).run(s).spectrum.values(), Array::make(9, 0.02))
    expect_degenerate(s, [..d, RangeNormalize])
    expect_degenerate(
      s,
      [..first, PolynomialBaseline(Array::make(9, true), 2), RangeNormalize],
    )
  }
}

///|
fn nonuniform_interpolation() -> (Spectrum, Array[Double]) raise SpectralError {
  let axis = Array::makei(201, fn(i) {
    let x = i.to_double()
    x + 1.0 / (x + 2.0)
  })
  let y = Array::makei(201, fn(i) { 100000.0 + i.to_double() })
  let targets = Array::makei(991, fn(i) {
    let t = 1.0 + i.to_double() / 5.0
    t + 1.0 / (t + 5.0)
  })
  (spectrum(axis, y), targets)
}

///|
test "a dense nonuniform target retains straight sections through derivative and SNV" {
  let (s, t) = nonuniform_interpolation()
  let full = resample(s, t)
  for i in [1, 401, 751, 801, 986] {
    let sub = Array::makei(4, fn(j) { t[i + j] })
    let cropped = crop(full, t[i], t[i + 3])
    assert_eq(cropped.values(), resample(s, sub).values())
    expect_degenerate(s, [
      Resample(t),
      Crop(t[i], t[i + 3]),
      LocalPolynomial(3, 1, 1),
      Snv,
    ])
    expect_degenerate(s, [
      Resample(t),
      RangeNormalize,
      Crop(t[i], t[i + 3]),
      LocalPolynomial(3, 1, 1),
      RangeNormalize,
    ])
  }
}

///|
test "blank bands on a dense nonuniform target cannot acquire an area ratio" {
  let (s, t) = nonuniform_interpolation()
  let full = resample(s, t)
  let a = integrate_band(full, t[751], t[754], remove_chord=true)
  let b = integrate_band(full, t[801], t[804], remove_chord=true)
  assert_eq(a.area, 0.0)
  assert_eq(b.area, 0.0)
  assert_true(
    try {
      ignore(band_ratio(a, b))
      false
    } catch {
      Numerical(_) => true
      e => raise e
    },
  )
  for i in 0..<198 {
    let k = 5 * i + 1
    let blank = integrate_band(
      full,
      t[k] + 0.05,
      t[k + 3] - 0.05,
      remove_chord=true,
    )
    assert_eq(blank.area, 0.0)
    assert_eq(blank.positive_area, 0.0)
  }
}

///|
test "means of independently aligned dense nonuniform spectra keep all common linear runs" {
  let x = Array::makei(201, fn(i) {
    let k = i.to_double()
    k + 1.0 / (k + 2.0)
  })
  let y = Array::makei(201, fn(i) { 1000000.0 + i.to_double() })
  let t = Array::makei(2377, fn(j) {
    let u = 1.0 + j.to_double() / 12.0
    u + 1.0 / (u + 5.0)
  })
  let samples = [spectrum(x, y), spectrum(x.map(fn(v) { v + 0.31 }), y)]
  let aligned = align_batch(samples, t)
  let m = summarize_batch(aligned).mean_spectrum
  let a = integrate_band(m, t[30], t[33], remove_chord=true)
  let b = integrate_band(m, t[66], t[69], remove_chord=true)
  assert_eq(a.area, 0.0)
  assert_eq(b.area, 0.0)
  assert_true(
    try {
      ignore(band_ratio(a, b))
      false
    } catch {
      Numerical(_) => true
      e => raise e
    },
  )
  let reversed = channel_means([aligned[1], aligned[0]])
  assert_eq(m.values(), reversed.values())
  for mean_spectrum in [m, reversed] {
    for j in [30, 66, 1206, 2370] {
      expect_degenerate(mean_spectrum, [
        Crop(t[j], t[j + 3]),
        LocalPolynomial(3, 1, 1),
        Snv,
      ])
    }
    for k in 1..<198 {
      let j = k * 12 + 6
      let blank = integrate_band(
        mean_spectrum,
        t[j],
        t[j + 3],
        remove_chord=true,
      )
      assert_eq(blank.area, 0.0)
    }
  }
}

///|
test "flat-looking crops retain true interpolated peaks and slopes" {
  let b = 9007199254740992.0
  let x = [-1.0, 0.0, 1.0]
  let s = spectrum(x, [b + 2.0, b + 4.0, b + 2.0])
  let c = crop(s, -0.5, 0.5)
  let band = integrate_band(c, -0.5, 0.5, remove_chord=true)
  assert_eq(band.area, 0.5)
  assert_eq(band.height, 1.0)
  assert_eq(band.positive_centroid, Some(0.0))
  assert_eq(affine_intensity(c, 1.0, -b).values(), [3.0, 4.0, 3.0])
  assert_eq(
    masked_polynomial_baseline(c, [true, false, true], degree=1).corrected,
    [0.0, 1.0, 0.0],
  )
  let h = 2.7755575615628914e-17
  let line = crop(spectrum(x, [0.0, 1.0, 2.0]), -h, h)
  assert_eq(local_polynomial(line, window=3, degree=1, derivative=1).values(), [
    1.0, 1.0, 1.0,
  ])
  let p = pipeline([Affine(1.0, b), Crop(-0.5, 0.5), Affine(1.0, -b)])
  let shifted = pipeline_from_json(p.to_json()).run(
    spectrum(x, [0.0, 1.0, 0.0]),
  )
  assert_eq(shifted.spectrum.values(), [0.5, 1.0, 0.5])
}

///|
test "subtracting measured baselines preserves sub-channel interpolation" {
  let x = regular_axis(0.0, 6.0, 7)
  let s = resample(
    spectrum([0.0, 3.0, 6.0], [1000000.0, 1000001.0, 1000002.0]),
    x,
  )
  for src in [s, summarize_batch([s, s]).mean_spectrum] {
    for
      baseline in [
        Array::make(7, 0.0),
        Array::make(7, 1000000.0),
        x.map(fn(v) { 1000000.0 - v }),
      ] {
      let corrected = src.subtract_baseline(baseline)
      let band = integrate_band(corrected, 0.0, 3.0, remove_chord=true)
      assert_eq(band.area, 0.0)
      assert_true(
        try {
          ignore(band_ratio(band, band))
          false
        } catch {
          Numerical(_) => true
          e => raise e
        },
      )
      assert_eq(
        local_polynomial(corrected, window=3, degree=2, derivative=2).values(),
        Array::make(7, 0.0),
      )
      let weak = baseline.copy()
      weak[1] = (baseline[1].reinterpret_as_uint64() + 1UL).reinterpret_as_double()
      let dip = src.subtract_baseline(weak)
      assert_true(integrate_band(dip, 0.0, 3.0, remove_chord=true).area < 0.0)
    }
  }
}

///|
test "range normalization uses precise extrema of publicly flat crops" {
  let b = 9007199254740992.0
  let x = [-1.0, 0.0, 1.0]
  let cut = Crop(-0.5, 0.5)
  let flow = pipeline([cut, RangeNormalize])
  let replay = pipeline_from_json(flow.to_json())
  for
    (input, expected) in [
      ([2.0, 4.0, 2.0], [0.0, 1.0, 0.0]),
      ([6.0, 4.0, 6.0], [1.0, 0.0, 1.0]),
      ([2.0, 4.0, 6.0], [0.0, 0.5, 1.0]),
    ] {
    let s = spectrum(x, input.map(fn(v) { b + v }))
    let c = crop(s, -0.5, 0.5)
    assert_eq(c.values(), Array::make(3, b + 4.0))
    assert_eq(range_normalize(c).values(), expected)
    assert_eq(replay.run(s).spectrum.values(), expected)
  }
  let constant = spectrum(x, Array::make(3, b + 4.0))
  expect_degenerate(constant, [cut, RangeNormalize])
  let peak = spectrum(x, [0.0, 1.0, 0.0])
  let lifted = affine_intensity(peak, 1.0, b)
  assert_eq(lifted.values(), Array::make(3, b))
  assert_eq(range_normalize(lifted).values(), peak.values())
  for base in [1.0, 1024.0, b] {
    let next = (base.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
    let weak = spectrum(x, [base, next, base])
    for half_width in [0.25, 0.75] {
      let c = crop(weak, -half_width, half_width)
      assert_eq(range_normalize(c).values(), peak.values())
    }
  }
}

///|
test "retained intensity normalizes even below a public subnormal" {
  let x = [0.0, 1.0, 2.0]
  let zero = Array::make(3, 0.0)
  let least = 1UL.reinterpret_as_double()
  for y in [[0.0, 1.0, 0.0], [1.0, 0.0, -1.0]] {
    let original = spectrum(x, y)
    for sign in [1.0, -1.0] {
      let source = affine_intensity(original, sign, 0.0)
      let tiny = affine_intensity(
        affine_intensity(source, least, 0.0),
        0.25,
        0.0,
      )
      assert_eq(tiny.values(), zero)
      for step in [UnitVector, Snv, RangeNormalize] {
        let op = pipeline([step])
        let expected = op.run(source).spectrum.values()
        assert_eq(op.run(tiny).spectrum.values(), expected)
        assert_eq(
          pipeline_from_json(op.to_json()).run(tiny).spectrum.values(),
          expected,
        )
        expect_degenerate(tiny.with_values(zero), [step])
      }
    }
  }
}

///|
test "affine validation uses the final grid near both magnitude limits" {
  let b = 18014398509481992.0
  let original = spectrum([0.0, 64.0, 128.0, 192.0], [b, b - 4.0, b, b - 4.0])
  let s = resample(original, [30.0, 32.0, 159.0])
  assert_eq(s.values(), Array::make(3, b))
  assert_eq(affine_intensity(s, 1.0, -b).values(), [-1.875, -2.0, -1.9375])
  for sign in [1.0, -1.0] {
    let a = sign * 5.551115123125781e83
    let offset = sign * 4.157801320636982e83
    let output = affine_intensity(s, a, offset)
    assert_eq(output.values(), Array::make(3, sign * 1.0e100))
    let p = pipeline([Affine(a, offset)])
    assert_eq(
      pipeline_from_json(p.to_json()).run(s).spectrum.values(),
      output.values(),
    )
    assert_true(
      try {
        ignore(affine_intensity(s.with_values(s.values()), a, offset))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
  }
}

///|
test "pipeline keeps small exact residuals when all public samples round to zero" {
  let peak = spectrum([0.0, 1.0, 2.0], [0.0, 1.0, 0.0])
  let tiny = affine_intensity(
    affine_intensity(peak, 1UL.reinterpret_as_double(), 0.0),
    0.25,
    0.0,
  )
  let mask = [true, false, true]
  let steps = [PolynomialBaseline(mask, 1), RangeNormalize]
  let p = pipeline(steps)
  for flow in [p, pipeline_from_json(p.to_json())] {
    assert_eq(flow.run(tiny).spectrum.values(), peak.values())
  }
  expect_degenerate(tiny.with_values(tiny.values()), steps)
}

///|
test "certified decimal optical gain is validated without a binary preview" {
  let measured = spectrum([0.0, 1.0, 2.0], Array::make(3, 0.46533203125))
  let t = transmittance(absorbance(measured))
  let offset = -5.6533203125e100
  assert_eq(
    affine_intensity(t, 1.0e101, offset).values(),
    Array::make(3, -1.0e100),
  )
  assert_true(
    try {
      ignore(affine_intensity(measured, 1.0e101, offset))
      false
    } catch {
      Invalid(_) => true
      e => raise e
    },
  )
}

///|
test "one noisy edge window retains its polynomial across distant appends" {
  for (window, degree, n) in [(7, 2, 21), (9, 2, 23), (11, 4, 14), (15, 6, 27)] {
    for count in [n - 1, n, 47] {
      let x = Array::makei(count, i => {
        i.to_double() + 0.01 * (i * i % 13).to_double()
      })
      let y = Array::makei(count, i => (2 * (i * 7 % 5)).to_double())
      for flip in [false, true] {
        let input = if flip {
          spectrum(
            Array::makei(count, i => -x[count - 1 - i]),
            Array::makei(count, i => y[count - 1 - i]),
          )
        } else {
          spectrum(x, y)
        }
        let edge = x[window / 2]
        let steps = [
          LocalPolynomial(window, degree, 0),
          if flip {
            Crop(-edge, 0.0)
          } else {
            Crop(0.0, edge)
          },
          LocalPolynomial(degree + 1, degree, degree),
          RangeNormalize,
        ]
        expect_degenerate(input, steps)
      }
    }
  }
}

///|
test "distant determinants cannot round away a real derivative or area on a large DC offset" {
  for n in [12, 13, 14, 35] {
    let x = Array::makei(n, i => i.to_double() + 0.01 * (i * i % 13).to_double())
    for dc in [0.0, 9007199254740992.0] {
      let y = Array::makei(n, i => dc + (2 * (i * 7 % 5)).to_double())
      let s = local_polynomial(spectrum(x, y), window=7, degree=3)
      let d = local_polynomial(s, window=5, degree=2, derivative=1)
      assert_eq(d.values()[0], 5.3560315910864436)
      assert_eq(
        integrate_band(s, 0.0, 3.09, remove_chord=true).area,
        6.893306230996283,
      )
    }
  }
}

///|
test "a shifted fit cannot mix exact knots with rounded coefficients on either edge" {
  for
    (w, d, n, seed, lo) in [
      (13, 4, 18, 4, 0),
      (13, 4, 27, 2, 20),
      (15, 6, 16, 2, 8),
      (15, 6, 29, 4, 21),
    ] {
    let x = Array::makei(n, i => {
      i.to_double() + 0.01 * ((i * i + seed * i) % 13).to_double()
    })
    let y = Array::makei(n, i => ((i * 7 + seed) % 5).to_double())
    let input = spectrum(x, y)
    let steps = [
      LocalPolynomial(w, d, 0),
      Crop(x[lo], x[lo + w / 2]),
      LocalPolynomial(d + 1, d, d),
    ]
    let raw = pipeline(steps).run(input).spectrum.values()
    assert_true(raw.all(v => v == raw[0]))
    steps.push(RangeNormalize)
    expect_degenerate(input, steps)
    // One more sample draws from a different fit. Never merge it by tolerance.
    let left = if lo == 0 { 0 } else { lo - 1 }
    steps[1] = Crop(x[left], x[left + w / 2 + 1])
    let varied = pipeline(steps).run(input).spectrum.values()
    assert_true(varied.contains(0.0) && varied.contains(1.0))
  }
}
