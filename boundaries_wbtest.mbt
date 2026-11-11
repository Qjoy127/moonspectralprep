///|
test "single-spectrum budget rejects oversized input before numerical work" {
  assert_true(
    try {
      validate_values(Array::make(65537, 0.0), 3)
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
}

///|
test "undefined normalizations fail rather than fabricate a zero vector" {
  let zero = spectrum([0.0, 1.0, 2.0], [0.0, 0.0, 0.0])
  assert_true(
    try {
      ignore(snv(zero))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(unit_vector(zero))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(range_normalize(zero))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(scatter_reference(zero))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
}

///|
test "physical conversion rejects zero and negative transmission" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 1.0, 0.5])
  assert_true(
    try {
      ignore(absorbance(s))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(transmittance(s.with_values([-1.0, 0.0, 1.0])))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "polynomial masks require a determined design matrix" {
  let s = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 2.0])
  assert_true(
    try {
      ignore(masked_polynomial_baseline(s, [false, false, false]))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(masked_polynomial_baseline(s, [true, true, false], degree=2))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(local_polynomial(s, window=4))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(local_polynomial(s, window=3, derivative=3))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "resampling rejects duplicates out of domain and unresolved precision" {
  let s = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 2.0])
  assert_true(
    try {
      ignore(resample(s, [0.0, 0.0, 1.0]))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(resample(s, [-1.0, 0.0, 1.0]))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(crop(s, 0.1, 0.2))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(regular_axis(1.0e16, 1.0e16 + 2.0, 3))
      false
    } catch {
      Numerical(_) => true
      _ => false
    },
  )
}

///|
test "pipeline can explicitly preserve a nonconverged diagnostic" {
  let s = spectrum([0.0, 1.0, 2.0], [1.0, 5.0, 1.0])
  let result = pipeline(
    [Asls(0.01, iteration_options(max_iterations=1))],
    require_convergence=false,
  ).run(s)
  assert_eq(result.trace[0].iterations, Some(1))
  assert_eq(result.trace[0].converged, Some(false))
}

///|
test "batch preconditions prevent silent axis mixing" {
  let a = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 1.0])
  let b = spectrum([0.0, 1.1, 2.0], [1.0, 3.0, 1.0])
  assert_true(
    try {
      ignore(fit_scatter([a, b]))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(summarize_batch([a]))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(pipeline([]))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
}

///|
test "bounded JSON rejects excessive nesting before parsing" {
  assert_true(
    try {
      ignore(parse_spectrum("[[[[[[[[[0]]]]]]]]]"))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
  assert_true(
    try {
      ignore(
        parse_spectrum("{\"schema\":1,\"axis\":[0,1,2],\"values\":[0,null,1]}"),
      )
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}

///|
test "short weighted fits agree with explicit rank one inverse" {
  let y = [2.0, 9.0, -1.0]
  let w = [0.2, 1.5, 0.7]
  let d = [1.0, -2.0, 1.0]
  let lambda = 12.0
  let contrast = y[0] - 2.0 * y[1] + y[2]
  let denominator = 1.0 + lambda * (1.0 / w[0] + 4.0 / w[1] + 1.0 / w[2])
  let result = whittaker(y, w, lambda)
  for i in 0..<3 {
    let expected = y[i] - lambda * d[i] * contrast / w[i] / denominator
    assert_true((result[i] - expected).abs() < 1.0e-12)
  }
}

///|
test "band integration has no positive centroid for wholly negative bands" {
  let s = spectrum([0.0, 1.0, 2.0], [-1.0, -2.0, -1.0])
  let band = integrate_band(s, 0.0, 2.0)
  assert_eq(band.area, -3.0)
  assert_eq(band.positive_area, 0.0)
  assert_eq(band.positive_centroid, None)
  assert_true(
    try {
      ignore(integrate_band(s, 2.0, 1.0))
      false
    } catch {
      Invalid(_) => true
      _ => false
    },
  )
}
