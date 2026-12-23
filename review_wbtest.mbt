///|
test "solver and objective agree at both weight bounds" {
  let values = [1.0, 2.0, 3.0]
  for weight in [1.0e-9, 1.0e-8, 1.0e8, 1.0e9] {
    let weights = [weight, 1.0, 1.0]
    let expected = weight >= 1.0e-8 && weight <= 1.0e8
    let solved = try {
      ignore(whittaker(values, weights, 1.0))
      true
    } catch {
      Invalid(_) => false
      err => raise err
    }
    let evaluated = try {
      ignore(whittaker_objective(values, values, weights, 1.0))
      true
    } catch {
      Invalid(_) => false
      err => raise err
    }
    assert_eq(solved, expected)
    assert_eq(evaluated, expected)
  }
}

///|
test "positive slivers survive moving the origin and reversing the slope" {
  for origin in [0.0, 1.0e12] {
    let axis = [origin, origin + 1.0, origin + 2.0]
    for samples in [[-100000.0, 1.0, 0.0], [1.0, -100000.0, 0.0]] {
      let band = integrate_band(spectrum(axis, samples), origin, origin + 1.0)
      assert_true((band.positive_area * 200002.0 - 1.0).abs() < 1.0e-14)
      let expected = if samples[0] > 0.0 {
        origin + 1.0 / 300003.0
      } else {
        origin + 1.0 - 1.0 / 300003.0
      }
      match band.positive_centroid {
        Some(position) => assert_true((position - expected).abs() <= 1.0e-14)
        None => fail("lost centroid")
      }
    }
  }
}

///|
test "relative RMS and stable statistics preserve nonzero contributions" {
  assert_eq(relative_rms([2.0e-120], [1.0e-120]), 1.0)
  assert_eq(relative_rms([3.0], [0.0]), 3.0)
  assert_eq(stable_sum([1.0e16, 1.0, -1.0e16]), 1.0)
  assert_eq(stable_sum([-1.0e16, 1.0, 1.0e16]), 1.0)
  assert_eq(sample_deviation([0.1, 0.1, 0.1]), 0.0)
  assert_eq(relative_rms([1.0e100], [-1.0e100]), 2.0)
  let extreme = quality(spectrum([0.0, 1.0, 2.0], [1.0e100, -1.0e100, 1.0e100]))
  assert_eq(extreme.curvature_rms, 4.0e100)
}

///|
test "tiny spectral angles and opposite unit directions" {
  let axis = [0.0, 1.0, 2.0]
  let first = spectrum(axis, [1.0, 0.0, 0.0])
  let near = spectrum(axis, [1.0, 1.0e-10, 0.0])
  assert_true((spectral_angle(first, near) - 1.0e-10).abs() < 1.0e-22)
  assert_eq(spectral_angle(first, first), 0.0)
  assert_true(
    (spectral_angle(first, affine_intensity(first, -1.0, 0.0)) -
    3.141592653589793).abs() <
    1.0e-14,
  )
}

///|
test "batch and frozen calibration retain sub-square-scale signals" {
  let axis = [0.0, 1.0, 2.0]
  let first = spectrum(axis, [1.0e-180, 2.0e-180, 3.0e-180])
  let second = affine_intensity(first, 3.0, 0.0)
  let batch = summarize_batch([first, second])
  assert_true(
    (batch.sample_deviations[0] * 1.0e180 - 2.0.sqrt()).abs() < 1.0e-14,
  )
  let frozen = scatter_reference(first)
  let restored = scatter_model_from_json(
    @json.parse(frozen.to_json().stringify()),
  )
  let corrected = restored.transform(second)
  assert_true((corrected.slope - 3.0).abs() < 1.0e-14)
  assert_true(
    relative_rms(corrected.spectrum.values(), first.values()) < 1.0e-14,
  )
}

///|
test "arpls preserves fitted shape across intensity units" {
  let axis = regular_axis(0.0, 6.0, 7)
  let peak = spectrum(axis, [0.0, 1.0, 0.0, 8.0, 0.0, 0.5, 0.0])
  let normal = arpls(peak)
  let small = arpls(affine_intensity(peak, 1.0e-12, 0.0))
  assert_eq(small.iterations, normal.iterations)
  assert_eq(small.converged, normal.converged)
  assert_true(
    (small.corrected[3] * 1.0e12 - normal.corrected[3]).abs() < 1.0e-8,
  )
  assert_true(arpls(spectrum(axis, Array::make(7, 0.0))).converged)
}

///|
test "batch and pipeline limits apply before downsampling or copying" {
  let big = spectrum(regular_axis(0.0, 2.0, 65536), Array::make(65536, 1.0))
  let axis = [0.0, 1.0, 2.0]
  assert_eq(align_batch(Array::make(16, big), axis).length(), 16)
  assert_true(
    try {
      ignore(align_batch(Array::make(17, big), axis))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
  for
    step in [
      Resample(Array::make(65537, 0.0)),
      PolynomialBaseline(Array::make(65537, true), 0),
    ] {
    assert_true(
      try {
        ignore(pipeline([step]))
        false
      } catch {
        Budget(_) => true
        _ => false
      },
    )
  }
}

///|
test "pipeline schema preserves all step arguments and policy through text" {
  let axis = [0.0, 1.0, 2.0, 3.0, 4.0]
  let reference = spectrum(axis, [1.0, 2.0, 5.0, 4.0, 3.0])
  let model = scatter_reference(reference)
  let options = iteration_options(
    lambda=37.0,
    max_iterations=7,
    tolerance=0.0001,
  )
  let mask = [true, true, false, true, true]
  let steps = [
    Asls(0.02, options),
    Arpls(options),
    Snip(2, true, false),
    PolynomialBaseline(mask, 2),
    LocalPolynomial(5, 3, 1),
    Median(3),
    Snv,
    UnitVector,
    RangeNormalize,
    Scatter(model),
    Affine(-2.0, 3.0),
    Crop(0.5, 3.5),
    Resample(axis),
    Absorbance(true),
    Transmittance(false),
  ]
  let flow = pipeline(steps, maximum_work=123456.0, require_convergence=false)
  let text = flow.to_json().stringify()
  mask[0] = false
  axis[0] = -100.0
  assert_eq(flow.to_json().stringify(), text)
  let restored = pipeline_from_json(@json.parse(text))
  assert_eq(restored.to_json().stringify(), text)
  let runnable = pipeline([
    Scatter(model),
    Crop(0.0, 4.0),
    LocalPolynomial(3, 2, 1),
    Snv,
  ])
  let sample = affine_intensity(reference, 1.7, 0.12)
  let replay = pipeline_from_json(@json.parse(runnable.to_json().stringify()))
  assert_eq(
    replay.run(sample).to_json().stringify(),
    runnable.run(sample).to_json().stringify(),
  )
  let capped = pipeline([Snv], maximum_work=1.0)
  assert_true(
    try {
      ignore(pipeline_from_json(capped.to_json()).run(sample))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
  let permissive = pipeline(
    [Asls(0.01, iteration_options(max_iterations=1))],
    require_convergence=false,
  )
  assert_eq(
    pipeline_from_json(permissive.to_json()).run(sample).trace[0].converged,
    Some(false),
  )
}

///|
test "pipeline decoder rejects lossy coercion invalid structure and oversized lists" {
  for
    step in [
      "[\"median\",3.5]", "[\"median\",4]", "[\"median\",4294967299]", "[\"snv\",1]",
      "[\"no_such_step\"]", "[\"transmittance\",1]", "[\"resample\",[0,0,2]]", "[\"local_polynomial\",3,2,3]",
      "[\"arpls\",100,1.5,0.1]", "[\"msc\",{}]",
    ] {
    let config = @json.parse(
      "{\"schema\":1,\"maximum_work\":1000,\"require_convergence\":true,\"steps\":[" +
      step +
      "]}",
    )
    assert_true(
      try {
        ignore(pipeline_from_json(config))
        false
      } catch {
        Invalid(_) => true
        _ => false
      },
    )
  }
  let too_many = Json::object({
    "schema": Json::number(1.0),
    "maximum_work": Json::number(1000.0),
    "require_convergence": Json::boolean(true),
    "steps": Json::array(Array::make(33, Json::array([Json::string("snv")]))),
  })
  assert_true(
    try {
      ignore(pipeline_from_json(too_many))
      false
    } catch {
      Budget(_) => true
      _ => false
    },
  )
}
