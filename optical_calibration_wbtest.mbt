///|
test "opposite absorbance offsets leave no normalizable transmission or band" {
  let x = [0.0, 1.0, 2.0, 3.0, 4.0]
  for per in [false, true] {
    let full = if per { 100.0 } else { 1.0 }
    let y = [0.25, 0.75, 0.25, 0.5, 0.25].map(v => v * full)
    for d in [0.125, 0.25, 0.1, 0.3, 1.25] {
      let steps = [
        Absorbance(per),
        Affine(1.0, d),
        Affine(1.0, -d),
        Transmittance(per),
      ]
      let blank = spectrum(x, Array::make(5, full))
      expect_degenerate(blank, [..steps, Affine(1.0, -full), UnitVector])
      let p = pipeline(steps)
      for q in [p, pipeline_from_json(@json.parse(p.to_json().stringify()))] {
        let t = q.run(spectrum(x, y)).spectrum
        let diff = t.subtract_baseline(y)
        assert_eq(diff.values(), Array::make(5, 0.0))
        expect_degenerate(diff, [RangeNormalize])
        assert_eq(integrate_band(diff, 0.0, 2.0, remove_chord=true).area, 0.0)
        assert_eq(integrate_band(diff, 2.0, 4.0, remove_chord=true).area, 0.0)
      }
    }
  }
}

///|
test "split decimal attenuation preserves one-ulp peaks and rejects a blank" {
  for n in [1, 2, 4, 8] {
    let ops = [Absorbance(true)]
    for _ in 0..<n {
      ops.push(Affine(1.0, 1.0 / n.to_double()))
    }
    ops.push(Transmittance(true))
    let p = pipeline_from_json(@json.parse(pipeline(ops).to_json().stringify()))
    for extra in [0.0, 1.4210854715202004e-14, 0.001] {
      let y = [25.0, 75.0 + extra, 25.0, 50.0, 25.0]
      let t = p.run(spectrum(regular_axis(0.0, 4.0, 5), y)).spectrum
      let diff = t.subtract_baseline([2.5, 7.5, 2.5, 5.0, 2.5])
      if extra == 0.0 {
        expect_degenerate(diff, [RangeNormalize])
        expect_degenerate(diff, [UnitVector])
      } else {
        let expected = [0.0, 1.0, 0.0, 0.0, 0.0]
        assert_eq(range_normalize(diff).values(), expected)
        assert_eq(unit_vector(diff).values(), expected)
      }
    }
  }
}

///|
test "affine composition survives optical round trips and channel selection" {
  let x = regular_axis(0.0, 4.0, 5)
  let y = [0.125, 0.75, 0.25, 0.5, 0.25]
  let a = absorbance(spectrum(x, y))
  for d in [0.125, 0.3] {
    let b = affine_intensity(a, 2.0, d)
    let c = absorbance(transmittance(b, percent=true), percent=true)
    for mid in [b, c] {
      let selected = resample(mid, [1.0, 2.0, 4.0])
      let t = transmittance(affine_intensity(selected, 0.5, -d / 2.0))
      expect_degenerate(t.subtract_baseline([0.75, 0.25, 0.25]), [UnitVector])
      let median = median_filter(mid, window=3)
      let smooth = transmittance(affine_intensity(median, 0.5, -d / 2.0))
      let reference = median_filter(spectrum(x, y), window=3)
      expect_degenerate(smooth.subtract_baseline(reference.values()), [
        UnitVector,
      ])
    }
  }
}

///|
test "interpolated absorbance cancels an offset on original and new knots" {
  let a = absorbance(spectrum([0.0, 1.0, 2.0], [1.0, 0.25, 1.0]))
  let shifted = affine_intensity(a, 1.0, 0.125)
  let finer = resample(shifted, regular_axis(0.0, 2.0, 5))
  let t = transmittance(affine_intensity(finer, 1.0, -0.125))
  expect_degenerate(t.subtract_baseline([1.0, 0.5, 0.25, 0.5, 1.0]), [
    UnitVector,
  ])
}

///|
test "a decimal transmission gain between absorbance offsets is one calibration" {
  let t = spectrum([0.0, 1.0, 2.0], [25.0, 50.0, 75.0])
  let u = pipeline([
      Absorbance(true),
      Affine(1.0, 0.125),
      Transmittance(true),
      Affine(0.1, 0.0),
      Absorbance(true),
      Affine(1.0, -0.125),
      Transmittance(true),
    ]).run(t).spectrum
  expect_degenerate(u.subtract_baseline([2.5, 5.0, 7.5]), [UnitVector])
}

///|
test "a near-full synthesized transmission retains a real sub-ulp deficit" {
  let s = spectrum([0.0, 1.0, 2.0], [0.0, 1.0e-19, 0.0])
  let t = pipeline([
      Transmittance(true),
      Absorbance(true),
      Affine(1.0, 1.0),
      Transmittance(true),
      Affine(1.0, -10.0),
      UnitVector,
    ]).run(s).spectrum
  assert_eq(t.values(), [0.0, -1.0, 0.0])
}

///|
test "fractional offsets commute with a common nondecimal transmission gain" {
  let blank = spectrum([0.0, 1.0, 2.0], [0.25, 0.375, 0.5])
  for k in [2.0, 0.5, 1.5] {
    let ops = [
      Absorbance(false),
      Affine(1.0, 0.125),
      Transmittance(false),
      Affine(k, 0.0),
      Absorbance(false),
      Affine(1.0, -0.125),
      Transmittance(false),
    ]
    let q = pipeline_from_json(@json.parse(pipeline(ops).to_json().stringify()))
    let t = q.run(blank).spectrum
    expect_degenerate(t.subtract_baseline(blank.values().map(v => v * k)), [
      UnitVector,
    ])
  }
}
