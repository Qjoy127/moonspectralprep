///|
test "batch scatter retains failures and training reference remains frozen" {
  let base = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 1.0])
  let other = affine_intensity(base, 1.0, 2.0)
  let summary = summarize_batch([base, other])
  assert_eq(summary.mean_spectrum.values()[1], 4.0)
  assert_true((summary.sample_deviations[0] - 2.0.sqrt()).abs() < 1.0e-12)
  let outcomes = scatter_batch(fit_scatter([base]), [
    other,
    spectrum(base.axis(), [2.0, 2.0, 2.0]),
    base,
  ])
  assert_eq(outcomes.length(), 3)
  match outcomes[0] {
    Corrected(index, _) => assert_eq(index, 0)
    _ => fail("expected first success")
  }
  match outcomes[1] {
    Rejected(index, _) => assert_eq(index, 1)
    _ => fail("expected explicit failure")
  }
  match outcomes[2] {
    Corrected(index, _) => assert_eq(index, 2)
    _ => fail("expected last success")
  }
}

///|
test "batch moments use identical unrounded samples after alignment and large offsets" {
  let b = 9007199254740992.0
  let x = [0.0, 4.0, 8.0]
  let a = spectrum(x, [b, b + 2.0, b + 4.0])
  let c = spectrum(x, [b, b, b + 4.0])
  let aligned = align_batch([a, c], [0.0, 2.0, 8.0])
  let first = spectrum(x, [b, b + 2.0, b])
  let second = spectrum(x, [b, b, b])
  for list in [[first, second], [second, first]] {
    let s = summarize_batch(list)
    for m in [s.mean_spectrum, channel_means(list)] {
      assert_eq(affine_intensity(m, 1.0, -b).values(), [0.0, 1.0, 0.0])
      assert_eq(integrate_band(m, 0.0, 8.0, remove_chord=true).area, 4.0)
    }
  }
  for list in [aligned, [aligned[1], aligned[0]]] {
    let s = summarize_batch(list)
    assert_eq(affine_intensity(s.mean_spectrum, 1.0, -b).values(), [
      0.0, 0.5, 4.0,
    ])
    assert_eq(s.sample_deviations, [0.0, 0.5.sqrt(), 0.0])
  }
  let tiny = 1UL.reinterpret_as_double()
  let z = spectrum(x, [1.0e100, 0.0, tiny])
  let u = spectrum(x, [-1.0e100, tiny, 0.0])
  let d = summarize_batch([z, u]).sample_deviations
  assert_true((d[0] / 1.0e100 - 2.0.sqrt()).abs() < 1.0e-14)
  assert_eq(d[1], tiny)
  assert_eq(d[2], tiny)
}

///|
test "averaging absorbance retains exact geometric transmission and real deviations" {
  let x = [450.0, 500.0, 550.0]
  let a = absorbance(spectrum(x, [15.0, 20.0, 25.0]), percent=true)
  let b = absorbance(spectrum(x, [60.0, 80.0, 100.0]), percent=true)
  let c = absorbance(spectrum(x, [30.0, 40.0, 50.0]), percent=true)
  let d = absorbance(spectrum(x, [9.0, 16.0, 25.0]), percent=true)
  let blank = absorbance(spectrum(x, [1.0, 1.0, 1.0]))
  for
    batch in [
      [a, b],
      [b, a],
      [c, c],
      [d, blank],
      [a, c, b],
      [d, d, blank, blank],
      Array::make(256, c),
    ] {
    let m = summarize_batch(batch).mean_spectrum
    let t = transmittance(m, percent=true)
    let dark = affine_intensity(t, 1.0, -30.0)
    assert_eq(dark.values(), [0.0, 10.0, 20.0])
    assert_eq(integrate_band(t, 450.0, 550.0, remove_chord=true).area, 0.0)
    assert_true(
      try {
        ignore(absorbance(dark, percent=true))
        false
      } catch {
        Invalid(_) => true
        e => raise e
      },
    )
  }
  let hi = (15.0.reinterpret_as_uint64() + 1UL).reinterpret_as_double()
  let weak = absorbance(spectrum(x, [hi, 20.0, 25.0]), percent=true)
  let m = summarize_batch([weak, b]).mean_spectrum
  let t = transmittance(m, percent=true)
  let dark = affine_intensity(t, 1.0, -30.0)
  assert_true(dark.values()[0] > 0.0)
  assert_true(absorbance(dark, percent=true).values()[0] < 18.0)
  assert_true(integrate_band(t, 450.0, 550.0, remove_chord=true).area < 0.0)
}

///|
test "geometric batch means allow negative individual residuals" {
  let x = regular_axis(400.0, 450.0, 6)
  let p = pipeline([
    Absorbance(true),
    PolynomialBaseline([false, false, false, false, true, true], 0),
  ])
  let a = p.run(spectrum(x, [7.5, 10.0, 12.5, 50.625, 50.0, 50.0])).spectrum
  let b = p.run(spectrum(x, [30.0, 40.0, 50.0, 40.0, 50.0, 50.0])).spectrum
  for batch in [[a, b], [b, a]] {
    let avg = summarize_batch(batch).mean_spectrum
    let t = transmittance(avg, percent=true)
    assert_eq(affine_intensity(t, 1.0, -30.0).values(), [
      0.0, 10.0, 20.0, 60.0, 70.0, 70.0,
    ])
  }
  let m = summarize_batch([a, a]).mean_spectrum
  assert_true(
    try {
      ignore(transmittance(m))
      false
    } catch {
      Invalid(_) => true
      e => raise e
    },
  )
  assert_eq(
    affine_intensity(
      transmittance(crop(m, 400.0, 420.0), percent=true),
      1.0,
      -15.0,
    ).values(),
    [0.0, 5.0, 10.0],
  )
}
