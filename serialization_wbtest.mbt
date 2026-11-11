///|
test "versioned JSON roundtrip and schema rejection" {
  let s = spectrum([0.0, 1.0, 2.0], [1.0, 3.0, 1.0])
  let loaded = parse_spectrum(s.to_json().stringify())
  assert_eq(relative_rms(loaded.values(), s.values()), 0.0)
  let model = scatter_model_from_json(fit_scatter([s]).to_json())
  assert_true(model.transform(s).residual_rms < 1.0e-14)
  let report = pipeline([Snv]).run(s).to_json()
  assert_true(report is Json::Object(_))
  for
    text in [
      "{}", "{\"schema\":2,\"axis\":[0,1,2],\"values\":[1,2,3]}", "{\"schema\":1,\"axis\":[0,0,2],\"values\":[1,2,3]}",
      "[]", "not-json",
    ] {
    assert_true(
      try {
        ignore(parse_spectrum(text))
        false
      } catch {
        Invalid(_) => true
        _ => false
      },
    )
  }
}
