///|
/// Freeze a training reference, reload it, then correct new QA samples.
fn main {
  try {
    let base = @prep.spectrum(@prep.regular_axis(1000.0, 1100.0, 7), [
      0.2, 0.35, 0.8, 1.2, 0.9, 0.5, 0.25,
    ])
    let training = [
      @prep.affine_intensity(base, 0.8, -0.05),
      @prep.affine_intensity(base, 1.2, 0.05),
    ]
    let trained = @prep.fit_scatter(training)
    let frozen = @prep.scatter_model_from_json(trained.to_json())
    let sample = @prep.affine_intensity(base, 1.7, 0.12)
    let result = frozen.transform(sample)
    let corrected = @prep.pipeline([@prep.Scatter(frozen), @prep.Snv]).run(
      sample,
    )
    let statistics = @prep.quality(corrected.spectrum)
    println("synthetic NIR QA; training-only frozen MSC reference")
    println(
      "slope=\{result.slope}; intercept=\{result.intercept}; residual_rms=\{result.residual_rms}",
    )
    println(
      "SNV mean=\{statistics.mean}; sample deviation=\{statistics.deviation}",
    )
    assert_true((result.slope - 1.7).abs() < 1.0e-12)
    assert_true((statistics.deviation - 1.0).abs() < 1.0e-12)
    assert_true(
      @prep.relative_rms(frozen.reference().values(), base.values()) < 1.0e-12,
    )
  } catch {
    error => {
      println("NIR workflow failed: \{error}")
      panic()
    }
  }
}
