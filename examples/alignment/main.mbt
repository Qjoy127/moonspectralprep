///|
/// Two measured grids become a common QA batch with explicit interpolation.
fn main {
  try {
    let first = @prep.spectrum([400.0, 410.0, 425.0, 440.0, 460.0], [
      1.0, 2.0, 4.0, 3.0, 1.0,
    ])
    let second = @prep.spectrum([398.0, 412.0, 428.0, 445.0, 462.0], [
      1.1, 2.2, 4.1, 2.9, 0.9,
    ])
    let common = @prep.regular_axis(405.0, 455.0, 11)
    let aligned = @prep.align_batch([first, second], common)
    let batch = @prep.summarize_batch(aligned)
    let flow = @prep.pipeline([
      @prep.Crop(410.0, 450.0),
      @prep.LocalPolynomial(5, 2, 1),
    ])
    let a = flow.run(batch.mean_spectrum)
    let config = flow.to_json()
    let b = @prep.pipeline_from_json(config).run(batch.mean_spectrum)
    assert_eq(@prep.relative_rms(a.spectrum.values(), b.spectrum.values()), 0.0)
    assert_true(@prep.is_uniform_axis(batch.mean_spectrum))
    println("synthetic instrument alignment; axis nm; derivative intensity/nm")
    println(
      "batch=\{batch.count}; aligned points=\{batch.mean_spectrum.length()}; derivative points=\{a.spectrum.length()}",
    )
    println(config.stringify())
    println(a.to_json().stringify())
  } catch {
    error => {
      println("alignment workflow failed: \{error}")
      panic()
    }
  }
}
