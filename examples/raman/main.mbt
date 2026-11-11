///|
/// Reproducible synthetic Raman fluorescence removal and band quantification.
fn main {
  try {
    let x = @prep.regular_axis(200.0, 1800.0, 401)
    let y = x.map(fn(v) {
      let first = (v - 800.0) / 28.0
      let second = (v - 1200.0) / 35.0
      8.0 +
      0.002 * v +
      0.000002 * v * v +
      12.0 * @math.exp(-0.5 * first * first) +
      7.0 * @math.exp(-0.5 * second * second)
    })
    let measured = @prep.spectrum(x, y)
    let flow = @prep.pipeline([
      @prep.Asls(
        0.001,
        @prep.iteration_options(lambda=10000.0, max_iterations=100),
      ),
      @prep.LocalPolynomial(7, 2, 0),
    ])
    let processed = flow.run(measured)
    let first = @prep.integrate_band(
      processed.spectrum,
      700.0,
      900.0,
      remove_chord=true,
    )
    let second = @prep.integrate_band(
      processed.spectrum,
      1080.0,
      1320.0,
      remove_chord=true,
    )
    println("synthetic Raman; axis cm^-1; area intensity*cm^-1")
    println(
      "band1=\{first.area}; band2=\{second.area}; ratio=\{@prep.band_ratio(first, second)}",
    )
    println(
      "steps=\{processed.trace.length()}; converged=\{(processed.trace[0].converged == Some(true))}",
    )
    assert_true(first.area > 700.0 && first.area < 900.0)
    assert_true(second.area > 500.0 && second.area < 700.0)
  } catch {
    error => {
      println("Raman workflow failed: \{error}")
      panic()
    }
  }
}
