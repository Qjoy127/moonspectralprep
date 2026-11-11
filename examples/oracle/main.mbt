///|
fn main {
  try {
    let x = @prep.regular_axis(0.0, 20.0, 81)
    let y = x.map(fn(t) {
      let peak = (t - 10.0) / 0.7
      5.0 +
      0.1 * t +
      0.02 * t * t +
      9.0 * @math.exp(-peak * peak) +
      0.07 * @math.sin(7.0 * t)
    })
    let weights = Array::makei(81, fn(i) { 0.3 + (i % 7).to_double() / 5.0 })
    let signal = @prep.spectrum(x, y)
    let options = @prep.iteration_options(
      lambda=1000.0,
      max_iterations=100,
      tolerance=0.001,
    )
    let polynomial = @prep.fit_polynomial(x, y, 3)
    let poly = Array::make(81, 0.0)
    for i in 0..<81 {
      poly[i] = polynomial.evaluate(x[i])
    }
    let a = @prep.asls(signal, asymmetry=0.01, options~)
    let b = @prep.arpls(signal, options~)
    let reference = @prep.spectrum(x, x.map(fn(t) { 1.0 + @math.sin(t / 3.0) }))
    let sample = @prep.affine_intensity(reference, 1.8, 0.7)
    let scatter = @prep.scatter_reference(reference).transform(sample)
    let payload = Json::object({
      "x": @json.to_json(x),
      "y": @json.to_json(y),
      "weights": @json.to_json(weights),
      "whittaker": @json.to_json(@prep.whittaker(y, weights, 37.0)),
      "asls": @json.to_json(a.baseline),
      "asls_iterations": Json::number(a.iterations.to_double()),
      "arpls": @json.to_json(b.baseline),
      "arpls_iterations": Json::number(b.iterations.to_double()),
      "snip": @json.to_json(
        @prep.snip(signal, half_window=5, decreasing=false).baseline,
      ),
      "sg_derivative": @json.to_json(
        @prep.local_polynomial(signal, window=9, degree=3, derivative=1).values(),
      ),
      "polynomial": @json.to_json(poly),
      "snv": @json.to_json(@prep.snv(signal).values()),
      "reference": @json.to_json(reference.values()),
      "sample": @json.to_json(sample.values()),
      "msc": @json.to_json(scatter.spectrum.values()),
      "msc_slope": Json::number(scatter.slope),
      "msc_intercept": Json::number(scatter.intercept),
    })
    println(payload.stringify())
  } catch {
    error => {
      println("oracle fixture failed: \{error}")
      panic()
    }
  }
}
