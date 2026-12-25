///|
fn GridPolynomial::differentiate(
  self : GridPolynomial,
  order : Int32,
) -> GridPolynomial {
  let mut c = self.coefficients
  for _ in 0..<order {
    if c.length() == 1 {
      c = [0N]
      break
    }
    c = Array::makei(c.length() - 1, fn(i) {
      c[i + 1] * BigInt::from_int(i + 1)
    })
  }
  { ..self, coefficients: c, y_exp: self.y_exp - order * self.x_exp, }
}

///|
/// Local polynomial smoothing and derivatives on physical coordinates.
/// Uniform grids reproduce Savitzky-Golay mode=interp; irregular grids use
/// an actual local fit. At edges a complete shifted window is fitted.
pub fn local_polynomial(
  input : Spectrum,
  window~ : Int32 = 7,
  degree~ : Int32 = 2,
  derivative~ : Int32 = 0,
) -> Spectrum raise SpectralError {
  if window < 3 || window > 101 || window % 2 == 0 || window > input.length() {
    raise Invalid("local window must be odd, 3..101, and <= sample count")
  }
  if degree < 0 || degree > 8 || degree >= window {
    raise Invalid("local degree must be 0..8 and less than window")
  }
  if derivative < 0 || derivative > degree {
    raise Invalid("derivative exceeds fitted degree")
  }
  let n = input.length()
  // Every window below must still pass QR and rank validation. Only a
  // certified polynomial can replace its numerical projections. Carry it
  // across adjacent local fits to avoid differentiating rounding noise.
  let model = match input.projection {
    Some(p) if p.coefficients.length() <= degree + 1 => input.projection
    _ =>
      exact_projection(
        input.axis,
        input.values,
        degree,
        grid_exponent(input.axis),
      )
  }
  let half = window / 2
  let output = Array::make(n, 0.0)
  let mut start = 0
  // Edge positions share the same complete window. Fit each distinct
  // window once, including when it needs exact moment arithmetic.
  while start + window <= n {
    let x = Array::makei(window, fn(k) { input.axis[start + k] })
    let y = Array::makei(window, fn(k) { input.values[start + k] })
    let fit = fit_checked(x, y, degree, model is None)
    if model is None {
      let left = if start == 0 { 0 } else { start + half }
      let right = if start + window == n { n } else { start + half + 1 }
      for i in left..<right {
        output[i] = fit.evaluate(input.axis[i], derivative~)
      }
    }
    start = start + 1
  }
  guard model is Some(poly) else { return input.with_values(output) }
  if derivative == 0 {
    return input
  }
  let derived = poly.differentiate(derivative)
  if derived.coefficients.length() == 1 {
    output.fill(
      grid_value(derived.coefficients[0], derived.denominator, derived.y_exp),
    )
  } else {
    for i in 0..<n {
      let x = grid_integer(input.axis[i], derived.x_exp)
      output[i] = grid_value(
        evaluate_grid(derived.coefficients, x),
        derived.denominator,
        derived.y_exp,
      )
    }
  }
  let result = input.with_values(output)
  if output.any(fn(y) { y != output[0] }) {
    { ..result, projection: Some(derived), }
  } else {
    result
  }
}

///|
/// Median filter with a shifted complete window at edges.
pub fn median_filter(
  input : Spectrum,
  window~ : Int32 = 5,
) -> Spectrum raise SpectralError {
  if window < 3 || window > 101 || window % 2 == 0 || window > input.length() {
    raise Invalid("median window must be odd, 3..101, and <= sample count")
  }
  let output = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    let mut start = i - window / 2
    if start < 0 {
      start = 0
    }
    if start + window > input.length() {
      start = input.length() - window
    }
    let values = Array::makei(window, fn(j) { input.values[start + j] })
    output[i] = quantile(values, 0.5)
  }
  spectrum(input.axis, output)
}
