///|
/// Polynomial coefficients refer to t=(x-center)/scale; arrays stay private.
pub struct Polynomial {
  priv coefficients : Array[Double]
  priv exact : GridPolynomial?
  center : Double
  scale : Double
}

///|
pub fn Polynomial::coefficients(self : Polynomial) -> Array[Double] {
  self.coefficients.copy()
}

///|
pub fn Polynomial::center(self : Polynomial) -> Double {
  self.center
}

///|
pub fn Polynomial::scale(self : Polynomial) -> Double {
  self.scale
}

///|
pub fn Polynomial::degree(self : Polynomial) -> Int32 {
  self.coefficients.length() - 1
}

///|
/// Evaluate a physical-coordinate derivative (order 0 returns fitted value).
pub fn Polynomial::evaluate(
  self : Polynomial,
  x : Double,
  derivative~ : Int32 = 0,
) -> Double raise SpectralError {
  finite(x, "evaluation coordinate")
  if derivative < 0 || derivative > 8 {
    raise Invalid("derivative order must lie in [0,8]")
  }
  if derivative > self.degree() {
    return 0.0
  }
  if self.degree() == 0 {
    return self.coefficients[0]
  }
  if self.exact is Some(poly) {
    return poly.differentiate(derivative).at(x)
  }
  let t = (x - self.center) / self.scale
  let mut value = 0.0
  for offset in 0..<(self.coefficients.length() - derivative) {
    let i = self.degree() - offset
    let mut factor = 1.0
    for j in 0..<derivative {
      factor = factor * (i - j).to_double()
    }
    value = value * t + self.coefficients[i] * factor
  }
  // Scale the complete derivative, not an isolated inverse power. The
  // latter can overflow even for an exactly zero physical derivative.
  for _ in 0..<derivative {
    value = value / self.scale
  }
  checked_result(value, "polynomial evaluation")
}

///|
/// Least squares via twice-orthogonalized modified Gram-Schmidt, on a
/// centered/scaled Vandermonde basis. Degree is limited to eight.
pub fn fit_polynomial(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
) -> Polynomial raise SpectralError {
  fit_checked(axis, values, degree, true)
}

///|
fn fit_checked(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  certify : Bool,
) -> Polynomial raise SpectralError {
  validate_values(values, 2)
  if axis.length() != values.length() {
    raise Invalid("polynomial lengths differ")
  }
  if degree < 0 || degree > 8 || degree >= values.length() {
    raise Invalid(
      "polynomial degree must be 0..8 and less than selected samples",
    )
  }
  for i in 0..<axis.length() {
    finite(axis[i], "polynomial coordinate")
    if i > 0 && axis[i] <= axis[i - 1] {
      raise Invalid("polynomial axis must increase")
    }
  }
  let span = checked_result(axis[axis.length() - 1] - axis[0], "axis span")
  let scale = if span / 2.0 == 0.0 { span } else { span / 2.0 }
  let center = axis[0] + scale
  if degree == 0 {
    // Subtracting and then restoring the first sample can discard a
    // representable mean when large, opposite intensities cancel.
    return { coefficients: [mean(values)], center, scale, exact: None, }
  }
  let n = values.length()
  let columns = degree + 1
  let basis : Array[Array[Double]] = []
  let upper = Array::makei(columns, fn(_) { Array::make(columns, 0.0) })
  // Subtract the part of the response already in the design space, then
  // restore it only in its own coefficients. Keep the QR rank checks.
  let offset = values[0]
  let candidate = (values[n - 1] - offset) / span
  let slope = if !candidate.is_inf() { candidate } else { 0.0 }
  let adjusted = Array::makei(n, fn(i) {
    values[i] - offset - slope * (axis[i] - axis[0])
  })
  let projected = Array::make(columns, 0.0)
  let normalized = axis.map(fn(x) { (x - center) / scale })
  let powers = Array::make(n, 1.0)
  for j in 0..<columns {
    let column = powers.copy()
    // Reorthogonalization is needed near the high-degree budget.
    for _pass in 0..<2 {
      for k in 0..<j {
        let mut projection = 0.0
        for i in 0..<n {
          projection = projection + column[i] * basis[k][i]
        }
        upper[k][j] = upper[k][j] + projection
        for i in 0..<n {
          column[i] = column[i] - projection * basis[k][i]
        }
      }
    }
    let mut squared = 0.0
    for v in column {
      squared = squared + v * v
    }
    let norm = squared.sqrt()
    if norm <= 1.0e-12 * n.to_double().sqrt() {
      raise Numerical("polynomial design matrix is rank deficient")
    }
    upper[j][j] = norm
    let mut response = 0.0
    for i in 0..<n {
      column[i] = column[i] / norm
      response = response + column[i] * adjusted[i]
      powers[i] = powers[i] * normalized[i]
    }
    projected[j] = response
    basis.push(column)
  }
  // Still enforce every QR rank check. For a certified fit, expose the
  // same polynomial from both the coefficient and evaluation APIs.
  if certify {
    let e = grid_exponent([..axis, center, scale])
    if exact_projection(axis, values, degree, e) is Some(poly) {
      return {
        coefficients: poly.normalized(center, scale, degree),
        center,
        scale,
        exact: Some(poly),
      }
    }
  }
  let coefficients = Array::make(columns, 0.0)
  for reverse in 0..<columns {
    let i = columns - reverse - 1
    let mut rhs = projected[i]
    for j in (i + 1)..<columns {
      rhs = rhs - upper[i][j] * coefficients[j]
    }
    coefficients[i] = checked_result(
      rhs / upper[i][i],
      "polynomial coefficient",
    )
  }
  coefficients[0] = checked_result(
    coefficients[0] + (offset + slope * (center - axis[0])),
    "polynomial intercept",
  )
  coefficients[1] = checked_result(
    coefficients[1] + slope * scale,
    "polynomial slope",
  )
  if certify {
    let peak = max_abs(values)
    // This threshold selects the solver, never the value or sign of a
    // coefficient. In particular a real one-ulp asymmetry must survive.
    if peak < 1.0e-250 ||
      scale < 1.0e-250 ||
      coefficients.any(fn(c) { c.abs() <= peak * 1.0e-9 }) {
      let poly = moment_fit(
        axis,
        values,
        degree,
        grid_exponent([..axis, center, scale]),
      )
      return {
        coefficients: poly.normalized(center, scale, degree),
        center,
        scale,
        exact: Some(poly),
      }
    }
  }
  { coefficients, center, scale, exact: None, }
}
