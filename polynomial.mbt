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
  match self.exact {
    Some(poly) => poly.differentiate(derivative).at(x)
    None => self.coefficients[0] // degree zero
  }
}

///|
/// Least squares with a centered/scaled QR rank check and exact grid
/// arithmetic. Degree is limited to eight.
pub fn fit_polynomial(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
) -> Polynomial raise SpectralError {
  let (center, scale) = check_design(axis, values, degree)
  if degree == 0 {
    return { coefficients: [mean(values)], center, scale, exact: None, }
  }
  // Well-scaled coefficients can still cancel at a particular query.
  // Keep the fitted polynomial, not just rounded normalized coefficients.
  let xe = grid_exponent([..axis, center, scale])
  let poly = fit_grid(axis, values, degree, xe)
  {
    coefficients: poly.normalized(center, scale, degree),
    center,
    scale,
    exact: Some(poly),
  }
}

///|
fn check_design(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
) -> (Double, Double) raise SpectralError {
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
    return (center, scale)
  }
  let n = values.length()
  let columns = degree + 1
  let basis : Array[Array[Double]] = []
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
    for i in 0..<n {
      column[i] = column[i] / norm
      powers[i] = powers[i] * normalized[i]
    }
    basis.push(column)
  }
  (center, scale)
}
