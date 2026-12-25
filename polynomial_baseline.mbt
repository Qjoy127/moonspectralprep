///|
// Degree is bounded by eight. Represent coefficients in integer coordinates
// with a shared positive denominator. Only an exact interpolation of all
// selected points can be carried between derivative stages.
priv struct GridPolynomial {
  coefficients : Array[BigInt]
  denominator : BigInt
  x_exp : Int32
  y_exp : Int32
}

///|
fn evaluate_grid(c : Array[BigInt], x : BigInt) -> BigInt {
  let mut value = c[c.length() - 1]
  for i in 1..<c.length() {
    value = value * x + c[c.length() - 1 - i]
  }
  value
}

///|
fn exact_projection(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  x_exp : Int32,
) -> GridPolynomial? {
  let y_exp = grid_exponent(values)
  let c = Array::make(degree + 1, 0N)
  c[0] = grid_integer(values[0], y_exp)
  let mut denom = 1N
  // A Newton update adds a multiple of the product of previous factors.
  // Build the product only on a mismatch, never for a noisy full spectrum.
  for i in 1..<axis.length() {
    let x = grid_integer(axis[i], x_exp)
    let residual = grid_integer(values[i], y_exp) * denom - evaluate_grid(c, x)
    if residual.is_zero() {
      continue
    }
    if i > degree {
      return None
    }
    let basis = Array::make(i + 1, 0N)
    basis[0] = 1N
    for j in 0..<i {
      let knot = grid_integer(axis[j], x_exp)
      for k in 0..<(j + 1) {
        let t = j + 1 - k
        basis[t] = basis[t - 1] - knot * basis[t]
      }
      basis[0] = -knot * basis[0]
    }
    let weight = evaluate_grid(basis, x)
    for j in 0..<=i {
      c[j] = c[j] * weight + residual * basis[j]
    }
    denom = denom * weight
  }
  while c.length() > 1 && c[c.length() - 1].is_zero() {
    ignore(c.pop())
  }
  Some({ coefficients: c, denominator: denom, x_exp, y_exp, })
}

///|
// Evaluate even between grid knots: refine the coordinate unit as needed
// rather than snapping a query to the scale of the training coordinates.
fn GridPolynomial::at(
  self : GridPolynomial,
  x : Double,
) -> Double raise SpectralError {
  let power = grid_exponent([x])
  let e = if power < self.x_exp { power } else { self.x_exp }
  let unit = self.x_exp - e
  let t = grid_integer(x, e)
  let c = self.coefficients
  let mut result = c[c.length() - 1]
  for i in 1..<c.length() {
    result = result * t + (c[c.length() - 1 - i] << (unit * i))
  }
  grid_value(result, self.denominator, self.y_exp - unit * (c.length() - 1))
}

///|
// The normalized coefficient of t^k is p^(k)(center) * scale^k / k!.
fn GridPolynomial::normalized(
  self : GridPolynomial,
  center : Double,
  scale : Double,
  degree : Int32,
) -> Array[Double] raise SpectralError {
  let x = grid_integer(center, self.x_exp)
  let step = grid_integer(scale, self.x_exp)
  let mut factor = 1N
  let mut divisor = self.denominator
  let mut poly = self
  let coefficients = Array::make(degree + 1, 0.0)
  for i in 0..<self.coefficients.length() {
    coefficients[i] = grid_value(
      evaluate_grid(poly.coefficients, x) * factor,
      divisor,
      self.y_exp,
    )
    poly = poly.differentiate(1)
    factor = factor * step
    divisor = divisor * BigInt::from_int(i + 1)
  }
  coefficients
}

///|
/// Fit only user-selected background samples, then evaluate across all peaks.
/// True means include. No implicit automatic peak exclusion is performed.
pub fn masked_polynomial_baseline(
  input : Spectrum,
  selected : Array[Bool],
  degree~ : Int32 = 2,
) -> BaselineResult raise SpectralError {
  if selected.length() != input.length() {
    raise Invalid("background mask length differs")
  }
  let axis : Array[Double] = []
  let values : Array[Double] = []
  for i in 0..<input.length() {
    if selected[i] {
      axis.push(input.axis[i])
      values.push(input.values[i])
    }
  }
  let fit = fit_polynomial(axis, values, degree)
  let baseline = Array::make(input.length(), 0.0)
  for i in 0..<input.length() {
    baseline[i] = fit.evaluate(input.axis[i])
  }
  let weights = selected.map(fn(v) { if v { 1.0 } else { 0.0 } })
  baseline_result(input.values, baseline, weights, 1, true, 0.0)
}

///|
/// Build a mask by including closed physical-coordinate intervals.
/// The union is evaluated once; overlapping intervals never duplicate points.
pub fn interval_mask(
  input : Spectrum,
  intervals : Array[(Double, Double)],
) -> Array[Bool] raise SpectralError {
  if intervals.length() == 0 || intervals.length() > 256 {
    raise Budget("need 1..256 mask intervals")
  }
  let mask = Array::make(input.length(), false)
  for interval in intervals {
    let (left, right) = interval
    finite(left, "mask left")
    finite(right, "mask right")
    if left > right {
      raise Invalid("mask interval is reversed")
    }
    for i in 0..<input.length() {
      if input.axis[i] >= left && input.axis[i] <= right {
        mask[i] = true
      }
    }
  }
  mask
}

///|
// An unresolved coefficient cannot be rounded to zero by tolerance: a
// downstream normalization may amplify it. On that path only, solve the
// small integer moment system exactly. Each leading minor is positive for
// a full-rank Vandermonde matrix. Bareiss division is exact at every step.
fn moment_fit(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  xe : Int32,
) -> GridPolynomial raise SpectralError {
  let ye = grid_exponent(values)
  let moments = Array::make(2 * degree + 1, 0N)
  let target = Array::make(degree + 1, 0N)
  for i in 0..<axis.length() {
    let x = grid_integer(axis[i], xe)
    let y = grid_integer(values[i], ye)
    let mut power = 1N
    for j in 0..<moments.length() {
      moments[j] = moments[j] + power
      if j <= degree {
        target[j] = target[j] + power * y
      }
      power = power * x
    }
  }
  let m = Array::makei(degree + 1, fn(i) {
    Array::makei(degree + 1, fn(j) { moments[i + j] })
  })
  let mut last = 1N
  for k in 0..<degree {
    let pivot = m[k][k]
    if pivot <= 0N {
      raise Numerical("singular polynomial moments")
    }
    for i in (k + 1)..<=degree {
      for j in (k + 1)..<=degree {
        m[i][j] = (pivot * m[i][j] - m[i][k] * m[k][j]) / last
      }
      target[i] = (pivot * target[i] - m[i][k] * target[k]) / last
    }
    last = pivot
  }
  let denominator = m[degree][degree]
  if denominator <= 0N {
    raise Numerical("singular polynomial moments")
  }
  let c = Array::make(degree + 1, 0N)
  for r in 0..<=degree {
    let i = degree - r
    let mut v = target[i] * denominator
    for j in (i + 1)..<=degree {
      v = v - m[i][j] * c[j]
    }
    c[i] = v / m[i][i]
  }
  while c.length() > 1 && c[c.length() - 1].is_zero() {
    ignore(c.pop())
  }
  { coefficients: c, denominator, x_exp: xe, y_exp: ye, }
}
