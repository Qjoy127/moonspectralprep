///|
// Degree is bounded by eight. Represent coefficients in integer coordinates
// with a shared positive denominator. Only a common polynomial can be
// carried across successive local fits without rounding the samples.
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
  precise? : SampleGrid,
) -> GridPolynomial? {
  let y_exp = match precise {
    Some(g) => g.exponent
    None => grid_exponent(values)
  }
  let value = fn(i : Int32) {
    match precise {
      Some(g) => g.values[i]
      None => grid_integer(values[i], y_exp)
    }
  }
  let c = Array::make(degree + 1, 0N)
  c[0] = value(0)
  let mut denom = 1N
  // A Newton update adds a multiple of the product of previous factors.
  // Build the product only on a mismatch, never for a noisy full spectrum.
  for i in 1..<axis.length() {
    let x = grid_integer(axis[i], x_exp)
    let residual = value(i) * denom - evaluate_grid(c, x)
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
  if precise is Some(g) {
    denom = denom * g.divisor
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
  let (fit, _) = masked_fit(input, selected, degree)
  fit
}

///|
// If the selected background lies on one OD line, a contact can be
// proved in the original transmission domain. No decision here depends
// on the size of a residual. Certify *all* fitted points, including for
// an overdetermined fit; an unrelated peak in the mask invalidates it.
fn continuum_contacts(
  input : Spectrum,
  selected : Array[Bool],
  degree : Int32,
  xe : Int32,
) -> Array[Bool]? {
  guard degree > 0 && input.measured_calibration() is Some(c) else {
    return None
  }
  let (t, _) = optical_grid(c.reference, if c.percent { 100.0 } else { 1.0 }) catch {
    _ => return None
  }
  let mut first = 0
  let mut last = input.length() - 1
  while !selected[first] {
    first += 1
  }
  while !selected[last] {
    last -= 1
  }
  let on_line = fn(i : Int32) {
    if i == first || i == last {
      return true
    }
    if t[first] == t[last] {
      return t[i] == t[first]
    }
    let (a, b, d) = if i < first {
      (i, first, last)
    } else if i > last {
      (first, last, i)
    } else {
      (first, i, last)
    }
    if !((t[a] < t[b] && t[b] < t[d]) || (t[a] > t[b] && t[b] > t[d])) {
      return false
    }
    let x = grid_integer(input.axis[b], xe)
    let l = x - grid_integer(input.axis[a], xe)
    let r = grid_integer(input.axis[d], xe) - x
    // optical_steps also recognizes index-linear sequences; use only
    // physical-coordinate lines for this fit.
    optical_steps(t[a], t[b], t[d], l, r) is Some((p, q)) && p * r == q * l
  }
  for i in (first + 1)..<last {
    if selected[i] && !on_line(i) {
      return None
    }
  }
  Some(Array::makei(input.length(), i => selected[i] || on_line(i)))
}

///|
// The public result owns rounded arrays. A continuing pipeline can also
// consume the exact residuals already computed during subtraction.
fn masked_fit(
  input : Spectrum,
  selected : Array[Bool],
  degree : Int32,
) -> (BaselineResult, SampleGrid?) raise SpectralError {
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
  // Retain the normal validation and QR rank checks. Use the entire query
  // grid for the fit so even unselected, off-knot coordinates are exact.
  ignore(check_design(axis, values, degree))
  let weights = selected.map(fn(v) { if v { 1.0 } else { 0.0 } })
  // A full-rank restriction of an already fitted polynomial recovers
  // that same polynomial, even for a sparse background mask.
  if input.projection is Some(p) && p.coefficients.length() <= degree + 1 {
    return (
      baseline_result(input.values, input.values.copy(), weights, 1, true, 0.0),
      None,
    )
  }
  let xe = grid_exponent(input.axis)
  // Fit and subtract in the same response units. Only divide by the
  // calibration denominator when returning background and residual.
  let grid = input.sample_grid()
  let poly = if input.precise is Some(_) || input.projection is Some(_) {
    let chosen = []
    for i in 0..<selected.length() {
      if selected[i] {
        chosen.push(grid.values[i])
      }
    }
    moment_fit(axis, values, degree, xe, precise={
      ..grid,
      values: chosen,
      divisor: 1N,
    })
  } else {
    fit_grid(axis, values, degree, xe)
  }
  let ye = grid.exponent
  let e = if ye < poly.y_exp { ye } else { poly.y_exp }
  let baseline = Array::make(input.length(), 0.0)
  let residual = Array::make(input.length(), 0.0)
  let divisor = poly.denominator * grid.divisor
  let exact = Array::make(input.length(), 0N)
  let contacts = continuum_contacts(input, selected, degree, xe)
  for i in 0..<input.length() {
    let t = grid_integer(input.axis[i], xe)
    let fitted = evaluate_grid(poly.coefficients, t) << (poly.y_exp - e)
    let measured = (grid.values[i] << (ye - e)) * poly.denominator
    // Round independently: a peak can be smaller than one background ulp.
    if contacts is Some(mask) && mask[i] {
      baseline[i] = input.values[i]
    } else {
      exact[i] = measured - fitted
      baseline[i] = grid_value(fitted, divisor, e)
    }
    residual[i] = grid_value(exact[i], divisor, e)
  }
  let fit = baseline_result(
    input.values,
    baseline,
    weights,
    1,
    true,
    0.0,
    residual~,
  )
  (fit, Some({ values: exact, divisor, exponent: e, }))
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
fn fit_grid(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  xe : Int32,
) -> GridPolynomial raise SpectralError {
  match exact_projection(axis, values, degree, xe) {
    Some(p) => p
    None => moment_fit(axis, values, degree, xe)
  }
}

///|
// An unresolved coefficient cannot be rounded to zero by tolerance: a
// downstream normalization may amplify it. For sensitive results solve the
// small integer moment system exactly. Each leading minor is positive for
// a full-rank Vandermonde matrix. Bareiss division is exact at every step.
fn moment_fit(
  axis : Array[Double],
  values : Array[Double],
  degree : Int32,
  xe : Int32,
  precise? : SampleGrid,
  start~ : Int32 = 0,
) -> GridPolynomial raise SpectralError {
  let ye = match precise {
    Some(g) => g.exponent
    None => grid_exponent(values)
  }
  let moments = Array::make(2 * degree + 1, 0N)
  let target = Array::make(degree + 1, 0N)
  for i in 0..<axis.length() {
    let x = grid_integer(axis[i], xe)
    let y = match precise {
      Some(g) => g.values[start + i]
      None => grid_integer(values[i], ye)
    }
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
  let divisor = match precise {
    Some(g) => g.divisor
    None => 1N
  }
  { coefficients: c, denominator: denominator * divisor, x_exp: xe, y_exp: ye, }
}
