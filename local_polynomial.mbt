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
// All candidate windows share the same x grid. Compare the physical
// coefficients exactly, regardless of response units and determinants.
fn same_projection(a : GridPolynomial, b : GridPolynomial) -> Bool {
  if a.coefficients.length() != b.coefficients.length() ||
    (a.coefficients.length() > 1 && a.x_exp != b.x_exp) {
    return false
  }
  let e = if a.y_exp < b.y_exp { a.y_exp } else { b.y_exp }
  let u = b.denominator << (a.y_exp - e)
  let v = a.denominator << (b.y_exp - e)
  for i in 0..<a.coefficients.length() {
    if a.coefficients[i] * u != b.coefficients[i] * v {
      return false
    }
  }
  true
}

///|
// Affine intensity maps preserve polynomial shape. An exact measured
// line needs the same protection as a least-squares projection.
fn Spectrum::shape(self : Spectrum) -> GridPolynomial? {
  if self.projection is Some(_) {
    return self.projection
  }
  match
    exact_projection(
      self.axis,
      self.values,
      1,
      grid_exponent(self.axis),
      precise?=self.precise,
    ) {
    Some(p) if p.coefficients.length() == 2 => Some(p)
    _ => None
  }
}

///|
// The Whittaker penalty and untransformed SNIP use sample indices, not
// physical distances. Test the exact projected ordinates, not a tolerance.
fn Spectrum::straight_in_index(self : Spectrum) -> Bool {
  if self.projection is None && self.precise is None {
    return false
  }
  let y = self.sample_grid().values
  let step = y[1] - y[0]
  for i in 2..<y.length() {
    if y[i] - y[i - 1] != step {
      return false
    }
  }
  true
}

///|
fn GridPolynomial::numerators(
  self : GridPolynomial,
  axis : Array[Double],
) -> Array[BigInt] {
  axis.map(fn(x) {
    evaluate_grid(self.coefficients, grid_integer(x, self.x_exp))
  })
}

///|
// Transform the numerator in integer coordinates, before rounding a single
// output. The caller supplies the denominator and binary unit of the result.
fn GridPolynomial::mapped(
  self : GridPolynomial,
  factor : BigInt,
  shift : BigInt,
  denominator : BigInt,
  y_exp : Int32,
) -> GridPolynomial {
  let coefficients = self.coefficients.map(fn(c) { c * factor })
  coefficients[0] = coefficients[0] + shift
  { ..self, coefficients, denominator, y_exp, }
}

///|
fn GridPolynomial::sample(
  self : GridPolynomial,
  axis : Array[Double],
) -> Spectrum raise SpectralError {
  let y = Array::make(axis.length(), 0.0)
  for i in 0..<axis.length() {
    y[i] = grid_value(
      evaluate_grid(self.coefficients, grid_integer(axis[i], self.x_exp)),
      self.denominator,
      self.y_exp,
    )
  }
  let result = spectrum(axis, y)
  if self.coefficients.length() <= 2 || y.any(fn(v) { v != y[0] }) {
    return { ..result, projection: Some(self), }
  }
  // A nonlinear curve may coincide at all retained coordinates. Keep
  // measured numerators, not derivatives of a discarded curve.
  {
    ..result,
    precise: Some({
      values: self.numerators(axis),
      divisor: self.denominator,
      exponent: self.y_exp,
    }),
  }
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
  let xe = grid_exponent(input.axis)
  let precise = if input.projection is Some(p) &&
    p.coefficients.length() > degree + 1 {
    Some(input.sample_grid())
  } else {
    input.precise
  }
  let model = match input.projection {
    Some(p) if p.coefficients.length() <= degree + 1 => input.projection
    _ => exact_projection(input.axis, input.values, degree, xe, precise?)
  }
  // With noisy data a full-spectrum window still produces one exact
  // least-squares polynomial. Overlapping windows may also agree.
  let mut shared : GridPolynomial? = None
  // Keep individual predictions, not a fitted curve spanning unrelated
  // windows. Even dissimilar windows can yield exactly collinear points.
  let points : Array[GridPolynomial?] = Array::make(n, None)
  let half = window / 2
  let output = Array::make(n, 0.0)
  // A fitted value can be constant on just a subinterval (e.g. before
  // Crop + RangeNormalize). Resolve each window independently. Never use
  // the total range or an epsilon to decide whether a peak is real.
  for start in 0..<=(n - window) {
    let x = Array::makei(window, fn(k) { input.axis[start + k] })
    let y = Array::makei(window, fn(k) { input.values[start + k] })
    ignore(check_design(x, y, degree))
    if model is None && !(derivative == 0 && degree + 1 == window) {
      let left = if start == 0 { 0 } else { start + half }
      let right = if start + window == n { n } else { start + half + 1 }
      let unit = if start == 0 || shared is Some(_) || !input.lines.is_empty() {
        xe
      } else {
        grid_exponent(x)
      }
      let fit = match input.projected_band(start, start + window - 1) {
        Some(p) if p.coefficients.length() <= degree + 1 => p
        _ => moment_fit(x, y, degree, unit, precise?, start~)
      }
      let poly = fit.differentiate(derivative)
      if start == 0 {
        shared = Some(poly)
      } else if shared is Some(first) && !same_projection(first, poly) {
        shared = None
      }
      for i in left..<right {
        points[i] = Some(poly)
        let t = grid_integer(input.axis[i], poly.x_exp)
        output[i] = grid_value(
          evaluate_grid(poly.coefficients, t),
          poly.denominator,
          poly.y_exp,
        )
      }
    }
  }
  // A square full-rank fit interpolates every observation. Preserve the
  // actual samples (and their inverse) only after all rank checks pass.
  if derivative == 0 && degree + 1 == window {
    return input
  }
  guard model is Some(poly) else {
    let result = input.with_values(output)
    let fitted = if shared is Some(_) && output.any(fn(y) { y != output[0] }) {
      { ..result, projection: shared, }
    } else {
      result.retain_grid(points)
    }
    if derivative == 0 &&
      input.optical is Some(origin) &&
      !origin.from_absorbance &&
      !origin.incomplete() {
      return fitted.smoothed_inverse(origin, window, degree)
    }
    return fitted
  }
  if derivative == 0 {
    return if poly.coefficients.length() > 1 {
      { ..input, projection: Some(poly), precise: None, lines: [], }
    } else {
      input
    }
  }
  let derived = poly.differentiate(derivative)
  derived.sample(input.axis)
}

///|
// A moving average of OD is a geometric mean of transmissions. Keep
// the common radical until after dark subtraction and calibration.
fn Spectrum::smoothed_inverse(
  self : Spectrum,
  origin : OpticalSource,
  window : Int32,
  degree : Int32,
) -> Spectrum raise SpectralError {
  let unit = if origin.percent { 100.0 } else { 1.0 }
  let (t, full) = optical_grid(
    origin.input,
    unit,
    residuals=true,
    measured=origin.measured,
  )
  if full <= 0N || t.any(v => v <= 0N) {
    return self
  }
  let n = self.length()
  if degree == 0 {
    let mut common = full
    for v in t {
      common = optical_gcd(common, v)
    }
    let high = full / common
    let mut bits = high.bit_length()
    for i in 0..<n {
      t[i] = t[i] / common
      if t[i].bit_length() > bits {
        bits = t[i].bit_length()
      }
    }
    if bits <= 4096 / window {
      let scale = high.pow(BigInt::from_int(window))
      let products = Array::make(n, 1N)
      let mut product = 1N
      for i in 0..<window {
        product = product * t[i]
      }
      for i in 0..<n {
        let right = i + window / 2
        if right >= window && right < n {
          product = product / t[right - window] * t[right]
        }
        products[i] = product
      }
      let average = if origin.measured {
        product_absorbance(self.axis, products, scale, window)
      } else {
        self
      }
      return average.root_inverse(products, scale, window, origin.percent)
    }
    // Keep the scale in the same reduced units as the readings.
    return self.projected_inverse(
      t,
      high,
      Some((Array::make(n, true), degree)),
      self.sample_grid(),
      origin.percent,
      smoothing=window,
    )
  }
  self.projected_inverse(
    t,
    full,
    Some((Array::make(n, true), degree)),
    self.sample_grid(),
    origin.percent,
    smoothing=window,
  )
}

///|
/// Median filter with a shifted complete window at edges.
pub fn median_filter(
  input : Spectrum,
  window~ : Int32 = 5,
) -> Spectrum raise SpectralError {
  let filtered = median_values(input, window)
  let result = if input.calibration is Some(c) {
    let reference = median_values(c.reference, window)
    { ..filtered, calibration: Some({ ..c, reference, }), }
  } else {
    filtered
  }
  if input.transmission is Some(anchor) && anchor.uniform {
    let source = median_filter(anchor.source, window~)
    return result.reconcile_transmission({ ..anchor, source, })
  }
  guard input.optical is Some(origin) && !origin.incomplete() else {
    return result
  }
  // The middle order statistic of an odd window commutes with both
  // increasing and decreasing pointwise maps, including at shifted edges.
  let source = if origin.from_absorbance && input.values.any(t => t <= 0.0) {
    median_values(origin.input, window, transmission=input)
  } else {
    median_filter(origin.input, window~)
  }
  { ..result, optical: Some({ ..origin, input: source, }), }
}

///|
fn median_values(
  input : Spectrum,
  window : Int32,
  transmission? : Spectrum,
) -> Spectrum raise SpectralError {
  if window < 3 || window > 101 || window % 2 == 0 || window > input.length() {
    raise Invalid("median window must be odd, 3..101, and <= sample count")
  }
  // An odd median selects an actual sample. Select on its original grid
  // and keep that numerator, not the source curve (edges can be flat).
  let grid = input.sample_grid()
  let output = Array::make(input.length(), 0.0)
  let selected = Array::make(input.length(), 0N)
  for i in 0..<input.length() {
    let mut start = i - window / 2
    if start < 0 {
      start = 0
    }
    if start + window > input.length() {
      start = input.length() - window
    }
    // In increasing absorbance order nonpositive transmissions rank
    // after every valid sample. Their masked logarithms must not vote.
    let values = match transmission {
      None => Array::makei(window, fn(j) { grid.values[start + j] })
      Some(t) => {
        let positive = []
        for j in start..<(start + window) {
          if t.values[j] > 0.0 {
            positive.push(grid.values[j])
          }
        }
        positive
      }
    }
    values.sort()
    let mid = if values.length() > window / 2 { values[window / 2] } else { 0N }
    selected[i] = mid
    output[i] = grid_value(mid, grid.divisor, grid.exponent)
  }
  let result = input.with_values(output)
  if input.projection is None && input.precise is None {
    return result
  }
  { ..result, precise: Some({ ..grid, values: selected, }), }
}
